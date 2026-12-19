/* whiten.h - C port of NASA Kepler TPS noise whitening and single-event statistics.
 *
 * Mirrors kepler-pipeline (commit f58b21d) for the DR25 TPS configuration:
 *   noiseEstimationByQuarterEnabled = true, useOutlierFreeFlux = true,
 *   waveletFamily = daub, waveletFilterLength = 12, varianceWindowLengthMultiplier = 7,
 *   superResolutionFactor = 3, usePolyFitTransitModel = true.
 *
 * NASA sources, all under source-code/matlab:
 *   common/mfiles/wavelet/@waveletClass/  set_filter_banks, set_outlier_vectors,
 *       set_extended_flux, private/extend_flux, private/remove_outliers,
 *       overcomplete_wavelet_transform, set_whitening_coefficients,
 *       compute_statistics_time_series, apply_whitening_to_time_series,
 *       reconstruct_time_series_from_wavelets, private/extract_flux
 *   common/mfiles/stat_dsp/               moving_circular_mad, circfilt
 *   tps/search/mex/median_filter.c        (window handling as compiled: see wh_set_median_odd_fix)
 *   tps/search/mfiles/                    fill_missing_quarters_via_reflection, get_quarter_lengths,
 *       load_master_pulse_polyfit, @superResolutionClass/set_trial_transit_pulse,
 *       set_statistics_time_series_shift_length, set_hires_statistics_time_series,
 *       @tpsClass/compute_cdpp_time_series (identify_positive_outliers)
 *
 * Arrays are column-major as in MATLAB: quarter q of an extended series starts at q*F, and band b
 * of quarter q of a coefficient array starts at (q*nb + b)*F. Quarter and band numbers are 0-based
 * here (NASA's iBand = b + 1). All functions return 0 on success and -1 on bad input.
 */
#ifndef KR_WHITEN_H
#define KR_WHITEN_H

#ifdef __cplusplus
extern "C" {
#endif

#define WH_SUPERRES 3          /* superResolutionFactor */
#define WH_FILTER_LEN 12       /* Daubechies-12 */
#define WH_POLYFIT_LEN 103     /* load_master_pulse_polyfit */
#define WH_MEDFILT_LIMIT 9000  /* MEDFILT1_BLKSZ_LIMIT in moving_circular_mad */

extern const double wh_daub12[WH_FILTER_LEN];     /* daubcqf(12, 'min') as used by TPS */
extern const double wh_master_pulse[WH_POLYFIT_LEN];

/* Filter banks and FFT plans for one extended length F (a power of two >= the filter length).
 * Shared and read-only once built; build contexts from one thread (FFTW's planner is not
 * thread-safe), then use them from any number of threads. */
typedef struct wh_ctx wh_ctx;
wh_ctx *wh_ctx_new(int F, const double *h0, int filter_len);
void    wh_ctx_free(wh_ctx *c);
int     wh_ctx_nbands(const wh_ctx *c);

/* Quarter layout from per-cadence quarter labels (get_intra_quarter_cadence_labels; -1 = none). */
typedef struct {
  int n_cad;   /* cadences */
  int nq;      /* observed quarters (labels != -1), ascending label */
  int F;       /* 2^nextpow2(longest quarter) */
  int *label;  /* [nq] */
  int *len;    /* [nq] cadences per quarter */
  int *off;    /* [nq + 1] offsets into idx */
  int *idx;    /* cadence indices of each quarter, ascending */
} wh_layout;
int  wh_layout_init(wh_layout *lay, const int *qlabel, int n_cad);
void wh_layout_free(wh_layout *lay);

/* One star after set_outlier_vectors + set_extended_flux, with both wavelet transforms
 * (they do not depend on the trial pulse duration). */
typedef struct {
  const wh_ctx *ctx;
  wh_layout lay;
  int nb;
  double *ext;          /* F*nq extended flux, outliers kept (correlation input) */
  double *ext_clean;    /* F*nq outliers replaced by fill values (whitening input) */
  double *xc;           /* F*nb*nq OWT of ext */
  double *xw;           /* F*nb*nq OWT of ext_clean */
  int *rank_abs;        /* F*nb*nq rank of |xw| within its (quarter, band) column */
  double *sorted_abs;   /* F*nb*nq |xw| sorted ascending per column */
  double *gmad_last;    /* [nq] median(|x - median(x)|) of the last band (whole column) */
  unsigned char *outlier; /* n_cad outlier indicators after set_extended_flux */
  double *fill;         /* n_cad: fill value at outlier cadences, 0 elsewhere */
} wh_star;

/* flux: n_cad samples; outlier: n_cad indicators; fill_values: one per outlier, in cadence
 * order (n_fill must equal the number of outliers). */
int  wh_star_init(wh_star *s, const wh_ctx *ctx, const double *flux, const int *qlabel, int n_cad,
                  const unsigned char *outlier, const double *fill_values, int n_fill);
void wh_star_free(wh_star *s);

/* set_whitening_coefficients(varianceWindowCadences): w is F*nb*nq. */
int wh_whitening_coefficients(const wh_star *s, int variance_window, double *w);

/* set_trial_transit_pulse (polyfit model, factor 3): p holds 3 pulses of stride width + 1. */
int wh_trial_pulses(int width, double *p, int *plen);

/* compute_statistics_time_series for one pulse; corr and norm have n_cad entries. Returns 1 when an
 * output is not finite (a normalization sum below zero: MATLAB's sqrt would turn it complex and
 * compute_cdpp_time_series would mark the duration invalid), so callers should do the same. */
int wh_statistics(const wh_star *s, const double *w, const double *pulse, int plen, int shift,
                  double *corr, double *norm);

/* set_hires_statistics_time_series for pulse width `width` (cadences): corr_hr and norm_hr have
 * 3*n_cad entries, interleaved as NASA's (cadence-major). Returns 1 on non-finite output, as above. */
int wh_hires(const wh_star *s, const double *w, int width, double *corr_hr, double *norm_hr);

/* apply_whitening_to_time_series on the star's extended flux; out has n_cad entries. */
int wh_whitened_flux(const wh_star *s, const double *w, double *out);

/* apply_whitening_to_time_series on one quarter's samples (in/out: len[q] values in cadence order),
 * zero padding (zero_pad = 1) or reflection; for the TPS veto port (src/tpsveto.c). */
int wh_whiten_quarter(const wh_star *s, const double *w, int q, const double *in, int zero_pad, double *out);

/* identify_positive_outliers; idx_out (capacity n_cad) gets 0-based cadence indices, ascending.
 * Returns the count (0 for empty input), or -1. */
int wh_positive_outliers(const double *whitened, const double *flux, int n_cad, double threshold,
                         int *idx_out);

/* Pulse width and variance window of compute_cdpp_time_series for a trial duration in hours. */
int wh_pulse_width(double cadences_per_hour, double duration_hours);
int wh_variance_window(int pulse_width, double multiplier);

/* Test hooks. moving_circular_mad(x, navg, 1, subtract, scale) on any vector (out has n entries);
 * fill_missing_quarters_via_reflection of col[len..F-1] (overwritten) from col[0..len-1]. */
int wh_moving_circular_mad(const double *x, int n, int navg, int subtract, int scale, double *out);
int wh_owt(const wh_ctx *c, const double *x, double *out);   /* overcomplete_wavelet_transform, F*nb */
int wh_reflect_fill(double *col, int len, int F);

/* NASA's median_filter.c intends to make even windows odd (`windowSize = windowSize--;`), but that
 * statement is undefined behaviour and gcc/clang leave the window unchanged. 0 (default) reproduces
 * the compiled behaviour; 1 applies the intended fix (for measuring the bug's effect). */
void wh_set_median_odd_fix(int on);

#ifdef __cplusplus
}
#endif
#endif
