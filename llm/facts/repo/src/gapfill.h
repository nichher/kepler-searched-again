/* gapfill.h - C port of NASA Kepler TPS short-gap filling (tps/search/mfiles/fill_short_gaps.m) and
 * everything it calls: identify_astrophysical_events, identify_giant_transits / isolate_giant_transits,
 * piecewise_robustfit_timeseries (with our robustfit stand-in, bisquare), fit_trend (polyfit /
 * polyconf stand-in / condest), choose_fpe_model_order + autoregressburg_modified, xcorr.
 *
 * Goal: identical results to the m-files under Octave 8.4 (statistics + signal packages loaded) given
 * the same inputs and the same random-number state. All numerics go through octnum.c.
 * Index vectors hold 1-based cadence numbers, as in MATLAB, because NASA's code uses them as
 * polynomial abscissae. */
#ifndef GAPFILL_H
#define GAPFILL_H

#ifdef __cplusplus
extern "C" {
#endif

/* Random numbers from Octave's global generators (randn for the gap noise, rand inside condest).
 * In a mex file these call back into Octave so both implementations share one stream. */
typedef struct gf_rng {
  int (*randn1)(struct gf_rng *r, double *out);                       /* randn(1,1)            */
  int (*rand)(struct gf_rng *r, double *out, int nrow, int ncol);      /* rand(nrow, ncol)      */
  void *ctx;
} gf_rng;

typedef struct {
  double maxArOrderLimit, maxCorrelationWindowXFactor, maxDetrendPolyOrder, madXFactor;
  double cadenceDurationInMinutes;              /* 29.4244 when the struct has no such field */
  double giantTransitPolyFitChunkLengthInHours, arAutoCorrelationThreshold;
  double maxGiantTransitDurationInHours;
  int gapFillModeIsAddBackPredictionError;
} gf_params;

typedef struct { int *v; int n, cap; } gf_ivec;   /* growable int vector (1-based cadences) */
void gf_iv_free(gf_ivec *a);

/* fill_short_gaps. Inputs mirror the m-file:
 *   ts[n], gaps[n] (0/1);
 *   astro: indexOfAstroEvents; astro_compute = 1 when the caller passed 0 (identify them here);
 *   unc[n] or NULL (uncertaintiesWithGaps absent or empty);
 *   trend[n] or NULL (fittedTrend absent or empty);
 *   nargout (only "== 5" matters, for the no-gap early return).
 * Outputs (caller frees): ts_out[n], astro_out, long_gaps[n], unc_out[n] (if unc), trend_out[n]
 * (*trend_valid = 0 when the m-file would not define fittedTrend).
 * Returns 0 on success, < 0 on an internal error or a case the port does not cover; callers then
 * fall back to the m-file. */
int gf_fill_short_gaps(const double *ts, const unsigned char *gaps, int n, const int *astro, int n_astro,
                       int astro_compute, const double *unc, const double *trend, int nargout,
                       const gf_params *p, gf_rng *rng, double *ts_out, gf_ivec *astro_out,
                       unsigned char *long_gaps, double *unc_out, double *trend_out, int *trend_valid);

/* Sub-steps, exposed for unit tests against the m-files. */
int gf_piecewise_robustfit(const double *ts, int n, double chunk, double madX, double maxOrder,
                           const unsigned char *gaps, double *out);
int gf_robustfit(const double *X, int n, int k, const double *y, double *b, double *s);
int gf_identify_giant_transits(const double *ts, const unsigned char *gaps, int n, const gf_params *p,
                               double maxDutyCycle, const double *trend_in, gf_ivec *gt, gf_ivec *normal,
                               double *trend_out, int *trend_valid);
int gf_identify_astrophysical_events(const double *flux, const unsigned char *gaps, int n,
                                     const gf_params *p, double maxDutyCycle, gf_ivec *astro, double *trend,
                                     int *trend_valid);
int gf_fit_trend(const int *steps, int nsteps, const int *avail, int navail, const double *ts,
                 double maxOrder, gf_rng *rng, double *trend, int *order, double *pcoef, double *mu);
double gf_condest_upper(const double *R, int n, gf_rng *rng, int *err);

#ifdef __cplusplus
}
#endif
#endif
