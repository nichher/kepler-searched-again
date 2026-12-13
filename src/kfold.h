/* kfold: reference transit-search folding kernels for the Kepler TPS rewrite.
 *
 * Positions (periods, phase lags, transit times) are int64 fixed point with
 * KF_SHIFT fractional bits, measured in super-resolution cadences. Data are float32.
 * Semantics follow NASA's fold_time_series_algorithm.h (SOC 9.3 / DR25):
 *   - a sample index is round-half-up of the position: (q + KF_HALF) >> KF_SHIFT
 *   - a phase lag is folded over positions lag, lag+P, ... while position <= n-1
 *   - MES = sum(corr) / sqrt(sum(norm2)); MES = 0 when fewer than minSes samples count
 *   - a sample counts when norm2 > 0 (NASA tests corr != 0 || norm != 0; identical
 *     for valid inputs, where corr == 0 wherever norm2 == 0 -- see kf_check_inputs)
 * Differences from NASA, by design:
 *   - phase lags are lag_i = i * step (exact), not a running sum, so the number of
 *     phases is exactly ceil(P / step) and can never overrun the output buffer.
 */
#ifndef KFOLD_H
#define KFOLD_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#ifdef __cplusplus
}
#endif
#endif

#define KF_SHIFT 40
#define KF_ONE   ((int64_t)1 << KF_SHIFT)
#define KF_HALF  ((int64_t)1 << (KF_SHIFT - 1))
/* Input limits. Positions must stay far below INT64_MAX: (n-1) << KF_SHIFT plus one
 * period plus KF_HALF. Kepler needs n <= ~215k (3x super-resolution); TESS 20 s ~ 3.5M.
 * Calls outside these limits do nothing and report failure (see each function). */
#define KF_MAX_N      ((int32_t)1 << 22)           /* 4,194,304 samples */
#define KF_MAX_PERIOD ((kf_q)KF_MAX_N << KF_SHIFT) /* in cadences, same bound */

typedef int64_t kf_q;                        /* fixed-point position */

kf_q   kf_to_q(double x);                    /* nearest fixed-point value */
double kf_from_q(kf_q q);
int64_t kf_num_phases(kf_q period, kf_q step);   /* ceil(period / step), exact */

/* Returns 0 if inputs are valid for kfold semantics, else the first bad index + 1:
 * norm2 must be >= 0 and finite; corr must be 0 wherever norm2 == 0. */
int64_t kf_check_inputs(const float *corr, const float *norm2, int32_t n);

/* 1 if (n, period, step) are inside the limits above and positive, else 0. */
int kf_params_ok(int32_t n, kf_q period, kf_q step);

/* All periods, all phases (NASA FOLD_ALL_PERIODS_ALL_PHASES / fold_periods.c).
 * Outputs per period: max/min MES and their lags (lags = -1 when none), mean of
 * sqrt(sum norm2) over valid phases, valid-phase fraction. Histogram of all nonzero
 * MES values (normalised to fractions) when hist != NULL; all-zero (NASA: NaN) when no
 * phase has a nonzero MES. Returns 0 on success; -1 on bad parameters or allocation
 * failure, in which case outputs are untouched. Periods outside the limits are skipped
 * (outputs: MES 0, lags -1, valid fraction -1). */
typedef struct {
    double hist_min, hist_max, hist_bin;     /* histogram binning, as NASA */
    int32_t n_bins;
} kf_hist_spec;

int kf_fold_periods(const float *corr, const float *norm2, int32_t n,
                     const kf_q *periods, int32_t n_periods, kf_q step, int32_t min_ses,
                     float *max_mes, kf_q *max_lag, float *min_mes, kf_q *min_lag,
                     float *mean_mes_est, float *valid_frac,
                     const kf_hist_spec *hs, double *hist);

/* One period, all phases (NASA FOLD_ONE_PERIOD_ALL_PHASES / fold_phases.c).
 * Writes kf_num_phases(period, step) values; returns that count, or -1 if it exceeds cap
 * or the parameters are outside the limits. */
int64_t kf_fold_phases(const float *corr, const float *norm2, int32_t n,
                       kf_q period, kf_q step, int32_t min_ses,
                       float *mes, kf_q *lags, int64_t cap);

/* One period, one phase (NASA FOLD_ONE_PERIOD_ONE_PHASE / find_ses_in_mes.c).
 * Writes 0-based sample index and SES (0 for samples that don't count) for every
 * transit position; returns the number of positions, or -1 if it exceeds cap or
 * the parameters are bad (period/lag outside the limits, lag < 0).
 * *mes_out receives the MES of this fold (no minSes cut, as NASA's find_ses_in_mes). */
int64_t kf_find_ses(const float *corr, const float *norm2, int32_t n,
                    kf_q period, kf_q lag, int32_t *idx, float *ses, int64_t cap,
                    double *mes_out);

#ifdef __cplusplus
}
#endif
#endif
