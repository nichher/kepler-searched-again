/* kfold reference kernels -- see kfold.h for semantics. */
#include "kfold.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

kf_q kf_to_q(double x) { return (kf_q)llround(x * (double)KF_ONE); }
double kf_from_q(kf_q q) { return (double)q / (double)KF_ONE; }

int64_t kf_num_phases(kf_q period, kf_q step)
{
    if (period <= 0 || step <= 0) return 0;
    return (period + step - 1) / step;          /* lags 0, step, ... strictly below period */
}

int64_t kf_check_inputs(const float *corr, const float *norm2, int32_t n)
{
    for (int32_t i = 0; i < n; i++) {
        if (!(norm2[i] >= 0.0f) || !isfinite(norm2[i]) || !isfinite(corr[i])) return (int64_t)i + 1;
        if (norm2[i] == 0.0f && corr[i] != 0.0f) return (int64_t)i + 1;
    }
    return 0;
}

/* Fold one phase lag: returns sums over positions lag, lag+P, ... <= last. */
static inline void fold_one(const float *corr, const float *norm2, kf_q lag, kf_q period,
                            kf_q last, double *num_out, double *den_out, int32_t *ns_out)
{
    double num = 0.0, den = 0.0;
    int32_t ns = 0;
    for (kf_q c = lag; c <= last; c += period) {
        int32_t k = (int32_t)((c + KF_HALF) >> KF_SHIFT);
        float nk = norm2[k];
        num += corr[k];
        den += nk;
        ns  += (nk > 0.0f);
    }
    *num_out = num; *den_out = den; *ns_out = ns;
}

void kf_fold_periods(const float *corr, const float *norm2, int32_t n,
                     const kf_q *periods, int32_t n_periods, kf_q step, int32_t min_ses,
                     float *max_mes, kf_q *max_lag, float *min_mes, kf_q *min_lag,
                     float *mean_mes_est, float *valid_frac,
                     const kf_hist_spec *hs, double *hist)
{
    const kf_q last = (kf_q)(n - 1) << KF_SHIFT;
    const int32_t nb = (hs && hist) ? hs->n_bins : 0;
    uint64_t *counts = nb ? calloc((size_t)nb, sizeof *counts) : NULL;
    uint64_t n_hist = 0;

#pragma omp parallel
    {
        uint64_t *local = nb ? calloc((size_t)nb, sizeof *local) : NULL;
        uint64_t local_n = 0;
#pragma omp for schedule(dynamic, 16)
        for (int32_t p = 0; p < n_periods; p++) {
            const kf_q P = periods[p];
            const int64_t nph = kf_num_phases(P, step);
            double best = -10000000.0, worst = 10000000.0, mean_acc = 0.0;
            kf_q best_lag = -1, worst_lag = -1;
            int64_t n_valid = 0;
            for (int64_t i = 0; i < nph; i++) {
                const kf_q lag = i * step;
                double num, den; int32_t ns;
                fold_one(corr, norm2, lag, P, last, &num, &den, &ns);
                den = sqrt(den);
                double mes = num / den;                  /* NaN/inf only when den == 0 */
                if (ns < min_ses) mes = 0.0;
                if (mes != 0.0) {                        /* NASA: histogram and validity first */
                    if (nb) {
                        int hi = (int)((mes - hs->hist_min) / hs->hist_bin);   /* truncation, as NASA */
                        if (hi >= 0 && hi < nb) local[hi]++;
                    }
                    local_n++;
                    n_valid++;
                    mean_acc += den;
                }
                if (den == 0.0) mes = 0.0;
                if (mes > best)  { best = mes;  best_lag = lag; }
                if (mes < worst) { worst = mes; worst_lag = lag; }
            }
            if (max_mes) max_mes[p] = (float)best;
            if (max_lag) max_lag[p] = best_lag;
            if (min_mes) min_mes[p] = (float)worst;
            if (min_lag) min_lag[p] = worst_lag;
            if (mean_mes_est) mean_mes_est[p] = n_valid ? (float)(mean_acc / (double)n_valid) : 0.0f;
            if (valid_frac) valid_frac[p] = nph ? (float)((double)n_valid / (double)nph) : -1.0f;
        }
#pragma omp critical
        {
            for (int32_t b = 0; b < nb; b++) counts[b] += local[b];
            n_hist += local_n;
        }
        free(local);
    }
    for (int32_t b = 0; b < nb; b++) hist[b] = (double)counts[b] / (double)n_hist;
    free(counts);
}

int64_t kf_fold_phases(const float *corr, const float *norm2, int32_t n,
                       kf_q period, kf_q step, int32_t min_ses,
                       float *mes, kf_q *lags, int64_t cap)
{
    const kf_q last = (kf_q)(n - 1) << KF_SHIFT;
    const int64_t nph = kf_num_phases(period, step);
    if (nph > cap) return -1;
    for (int64_t i = 0; i < nph; i++) {
        const kf_q lag = i * step;
        double num, den; int32_t ns;
        fold_one(corr, norm2, lag, period, last, &num, &den, &ns);
        double m = num / sqrt(den);
        if (ns < min_ses) m = 0.0;
        mes[i] = (float)m;
        if (lags) lags[i] = lag;
    }
    return nph;
}

int64_t kf_find_ses(const float *corr, const float *norm2, int32_t n,
                    kf_q period, kf_q lag, int32_t *idx, float *ses, int64_t cap,
                    double *mes_out)
{
    const kf_q last = (kf_q)(n - 1) << KF_SHIFT;
    double num = 0.0, den = 0.0;
    int64_t j = 0;
    for (kf_q c = lag; c <= last; c += period, j++) {
        int32_t k = (int32_t)((c + KF_HALF) >> KF_SHIFT);
        if (j < cap) {
            idx[j] = k;
            ses[j] = (norm2[k] > 0.0f) ? (float)(corr[k] / sqrt((double)norm2[k])) : 0.0f;
        }
        num += corr[k];
        den += norm2[k];
    }
    if (mes_out) *mes_out = num / sqrt(den);
    return (j <= cap) ? j : -1;
}
