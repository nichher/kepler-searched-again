/* Null-signal-template fold (Robnik & Seljak 2025, PNAS 10.1073/pnas.2513927122) on the search's own fold
 * inputs, with the search's own index arithmetic (src/kfold.c: int64 fixed point, KF_SHIFT fractional bits,
 * sample index = round-half-up of the position, MES = sum corr / sqrt(sum norm2), MES = 0 when fewer than
 * min_ses samples have norm2 > 0, lags i * step for i < ceil(P / step)).
 * The only change from kf_fold_periods: transit j of a fold (j = 0, 1, ... from the lag) sits at
 *     lag + j * P + delta_j(P),   delta_j(P) = (-1)^j [(1 - u_j) a + u_j b] tauK(P)
 * (paper Eq. 2, alternating signs), u_j fixed per template. Shifted positions outside [0, n-1] are dropped
 * (the periodic fold never has such positions). With all offsets zero (n_nst = 0 rows of u, or a = b = 0)
 * this is kf_fold_periods' max_mes / max_lag bit for bit (tests/py/test_nst.py).
 * Build: gcc -O3 -march=native -fopenmp -shared -fPIC nst_fold.c -o nst_fold.so */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#define KF_SHIFT 40
#define KF_ONE ((int64_t)1 << KF_SHIFT)
#define KF_HALF ((int64_t)1 << (KF_SHIFT - 1))
typedef int64_t kf_q;

static kf_q to_q(double x) { return (kf_q)llround(x * (double)KF_ONE); }

/* max over lags of the (NST) MES for each period and each template.
 * corr, norm2: n samples. periods[np] (fixed point), step (fixed point).
 * tauk[np]: tauK(P) in samples for each period. u[nt * maxj]: template t's u_j (t = 0..nt-1).
 * If periodic != 0, template "row" -1 (all offsets 0) is also computed into out_per[np] / lag_per[np].
 * out[nt * np] (row-major by template), lagout[nt * np] (may be NULL). Returns 0, or -1 on bad input. */
int nst_fold(const float *corr, const float *norm2, int32_t n, const kf_q *periods, int32_t np, kf_q step,
             int32_t min_ses, const double *tauk, const double *u, int32_t nt, int32_t maxj, double a, double b,
             int periodic, float *out_per, kf_q *lag_per, float *out, kf_q *lagout)
{
    if (n <= 0 || step <= 0 || np < 0 || nt < 0) return -1;
    const kf_q last = (kf_q)(n - 1) << KF_SHIFT;
    int bad = 0;
#pragma omp parallel
    {
        kf_q *dq = (kf_q *)calloc((size_t)(maxj > 0 ? maxj : 1), sizeof(kf_q));
        int64_t cap = 0; double *bn = NULL, *bd = NULL; int32_t *bs = NULL;
#pragma omp for schedule(dynamic, 4)
        for (int32_t p = 0; p < np; p++) {
            const kf_q P = periods[p];
            if (P <= 0) { bad = 1; continue; }
            const int64_t nph = (P + step - 1) / step;
            const int64_t ntr = (int64_t)((last) / P) + 1;      /* max transits for lag 0 */
            for (int t = (periodic ? -1 : 0); t < nt; t++) {
                if (t >= 0) {
                    if (ntr > maxj) { bad = 1; break; }
                    const double *ut = u + (size_t)t * maxj;
                    for (int64_t j = 0; j < ntr; j++) {
                        double d = ((1.0 - ut[j]) * a + ut[j] * b) * tauk[p];
                        dq[j] = to_q((j & 1) ? -d : d);
                    }
                }
                double best = -INFINITY; kf_q best_lag = -1;
#ifndef NST_NO_FAST
                if (nph > 0) {
                    /* integer lags: sample index = lag + ((j P + delta_j + 1/2) >> SHIFT) exactly, so each transit j
                       adds a contiguous run of samples to every lag; same summation order per lag as the gather */
                    if (nph > cap) { cap = nph; free(bn); free(bd); free(bs);
                        bn = malloc(cap * sizeof(double)); bd = malloc(cap * sizeof(double)); bs = malloc(cap * sizeof(int32_t)); }
                    for (int64_t i = 0; i < nph; i++) { bn[i] = 0.0; bd[i] = 0.0; bs[i] = 0; }
                    if (step == KF_ONE) {
                    for (int64_t j = 0; j < ntr; j++) {
                        kf_q base = j * P, sh = base + (t >= 0 ? dq[j] : 0);
                        /* unshifted position i ONE + base <= last; shifted position in [0, last] */
                        int64_t ihi = (last - base) >> KF_SHIFT; if (ihi > nph - 1) ihi = nph - 1;
                        int64_t ilo = 0;
                        if (sh < 0) ilo = (-sh + KF_ONE - 1) >> KF_SHIFT;
                        int64_t ihi2 = (last - sh) >> KF_SHIFT; if (last - sh < 0) ihi2 = -1;
                        if (ihi2 < ihi) ihi = ihi2;
                        if (ihi < ilo) continue;
                        int64_t off = (sh + KF_HALF) >> KF_SHIFT;
                        const float *cp = corr + off, *np2 = norm2 + off;
                        for (int64_t i = ilo; i <= ihi; i++) { float nk = np2[i]; bn[i] += cp[i]; bd[i] += nk; bs[i] += (nk > 0.0f); }
                    }
                    } else {
                    /* fractional lags: transit-outer gather (monotone, cache friendly), same order per lag */
                    for (int64_t j = 0; j < ntr; j++) {
                        kf_q base = j * P, sh = base + (t >= 0 ? dq[j] : 0);
                        if (last - base < 0) continue;
                        int64_t ihi = (last - base) / step; if (ihi > nph - 1) ihi = nph - 1;
                        int64_t ilo = 0;
                        if (sh < 0) ilo = (-sh + step - 1) / step;
                        if (last - sh < 0) continue;
                        int64_t ihi2 = (last - sh) / step; if (ihi2 < ihi) ihi = ihi2;
                        kf_q pos = sh + ilo * step;
                        for (int64_t i = ilo; i <= ihi; i++, pos += step) {
                            int32_t k = (int32_t)((pos + KF_HALF) >> KF_SHIFT);
                            float nk = norm2[k]; bn[i] += corr[k]; bd[i] += nk; bs[i] += (nk > 0.0f);
                        }
                    }
                    }
                    for (int64_t i = 0; i < nph; i++) {
                        double den = sqrt(bd[i]);
                        double mes = bn[i] / den;
                        if (bs[i] < min_ses) mes = 0.0;
                        if (den == 0.0) mes = 0.0;
                        if (mes > best) { best = mes; best_lag = i * step; }
                    }
                } else
#endif
                {
                for (int64_t i = 0; i < nph; i++) {
                    const kf_q lag = i * step;
                    double num = 0.0, den = 0.0; int32_t ns = 0; int64_t j = 0;
                    if (t < 0) {
                        for (kf_q c = lag; c <= last; c += P) {
                            int32_t k = (int32_t)((c + KF_HALF) >> KF_SHIFT);
                            float nk = norm2[k]; num += corr[k]; den += nk; ns += (nk > 0.0f);
                        }
                    } else {
                        for (kf_q c = lag; c <= last; c += P, j++) {
                            kf_q cs = c + dq[j];
                            if (cs < 0 || cs > last) continue;
                            int32_t k = (int32_t)((cs + KF_HALF) >> KF_SHIFT);
                            float nk = norm2[k]; num += corr[k]; den += nk; ns += (nk > 0.0f);
                        }
                    }
                    den = sqrt(den);
                    double mes = num / den;
                    if (ns < min_ses) mes = 0.0;
                    if (den == 0.0) mes = 0.0;
                    if (mes > best) { best = mes; best_lag = lag; }
                }
                }
                if (nph == 0) best = 0.0;
                if (t < 0) { out_per[p] = (float)best; if (lag_per) lag_per[p] = best_lag; }
                else { out[(size_t)t * np + p] = (float)best; if (lagout) lagout[(size_t)t * np + p] = best_lag; }
            }
        }
        free(dq); free(bn); free(bd); free(bs);
    }
    return bad ? -1 : 0;
}
