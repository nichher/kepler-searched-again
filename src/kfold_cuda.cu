/* kfold_cuda: GPU version of kf_fold_periods (all periods, all phases).
 *
 * Same semantics as src/kfold.c (and so as NASA's fold kernel, see kfold.h):
 *   positions are int64 fixed point (KF_SHIFT fractional bits); sample index = (c + KF_HALF) >> KF_SHIFT;
 *   phase lags are i * step, i = 0 .. ceil(P/step) - 1; MES = sum(corr) / sqrt(sum(norm2));
 *   MES = 0 if fewer than min_ses samples have norm2 > 0; histogram of nonzero MES with truncation binning.
 * Differences from the CPU reference, by design:
 *   - sums are float32 with Kahan compensation (consumer GPUs are slow at float64). Inputs are SES
 *     terms (|corr|, norm2 of order 1..1e4); float32 range is ample for them, but values near
 *     FLT_MAX would overflow where the CPU's double sums would not -- not a supported input;
 *   - histograms are limited to MAX_BINS (1024) bins (shared memory); more returns -1;
 *   - ties in max/min MES are broken by the smaller lag (CPU: first in phase order -- the same thing);
 *   - a phase counts as valid (histogram, valid fraction, mean MES estimate) when it has at least
 *     min_ses counting samples, not when MES != 0 as in NASA/kfold. In float32 a phase whose signal
 *     cancels to |MES| ~ 1e-8 can round to exactly 0; NASA's rule would then drop it. The two rules
 *     differ only for such phases (about 1 in 10^7 on real-size grids) and never for a detectable MES.
 * Layout: one thread block per trial period; threads take consecutive phases, so for a given
 * transit k neighbouring threads read neighbouring samples (coalesced). corr and norm2 are
 * interleaved as float2 so one load fetches both.
 */
#include "kfold_cuda.h"
#include <cuda_runtime.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define THREADS 256
#define MAX_BINS 1024

struct kahan { float s, c; };
__device__ __forceinline__ void kadd(kahan &k, float x) { float y = x - k.c; float t = k.s + y; k.c = (t - k.s) - y; k.s = t; }

/* Reduction record for max/min with deterministic tie-break on lag. */
struct ext { float v; long long lag; };
__device__ __forceinline__ bool better_max(const ext &a, const ext &b) { return a.v > b.v || (a.v == b.v && a.lag >= 0 && (b.lag < 0 || a.lag < b.lag)); }
__device__ __forceinline__ bool better_min(const ext &a, const ext &b) { return a.v < b.v || (a.v == b.v && a.lag >= 0 && (b.lag < 0 || a.lag < b.lag)); }

/* DIAG = false (the search's path: no histogram, no mean-MES estimate, no valid fraction) skips
   that bookkeeping and its shared memory entirely; max/min MES and lags are computed the same way. */
template <bool DIAG>
__global__ void fold_periods_kernel(const float2 *__restrict__ data, int n, const long long *__restrict__ periods,
                                    long long step, int min_ses,
                                    float *max_mes, long long *max_lag, float *min_mes, long long *min_lag,
                                    float *mean_mes_est, float *valid_frac,
                                    double hist_min, double hist_bin, int n_bins,
                                    unsigned long long *hist_counts, unsigned long long *hist_total)
{
    __shared__ ext s_max[THREADS], s_min[THREADS];
    __shared__ float s_mean[DIAG ? THREADS : 1];
    __shared__ long long s_valid[DIAG ? THREADS : 1];
    __shared__ unsigned long long s_hist[DIAG ? MAX_BINS : 1];

    const int p = blockIdx.x, t = threadIdx.x;
    const long long P = periods[p];
    const long long last = (long long)(n - 1) << KF_SHIFT;
    /* periods outside (0, KF_MAX_PERIOD] are skipped, as in the CPU reference: MES 0, lags -1, valid fraction -1 */
    const long long nph = (P > 0 && P <= KF_MAX_PERIOD && step > 0) ? (P + step - 1) / step : 0;

    if (DIAG) {
        for (int b = t; b < n_bins; b += THREADS) s_hist[b] = 0;
        __syncthreads();
    }

    ext bmax = {-INFINITY, -1}, bmin = {INFINITY, -1};
    float mean_acc = 0.0f; long long n_valid = 0;
    for (long long i = t; i < nph; i += THREADS) {
        const long long lag = i * step;
        kahan num = {0.f, 0.f}, den = {0.f, 0.f};
        int ns = 0;
        for (long long c = lag; c <= last; c += P) {
            const int k = (int)((c + KF_HALF) >> KF_SHIFT);
            const float2 d = __ldg(&data[k]);
            kadd(num, d.x); kadd(den, d.y);
            ns += (d.y > 0.0f);
        }
        const float sden = sqrtf(den.s);
        float mes = num.s / sden;
        const bool valid = ns >= min_ses && den.s > 0.0f;
        if (!valid) mes = 0.0f;
        if (DIAG && valid) {
            if (n_bins > 0) {
                const double x = ((double)mes - hist_min) / hist_bin;
                if (x > -1.0 && x < (double)n_bins) { int hi = (int)x; if (hi >= 0) atomicAdd(&s_hist[hi], 1ull); }
            }
            n_valid++; mean_acc += sden;
        }
        if (den.s == 0.0f) mes = 0.0f;
        ext cand = {mes, lag};
        if (better_max(cand, bmax)) bmax = cand;
        if (better_min(cand, bmin)) bmin = cand;
    }
    s_max[t] = bmax; s_min[t] = bmin;
    if (DIAG) { s_mean[t] = mean_acc; s_valid[t] = n_valid; }
    __syncthreads();
    for (int w = THREADS / 2; w > 0; w >>= 1) {
        if (t < w) {
            if (better_max(s_max[t + w], s_max[t])) s_max[t] = s_max[t + w];
            if (better_min(s_min[t + w], s_min[t])) s_min[t] = s_min[t + w];
            if (DIAG) { s_mean[t] += s_mean[t + w]; s_valid[t] += s_valid[t + w]; }
        }
        __syncthreads();
    }
    if (DIAG) for (int b = t; b < n_bins; b += THREADS) if (s_hist[b]) atomicAdd(&hist_counts[b], s_hist[b]);
    if (t == 0) {
        /* every valid phase is counted once in the histogram total (the reduced count, not a
           per-phase shared atomic as before) */
        if (DIAG && n_bins > 0 && s_valid[0]) atomicAdd(hist_total, (unsigned long long)s_valid[0]);
        const bool none = nph == 0;
        if (max_mes) max_mes[p] = none ? 0.0f : s_max[0].v;
        if (max_lag) max_lag[p] = s_max[0].lag;
        if (min_mes) min_mes[p] = none ? 0.0f : s_min[0].v;
        if (min_lag) min_lag[p] = s_min[0].lag;
        if (DIAG) {
            if (mean_mes_est) mean_mes_est[p] = s_valid[0] ? (float)((double)s_mean[0] / (double)s_valid[0]) : 0.0f;
            if (valid_frac) valid_frac[p] = nph ? (float)((double)s_valid[0] / (double)nph) : -1.0f;
        }
    }
}

extern "C" int kfg_fold_periods(const float *corr, const float *norm2, int32_t n,
                                const kf_q *periods, int32_t n_periods, kf_q step, int32_t min_ses,
                                float *max_mes, kf_q *max_lag, float *min_mes, kf_q *min_lag,
                                float *mean_mes_est, float *valid_frac,
                                const kf_hist_spec *hs, double *hist, double *kernel_ms)
{
    /* Validation identical to kf_fold_periods, plus one GPU limit: n_bins <= MAX_BINS (shared memory). */
    if (!kf_params_ok(n, 1, step) || n_periods < 0) return -1;
    if (hs && hist && !(hs->n_bins > 0 && hs->hist_bin > 0.0 && hs->hist_bin == hs->hist_bin
                        && hs->hist_min == hs->hist_min)) return -1;
    const int nb = (hs && hist) ? hs->n_bins : 0;
    if (nb > MAX_BINS) return -1;
    if (kernel_ms) *kernel_ms = 0.0;
    if (n_periods == 0) {                                /* no work: touch neither the data nor the GPU */
        for (int b = 0; b < nb; b++) hist[b] = 0.0;
        return 0;
    }

    int rc = -1;
    const size_t np = (size_t)n_periods, nbz = (size_t)(nb > 0 ? nb : 1);
    float2 *hd = NULL, *dd = NULL; long long *dp = NULL, *dlx = NULL, *dln = NULL;
    float *dmx = NULL, *dmn = NULL, *dme = NULL, *dvf = NULL; unsigned long long *dh = NULL, *dht = NULL, *hc = NULL, tot = 0;
    float *o_mx = NULL, *o_mn = NULL, *o_me = NULL, *o_vf = NULL; long long *o_lx = NULL, *o_ln = NULL;
    cudaEvent_t e0 = NULL, e1 = NULL; float ms = 0;
#define CKG(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA %s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e_)); goto done; } } while (0)

    hd = (float2 *)malloc((size_t)n * sizeof(float2));
    o_mx = (float *)malloc(np * 4); o_mn = (float *)malloc(np * 4); o_me = (float *)malloc(np * 4); o_vf = (float *)malloc(np * 4);
    o_lx = (long long *)malloc(np * 8); o_ln = (long long *)malloc(np * 8); hc = (unsigned long long *)malloc(nbz * 8);
    if (!hd || !o_mx || !o_mn || !o_me || !o_vf || !o_lx || !o_ln || !hc) goto done;
    for (int32_t i = 0; i < n; i++) { hd[i].x = corr[i]; hd[i].y = norm2[i]; }

    CKG(cudaMalloc(&dd, (size_t)n * sizeof(float2)));
    CKG(cudaMalloc(&dp, np * 8));
    CKG(cudaMalloc(&dmx, np * 4)); CKG(cudaMalloc(&dmn, np * 4)); CKG(cudaMalloc(&dme, np * 4)); CKG(cudaMalloc(&dvf, np * 4));
    CKG(cudaMalloc(&dlx, np * 8)); CKG(cudaMalloc(&dln, np * 8));
    CKG(cudaMalloc(&dh, nbz * 8)); CKG(cudaMalloc(&dht, 8));
    CKG(cudaMemcpy(dd, hd, (size_t)n * sizeof(float2), cudaMemcpyHostToDevice));
    CKG(cudaMemcpy(dp, periods, np * 8, cudaMemcpyHostToDevice));
    CKG(cudaMemset(dh, 0, nbz * 8)); CKG(cudaMemset(dht, 0, 8));
    CKG(cudaEventCreate(&e0)); CKG(cudaEventCreate(&e1));
    CKG(cudaEventRecord(e0));
    if (nb || mean_mes_est || valid_frac)
        fold_periods_kernel<true><<<n_periods, THREADS>>>(dd, n, dp, step, min_ses, dmx, dlx, dmn, dln, dme, dvf,
                                                          nb ? hs->hist_min : 0.0, nb ? hs->hist_bin : 1.0, nb, dh, dht);
    else    /* the search's path: max/min only */
        fold_periods_kernel<false><<<n_periods, THREADS>>>(dd, n, dp, step, min_ses, dmx, dlx, dmn, dln, NULL, NULL,
                                                           0.0, 1.0, 0, NULL, NULL);
    CKG(cudaGetLastError());
    CKG(cudaEventRecord(e1)); CKG(cudaEventSynchronize(e1));
    CKG(cudaEventElapsedTime(&ms, e0, e1));
    /* stage every result first, so a failed copy never leaves the caller's outputs half-written */
    /* (only the requested outputs are copied back) */
    if (max_mes) CKG(cudaMemcpy(o_mx, dmx, np * 4, cudaMemcpyDeviceToHost));
    if (min_mes) CKG(cudaMemcpy(o_mn, dmn, np * 4, cudaMemcpyDeviceToHost));
    if (mean_mes_est) CKG(cudaMemcpy(o_me, dme, np * 4, cudaMemcpyDeviceToHost));
    if (valid_frac) CKG(cudaMemcpy(o_vf, dvf, np * 4, cudaMemcpyDeviceToHost));
    if (max_lag) CKG(cudaMemcpy(o_lx, dlx, np * 8, cudaMemcpyDeviceToHost));
    if (min_lag) CKG(cudaMemcpy(o_ln, dln, np * 8, cudaMemcpyDeviceToHost));
    if (nb) { CKG(cudaMemcpy(hc, dh, nbz * 8, cudaMemcpyDeviceToHost)); CKG(cudaMemcpy(&tot, dht, 8, cudaMemcpyDeviceToHost)); }

    if (max_mes) memcpy(max_mes, o_mx, np * 4);
    if (min_mes) memcpy(min_mes, o_mn, np * 4);
    if (mean_mes_est) memcpy(mean_mes_est, o_me, np * 4);
    if (valid_frac) memcpy(valid_frac, o_vf, np * 4);
    if (max_lag) memcpy(max_lag, o_lx, np * 8);
    if (min_lag) memcpy(min_lag, o_ln, np * 8);
    for (int b = 0; b < nb; b++) hist[b] = tot ? (double)hc[b] / (double)tot : 0.0;
    if (kernel_ms) *kernel_ms = ms;
    rc = 0;
done:
#undef CKG
    free(hd); free(o_mx); free(o_mn); free(o_me); free(o_vf); free(o_lx); free(o_ln); free(hc);
    cudaFree(dd); cudaFree(dp); cudaFree(dmx); cudaFree(dmn); cudaFree(dme); cudaFree(dvf);
    cudaFree(dlx); cudaFree(dln); cudaFree(dh); cudaFree(dht);
    if (e0) cudaEventDestroy(e0);
    if (e1) cudaEventDestroy(e1);
    return rc;
}
