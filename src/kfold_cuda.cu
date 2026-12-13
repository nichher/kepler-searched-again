/* kfold_cuda: GPU version of kf_fold_periods (all periods, all phases).
 *
 * Same semantics as src/kfold.c (and so as NASA's fold kernel, see kfold.h):
 *   positions are int64 fixed point (KF_SHIFT fractional bits); sample index = (c + KF_HALF) >> KF_SHIFT;
 *   phase lags are i * step, i = 0 .. ceil(P/step) - 1; MES = sum(corr) / sqrt(sum(norm2));
 *   MES = 0 if fewer than min_ses samples have norm2 > 0; histogram of nonzero MES with truncation binning.
 * Differences from the CPU reference, by design:
 *   - sums are float32 with Kahan compensation (consumer GPUs are slow at float64);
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

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA %s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e_)); return -1; } } while (0)

#define THREADS 256
#define MAX_BINS 1024

struct kahan { float s, c; };
__device__ __forceinline__ void kadd(kahan &k, float x) { float y = x - k.c; float t = k.s + y; k.c = (t - k.s) - y; k.s = t; }

/* Reduction record for max/min with deterministic tie-break on lag. */
struct ext { float v; long long lag; };
__device__ __forceinline__ bool better_max(const ext &a, const ext &b) { return a.v > b.v || (a.v == b.v && a.lag >= 0 && (b.lag < 0 || a.lag < b.lag)); }
__device__ __forceinline__ bool better_min(const ext &a, const ext &b) { return a.v < b.v || (a.v == b.v && a.lag >= 0 && (b.lag < 0 || a.lag < b.lag)); }

__global__ void fold_periods_kernel(const float2 *__restrict__ data, int n, const long long *__restrict__ periods,
                                    long long step, int min_ses,
                                    float *max_mes, long long *max_lag, float *min_mes, long long *min_lag,
                                    float *mean_mes_est, float *valid_frac,
                                    double hist_min, double hist_bin, int n_bins,
                                    unsigned long long *hist_counts, unsigned long long *hist_total)
{
    __shared__ ext s_max[THREADS], s_min[THREADS];
    __shared__ float s_mean[THREADS];
    __shared__ int s_valid[THREADS];
    __shared__ unsigned int s_hist[MAX_BINS];
    __shared__ unsigned int s_hist_n;

    const int p = blockIdx.x, t = threadIdx.x;
    const long long P = periods[p];
    const long long last = (long long)(n - 1) << KF_SHIFT;
    const long long nph = (P > 0 && step > 0) ? (P + step - 1) / step : 0;

    for (int b = t; b < n_bins; b += THREADS) s_hist[b] = 0;
    if (t == 0) s_hist_n = 0;
    __syncthreads();

    ext bmax = {-INFINITY, -1}, bmin = {INFINITY, -1};
    float mean_acc = 0.0f; int n_valid = 0;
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
        if (valid) {
            if (n_bins > 0) {
                const double x = ((double)mes - hist_min) / hist_bin;
                if (x > -1.0 && x < (double)n_bins) { int hi = (int)x; if (hi >= 0) atomicAdd(&s_hist[hi], 1u); }
            }
            atomicAdd(&s_hist_n, 1u);
            n_valid++; mean_acc += sden;
        }
        if (den.s == 0.0f) mes = 0.0f;
        ext cand = {mes, lag};
        if (better_max(cand, bmax)) bmax = cand;
        if (better_min(cand, bmin)) bmin = cand;
    }
    s_max[t] = bmax; s_min[t] = bmin; s_mean[t] = mean_acc; s_valid[t] = n_valid;
    __syncthreads();
    for (int w = THREADS / 2; w > 0; w >>= 1) {
        if (t < w) {
            if (better_max(s_max[t + w], s_max[t])) s_max[t] = s_max[t + w];
            if (better_min(s_min[t + w], s_min[t])) s_min[t] = s_min[t + w];
            s_mean[t] += s_mean[t + w]; s_valid[t] += s_valid[t + w];
        }
        __syncthreads();
    }
    for (int b = t; b < n_bins; b += THREADS) if (s_hist[b]) atomicAdd(&hist_counts[b], (unsigned long long)s_hist[b]);
    if (t == 0) {
        if (s_hist_n) atomicAdd(hist_total, (unsigned long long)s_hist_n);
        const bool none = nph == 0;
        if (max_mes) max_mes[p] = none ? 0.0f : s_max[0].v;
        if (max_lag) max_lag[p] = s_max[0].lag;
        if (min_mes) min_mes[p] = none ? 0.0f : s_min[0].v;
        if (min_lag) min_lag[p] = s_min[0].lag;
        if (mean_mes_est) mean_mes_est[p] = s_valid[0] ? s_mean[0] / (float)s_valid[0] : 0.0f;
        if (valid_frac) valid_frac[p] = nph ? (float)((double)s_valid[0] / (double)nph) : -1.0f;
    }
}

extern "C" int kfg_fold_periods(const float *corr, const float *norm2, int32_t n,
                                const kf_q *periods, int32_t n_periods, kf_q step, int32_t min_ses,
                                float *max_mes, kf_q *max_lag, float *min_mes, kf_q *min_lag,
                                float *mean_mes_est, float *valid_frac,
                                const kf_hist_spec *hs, double *hist, double *kernel_ms)
{
    if (!kf_params_ok(n, 1, step) || n_periods < 0) return -1;
    const int nb = (hs && hist) ? hs->n_bins : 0;
    if (nb < 0 || nb > MAX_BINS || (nb && !(hs->hist_bin > 0.0))) return -1;
    for (int32_t i = 0; i < n_periods; i++)            /* invalid periods: the kernel treats P <= 0 as empty; cap size */
        if (periods[i] > KF_MAX_PERIOD) return -1;

    float2 *hd = (float2 *)malloc((size_t)n * sizeof(float2));
    if (!hd) return -1;
    for (int32_t i = 0; i < n; i++) { hd[i].x = corr[i]; hd[i].y = norm2[i]; }

    float2 *dd = NULL; long long *dp = NULL, *dlx = NULL, *dln = NULL;
    float *dmx = NULL, *dmn = NULL, *dme = NULL, *dvf = NULL; unsigned long long *dh = NULL, *dht = NULL;
    const size_t np = (size_t)(n_periods > 0 ? n_periods : 1);
    CK(cudaMalloc(&dd, (size_t)n * sizeof(float2)));
    CK(cudaMalloc(&dp, np * sizeof(long long)));
    CK(cudaMalloc(&dmx, np * 4)); CK(cudaMalloc(&dmn, np * 4)); CK(cudaMalloc(&dme, np * 4)); CK(cudaMalloc(&dvf, np * 4));
    CK(cudaMalloc(&dlx, np * 8)); CK(cudaMalloc(&dln, np * 8));
    CK(cudaMalloc(&dh, (size_t)(nb > 0 ? nb : 1) * 8)); CK(cudaMalloc(&dht, 8));
    CK(cudaMemcpy(dd, hd, (size_t)n * sizeof(float2), cudaMemcpyHostToDevice));
    free(hd);
    if (n_periods) CK(cudaMemcpy(dp, periods, (size_t)n_periods * 8, cudaMemcpyHostToDevice));
    CK(cudaMemset(dh, 0, (size_t)(nb > 0 ? nb : 1) * 8)); CK(cudaMemset(dht, 0, 8));

    cudaEvent_t e0, e1; CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1));
    CK(cudaEventRecord(e0));
    if (n_periods)
        fold_periods_kernel<<<n_periods, THREADS>>>(dd, n, dp, step, min_ses, dmx, dlx, dmn, dln, dme, dvf,
                                                    nb ? hs->hist_min : 0.0, nb ? hs->hist_bin : 1.0, nb, dh, dht);
    CK(cudaGetLastError());
    CK(cudaEventRecord(e1)); CK(cudaEventSynchronize(e1));
    float ms = 0; CK(cudaEventElapsedTime(&ms, e0, e1)); if (kernel_ms) *kernel_ms = ms;

    if (n_periods) {
        if (max_mes) CK(cudaMemcpy(max_mes, dmx, (size_t)n_periods * 4, cudaMemcpyDeviceToHost));
        if (min_mes) CK(cudaMemcpy(min_mes, dmn, (size_t)n_periods * 4, cudaMemcpyDeviceToHost));
        if (mean_mes_est) CK(cudaMemcpy(mean_mes_est, dme, (size_t)n_periods * 4, cudaMemcpyDeviceToHost));
        if (valid_frac) CK(cudaMemcpy(valid_frac, dvf, (size_t)n_periods * 4, cudaMemcpyDeviceToHost));
        if (max_lag) CK(cudaMemcpy(max_lag, dlx, (size_t)n_periods * 8, cudaMemcpyDeviceToHost));
        if (min_lag) CK(cudaMemcpy(min_lag, dln, (size_t)n_periods * 8, cudaMemcpyDeviceToHost));
    }
    if (nb) {
        unsigned long long *hc = (unsigned long long *)malloc((size_t)nb * 8), tot = 0;
        CK(cudaMemcpy(hc, dh, (size_t)nb * 8, cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(&tot, dht, 8, cudaMemcpyDeviceToHost));
        for (int b = 0; b < nb; b++) hist[b] = tot ? (double)hc[b] / (double)tot : 0.0;
        free(hc);
    }
    cudaFree(dd); cudaFree(dp); cudaFree(dmx); cudaFree(dmn); cudaFree(dme); cudaFree(dvf);
    cudaFree(dlx); cudaFree(dln); cudaFree(dh); cudaFree(dht);
    cudaEventDestroy(e0); cudaEventDestroy(e1);
    return 0;
}
