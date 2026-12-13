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

#define WARPS (THREADS / 32)
__device__ __forceinline__ ext shfl_ext(const ext &e, int off) {
    ext o; o.v = __shfl_down_sync(0xffffffffu, e.v, off); o.lag = __shfl_down_sync(0xffffffffu, e.lag, off); return o;
}

/* Block per period. Reductions: warp shuffles, then 8 warp results in shared memory.
 * Histogram: dynamic shared 32-bit counters sized to n_bins (a block counts at most nph phases;
 * the host refuses nph >= 2^32). The histogram total equals the block's valid-phase count, so it is
 * added once per block instead of once per valid phase. */
__global__ void fold_periods_kernel(const float2 *__restrict__ data, int n, const long long *__restrict__ periods,
                                    long long step, int min_ses,
                                    float *max_mes, long long *max_lag, float *min_mes, long long *min_lag,
                                    float *mean_mes_est, float *valid_frac,
                                    double hist_min, double hist_bin, int n_bins,
                                    unsigned long long *hist_counts, unsigned long long *hist_total)
{
    extern __shared__ unsigned int s_hist[];
    __shared__ ext w_max[WARPS], w_min[WARPS];
    __shared__ float w_mean[WARPS];
    __shared__ long long w_valid[WARPS];

    const int p = blockIdx.x, t = threadIdx.x, lane = t & 31, warp = t >> 5;
    const long long P = periods[p];
    const long long last = (long long)(n - 1) << KF_SHIFT;
    /* periods outside (0, KF_MAX_PERIOD] are skipped, as in the CPU reference: MES 0, lags -1, valid fraction -1 */
    const long long nph = (P > 0 && P <= KF_MAX_PERIOD && step > 0) ? (P + step - 1) / step : 0;

    for (int b = t; b < n_bins; b += THREADS) s_hist[b] = 0;
    __syncthreads();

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
        if (valid) {
            if (n_bins > 0) {
                const double x = ((double)mes - hist_min) / hist_bin;
                if (x > -1.0 && x < (double)n_bins) { int hi = (int)x; if (hi >= 0) atomicAdd(&s_hist[hi], 1u); }
            }
            n_valid++; mean_acc += sden;
        }
        ext cand = {mes, lag};
        if (better_max(cand, bmax)) bmax = cand;
        if (better_min(cand, bmin)) bmin = cand;
    }
    for (int off = 16; off > 0; off >>= 1) {
        ext omax = shfl_ext(bmax, off), omin = shfl_ext(bmin, off);
        if (better_max(omax, bmax)) bmax = omax;
        if (better_min(omin, bmin)) bmin = omin;
        mean_acc += __shfl_down_sync(0xffffffffu, mean_acc, off);
        n_valid  += __shfl_down_sync(0xffffffffu, n_valid, off);
    }
    if (lane == 0) { w_max[warp] = bmax; w_min[warp] = bmin; w_mean[warp] = mean_acc; w_valid[warp] = n_valid; }
    __syncthreads();
    for (int b = t; b < n_bins; b += THREADS) if (s_hist[b]) atomicAdd(&hist_counts[b], (unsigned long long)s_hist[b]);
    if (t == 0) {
        ext m = w_max[0], q = w_min[0]; float sm = w_mean[0]; long long sv = w_valid[0];
        for (int w = 1; w < WARPS; w++) {
            if (better_max(w_max[w], m)) m = w_max[w];
            if (better_min(w_min[w], q)) q = w_min[w];
            sm += w_mean[w]; sv += w_valid[w];
        }
        if (sv && n_bins > 0) atomicAdd(hist_total, (unsigned long long)sv);
        const bool none = nph == 0;
        if (max_mes) max_mes[p] = none ? 0.0f : m.v;
        if (max_lag) max_lag[p] = m.lag;
        if (min_mes) min_mes[p] = none ? 0.0f : q.v;
        if (min_lag) min_lag[p] = q.lag;
        if (mean_mes_est) mean_mes_est[p] = sv ? (float)((double)sm / (double)sv) : 0.0f;
        if (valid_frac) valid_frac[p] = nph ? (float)((double)sv / (double)nph) : -1.0f;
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
    for (int32_t i = 0; i < n_periods; i++)              /* 32-bit block histogram counters: at most 2^32 - 1 phases */
        if (periods[i] > 0 && periods[i] <= KF_MAX_PERIOD && kf_num_phases(periods[i], step) > 0xffffffffLL) return -1;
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
    fold_periods_kernel<<<n_periods, THREADS, (size_t)nb * sizeof(unsigned int)>>>(dd, n, dp, step, min_ses, dmx, dlx, dmn, dln, dme, dvf,
                                                nb ? hs->hist_min : 0.0, nb ? hs->hist_bin : 1.0, nb, dh, dht);
    CKG(cudaGetLastError());
    CKG(cudaEventRecord(e1)); CKG(cudaEventSynchronize(e1));
    CKG(cudaEventElapsedTime(&ms, e0, e1));
    /* stage every result first, so a failed copy never leaves the caller's outputs half-written */
    CKG(cudaMemcpy(o_mx, dmx, np * 4, cudaMemcpyDeviceToHost)); CKG(cudaMemcpy(o_mn, dmn, np * 4, cudaMemcpyDeviceToHost));
    CKG(cudaMemcpy(o_me, dme, np * 4, cudaMemcpyDeviceToHost)); CKG(cudaMemcpy(o_vf, dvf, np * 4, cudaMemcpyDeviceToHost));
    CKG(cudaMemcpy(o_lx, dlx, np * 8, cudaMemcpyDeviceToHost)); CKG(cudaMemcpy(o_ln, dln, np * 8, cudaMemcpyDeviceToHost));
    CKG(cudaMemcpy(hc, dh, nbz * 8, cudaMemcpyDeviceToHost)); CKG(cudaMemcpy(&tot, dht, 8, cudaMemcpyDeviceToHost));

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
