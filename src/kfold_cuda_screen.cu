/* kfold_cuda_screen: certified packed-FP16 screening fold with exact FP64 refinement of the possible
 * winners (design and code: GPT-6.3 Astra review "speed_fold", 2026-12-13; integrated, not yet
 * benchmarked). Same contract as kf_fold_periods for max/min MES and lags; diagnostics and unsupported
 * cases go to the CPU reference (logged: they are slow). Enable in kr_search with KR_FOLD_SCREEN=1.
 * Checked on every pod by tools/fold_gpu_check.cu against the CPU reference. */
// src/kfold_cuda.cu
//
// Certified FP16 screening + sparse FP64 refinement.
//
// Compile normally, e.g.
//   nvcc -O3 -std=c++17 -arch=sm_86 -Xptxas=-v \
//        -c src/kfold_cuda.cu -o kfold_cuda.o
//
// Do NOT use --use_fast_math or --ftz=true.
//
// Link against the existing kfold.c implementation.

#include "kfold_cuda.h"
#include "kfold_screen_tile.h"

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <cuda_pipeline.h>
#include <math_constants.h>

#include <algorithm>
#include <cmath>
#include <cfloat>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <new>
#include <vector>

namespace certified_fold {

constexpr int MAX_EVENTS = 4096;
constexpr int SPARSE_CAP = 6;
constexpr int BATCH = 65536;

using Q = kf_q;

// end: number of phases requiring actual folding.
//   -1 => skipped period
//    0 => all phases necessarily have MES zero
//
// signed_m: upper bound on events/phase.
// Negative when a suffix of phases is necessarily zero.
// In that case the first such phase is 'end'.
struct Plan {
    Q P;
    int end;
    int signed_m;
};

struct Candidates {
    int count;
    int zero;                  // earliest known-zero phase, or -1
    int id[SPARSE_CAP];
};

struct Output {
    Q max_lag;
    Q min_lag;
    float maximum;
    float minimum;
};

// ------------------------------------------------------------
// FP32 interval arithmetic for the screened fold.
// ------------------------------------------------------------

struct Bounds {
    float lo;
    float hi;
};

__device__ __forceinline__
Bounds make_bounds(float n, float d, float a, int m)
{
    // d is positive for a phase with at least one counted sample.
    float r = __fdiv_rn(1.0f, __fsqrt_rn(d));
    float w = __fmul_rn(n, r);

    // m <= 4096, so this multiplication is exact.
    float b = (float)m * 0x1p-24f;

    float t = __fmul_rn(__fmul_rn(b, r), r);

    // Positive finite scaled inputs with m <= 4096 have
    // |screened score| far below FLT_MAX. Use finite sentinels.
    if (!(t < 0.125f)) {
        return Bounds{-FLT_MAX, FLT_MAX};
    }

    // Conservative radius, including FP32 roundoff slack.
    float ex = __fadd_rn(__fmul_rn(0.00085f, a), b);
    float ed = __fadd_rn(0.00048f, __fmul_rn(0.625f, t));

    float radius =
        __fadd_rn(__fmul_rn(ex, r),
                  __fmul_rn(ed, fabsf(w)));

    return Bounds{
        __fsub_rd(w, radius),
        __fadd_ru(w, radius)
    };
}

// Transform a non-NaN float to a signed integer whose signed
// ordering agrees with numerical float ordering.
//
// This allows native SM80+ warp integer max reductions.
__device__ __forceinline__
int float_key(float x)
{
    int i = __float_as_int(x);
    return i ^ ((i >> 31) & 0x7fffffff);
}

__device__ __forceinline__
float key_float(int x)
{
    return __int_as_float(x ^ ((x >> 31) & 0x7fffffff));
}

// Used for both maximum and negated minimum.
struct Side {
    float lower;       // largest lower bound
    float first;       // largest upper bound
    float second;      // second-largest upper bound
    int id;

    __device__ __forceinline__
    void init()
    {
        lower = first = second = -CUDART_INF_F;
        id = -1;
    }

    __device__ __forceinline__
    void add(float lo, float hi, int i)
    {
        lower = fmaxf(lower, lo);

        second = fmaxf(second, fminf(first, hi));

        if (hi > first) {
            first = hi;
            id = i;
        }
    }
};

// Two interleaved FP32 accumulator streams.
struct Acc {
    float n, d, a;
    int count;

    __device__ __forceinline__
    void init()
    {
        n = d = a = 0.0f;
        count = 0;
    }

    __device__ __forceinline__
    void add(float2 x)
    {
        n += x.x;
        d += x.y;
        a += fabsf(x.x);
        count += (x.y > 0.0f);
    }
};

__device__ __forceinline__
float2 read_packed(const __half2 *data, Q biased_position)
{
    int k = (int)(biased_position >> KF_SHIFT);

    return __half22float2(data[k]);
}

// ---- tuning variants (GPT-6.3 Astra "optimize_3090", 2026-12-14): for a unit phase step the rounded
// event offsets round(j*P) are the same for every phase, so event j of phase i is sample i + off[j]
// (exact, same rounding); the event count of phase i is m-1 + (i <= last_full_phase). U events are
// loaded before they are consumed; even events still go to a0 and odd ones to a1 in the original
// order, so the sums (and the certified bounds) are unchanged.
enum LoadPolicy : int { LOAD_DEFAULT = 0, LOAD_CG = 2 };
template<int POLICY>
__device__ __forceinline__ __half2 load_half2(const __half2 *p)
{
    if constexpr (POLICY == LOAD_CG) return __ldcg(p);
    else return *p;
}
template<bool TABLE, int POLICY>
__device__ __forceinline__ __half2 load_unit_event(const __half2 *__restrict__ packed, const int *offsets,
                                                   int phase, int event, Q &pos, Q P)
{
    int k;
    if constexpr (TABLE) k = offsets[event] + phase;
    else { k = (int)(pos >> KF_SHIFT) + phase; pos += P; }
    return load_half2<POLICY>(packed + k);
}

// UNIT removes the general fixed-point multiplication for
// phase positions when the phase step is exactly one sample.
template<bool UNIT>
__device__ __forceinline__
Q phase_position(int i, Q step)
{
    if constexpr (UNIT)
        return (Q)i << KF_SHIFT;
    else
        return (Q)i * step;
}

// ------------------------------------------------------------
// Stage 1: certified packed screening.
//
// Each CTA owns one period.
//
// Dense-table encoding per thread:
//   (-1,-1): nothing to recheck
//   (i,-1): one phase
//   (i,j): two phases
//   (-2,-1): recheck all phases owned by this thread
// ------------------------------------------------------------

template<int U, bool TABLE, int POLICY, typename A>
__device__ __forceinline__ void accumulate_unit(const __half2 *__restrict__ packed, const int *offsets,
                                                int phase, int ne, Q P, A &a0, A &a1)
{
    Q pos = KF_HALF;
    int j = 0;
    #pragma unroll 1
    for (; j + U <= ne; j += U) {
        __half2 v[U];
        #pragma unroll
        for (int r = 0; r < U; ++r) v[r] = load_unit_event<TABLE, POLICY>(packed, offsets, phase, j + r, pos, P);
        #pragma unroll
        for (int r = 0; r < U; r += 2) { a0.add(__half22float2(v[r])); a1.add(__half22float2(v[r + 1])); }
    }
    #pragma unroll 1
    for (; j + 2 <= ne; j += 2) {
        __half2 x0 = load_unit_event<TABLE, POLICY>(packed, offsets, phase, j, pos, P);
        __half2 x1 = load_unit_event<TABLE, POLICY>(packed, offsets, phase, j + 1, pos, P);
        a0.add(__half22float2(x0)); a1.add(__half22float2(x1));
    }
    if (j < ne) a0.add(__half22float2(load_unit_event<TABLE, POLICY>(packed, offsets, phase, j, pos, P)));
}

template<int T, bool UNIT, int U = 0, bool TABLE = false, int POLICY = LOAD_DEFAULT>
__global__
void screen_kernel(
    const __half2 *__restrict__ packed,
    const Plan *__restrict__ plans,
    Q last,
    Q step,
    int min_ses,
    Candidates *__restrict__ lists,
    int2 *__restrict__ dense)
{
    const int p = (int)blockIdx.x;
    const int t = (int)threadIdx.x;

    const Plan plan = plans[p];

    if (plan.end <= 0) {
        if (t == 0) {
            lists[p].count = 0;
            lists[p].zero = (plan.end == 0) ? 0 : -1;
        }
        return;
    }

    const Q P = plan.P;
    const Q limit = last + KF_HALF;
    const int m =
        plan.signed_m < 0 ? -plan.signed_m : plan.signed_m;

    extern __shared__ int offsets[];
    int last_full_phase = 0;
    if constexpr (UNIT && U != 0) {
        last_full_phase = (int)((last - (Q)(m - 1) * P) >> KF_SHIFT);
        if constexpr (TABLE)
            for (int j = t; j < m; j += T) offsets[j] = (int)(((Q)j * P + KF_HALF) >> KF_SHIFT);
    }

    __shared__ int shared_hi;
    __shared__ int shared_neg_lo;
    __shared__ int shared_zero;
    __shared__ int shared_count;
    __shared__ int shared_ids[SPARSE_CAP];

    if (t == 0) {
        shared_hi = float_key(-CUDART_INF_F);
        shared_neg_lo = float_key(-CUDART_INF_F);
        shared_zero = (plan.signed_m < 0)
                    ? plan.end : INT_MAX;
        shared_count = 0;
    }

    __syncthreads();

    Side high, low;
    high.init();
    low.init();

    int first_zero = INT_MAX;

    for (int i = t; i < plan.end; i += T) {
        Acc a0, a1;
        a0.init();
        a1.init();
        if constexpr (UNIT && U != 0) {
            accumulate_unit<U, TABLE, POLICY>(packed, offsets, i, m - 1 + (int)(i <= last_full_phase), P, a0, a1);
        } else {
        Q q = phase_position<UNIT>(i, step) + KF_HALF;

        // q is biased by KF_HALF throughout.
        //
        // q <= limit-P guarantees that both positions
        // in this pair are valid.
        while (q <= limit - P) {
            float2 x0 = read_packed(packed, q);

            q += P;

            float2 x1 = read_packed(packed, q);

            q += P;

            a0.add(x0);
            a1.add(x1);
        }

        if (q <= limit) {
            a0.add(read_packed(packed, q));
        }
        }

        int ns = a0.count + a1.count;

        if (ns < min_ses) {
            first_zero = min(first_zero, i);
            continue;
        }

        float n = a0.n + a1.n;
        float d = a0.d + a1.d;
        float a = a0.a + a1.a;

        Bounds b = make_bounds(n, d, a, m);

        high.add(b.lo, b.hi, i);

        // min MES is max of -MES.
        low.add(-b.hi, -b.lo, i);
    }

    // Native warp reductions followed by one atomic per warp.
    const unsigned mask = 0xffffffffu;

    int wh = __reduce_max_sync(mask, float_key(high.lower));
    int wl = __reduce_max_sync(mask, float_key(low.lower));
    int wz = __reduce_min_sync(mask, first_zero);

    if ((t & 31) == 0) {
        atomicMax(&shared_hi, wh);
        atomicMax(&shared_neg_lo, wl);
        atomicMin(&shared_zero, wz);
    }

    __syncthreads();

    float bh = key_float(shared_hi);
    float bl = key_float(shared_neg_lo);

    if (shared_zero != INT_MAX) {
        bh = fmaxf(bh, 0.0f);
        bl = fmaxf(bl, 0.0f);
    }

    int2 record = make_int2(-1, -1);
    int count = 0;

    // If a second upper bound from this stripe can compete,
    // recheck the entire stripe. Never silently discard it.
    bool ambiguous =
        high.second >= bh || low.second >= bl;

    if (ambiguous) {
        record = make_int2(-2, -1);
        count = SPARSE_CAP + 1;
    } else {
        if (high.id >= 0 && high.first >= bh) {
            record.x = high.id;
            count = 1;
        }

        if (low.id >= 0 && low.first >= bl &&
            low.id != record.x) {
            if (count == 0)
                record.x = low.id;
            else
                record.y = low.id;

            ++count;
        }
    }

    // Collect the sparse candidate list. The count only
    // needs to distinguish <= SPARSE_CAP from larger.
    if (count) {
        int base = atomicAdd(&shared_count, count);

        if (!ambiguous && base + count <= SPARSE_CAP) {
            shared_ids[base] = record.x;

            if (count == 2)
                shared_ids[base + 1] = record.y;
        }
    }

    __syncthreads();

    const int total = shared_count;

    if (total > SPARSE_CAP) {
        // All threads write only on the dense path.
        dense[(size_t)p * T + t] = record;
    } else if (t < total) {
        lists[p].id[t] = shared_ids[t];
    }

    if (t == 0) {
        lists[p].count = total;
        lists[p].zero = shared_zero == INT_MAX
                      ? -1 : shared_zero;
    }
}

// ------------------------------------------------------------
// Stage 1, period-tiled variant (KR_SCREEN_TILE=K; unset or 0: screen_kernel above, unchanged).
//
// Neighbouring trial periods read almost the same samples: event j of phase i is sample
// (i*step + KF_HALF + j*P) >> KF_SHIFT, and over K consecutive grid periods these offsets drift
// by only j*dP. screen_kernel reads every sample once per period (end*m ~ n/step reads per
// period, all from L2). Here one block screens K consecutive periods. For each chunk of T
// phases and each group of G events it copies the samples the chunk needs for those events
// (one window of W samples per event, W ~ T*step + j*(Pmax-Pmin) + 2) to shared memory once,
// with cp.async double buffering, and every (phase, period) of the chunk reads its sample from
// there: global/L2 reads drop from K*T*step to about T*step + spread per event and chunk.
// Index arithmetic: src/kfold_screen_tile.h.
//
// Exactness: thread t owns the same phases (t, t+T, ...) of each period as screen_kernel with
// the same T, every (phase, period) adds the same samples in the same event order to the same
// two streams (even events a0, odd a1; the two event counts are kept as one int sum, which is
// all screen_kernel uses), and the per-period finish (bounds, reductions, candidate lists,
// dense records) is screen_kernel's code. So lists, dense and therefore the refine kernels'
// outputs are bitwise those of screen_kernel<T, UNIT> (U = 0).
// ------------------------------------------------------------

struct Acc3 {
    float n, d, a;

    __device__ __forceinline__
    void init() { n = d = a = 0.0f; }

    __device__ __forceinline__
    void add(float2 x, int &count)
    {
        n += x.x;
        d += x.y;
        a += fabsf(x.x);
        count += (x.y > 0.0f);
    }
};

// Per-period finish of a tile: screen_kernel's code after its phase loop, for period p.
template<int T>
__device__ __forceinline__
void tile_finish(
    int p, const Plan &plan, const Side &high, const Side &low, int first_zero,
    Candidates *__restrict__ lists, int2 *__restrict__ dense,
    int *shared_hi, int *shared_neg_lo, int *shared_zero, int *shared_count, int *shared_ids)
{
    const int t = (int)threadIdx.x;

    if (t == 0) {
        *shared_hi = float_key(-CUDART_INF_F);
        *shared_neg_lo = float_key(-CUDART_INF_F);
        *shared_zero = (plan.signed_m < 0)
                     ? plan.end : INT_MAX;
        *shared_count = 0;
    }

    __syncthreads();

    const unsigned mask = 0xffffffffu;

    int wh = __reduce_max_sync(mask, float_key(high.lower));
    int wl = __reduce_max_sync(mask, float_key(low.lower));
    int wz = __reduce_min_sync(mask, first_zero);

    if ((t & 31) == 0) {
        atomicMax(shared_hi, wh);
        atomicMax(shared_neg_lo, wl);
        atomicMin(shared_zero, wz);
    }

    __syncthreads();

    float bh = key_float(*shared_hi);
    float bl = key_float(*shared_neg_lo);

    if (*shared_zero != INT_MAX) {
        bh = fmaxf(bh, 0.0f);
        bl = fmaxf(bl, 0.0f);
    }

    int2 record = make_int2(-1, -1);
    int count = 0;

    bool ambiguous =
        high.second >= bh || low.second >= bl;

    if (ambiguous) {
        record = make_int2(-2, -1);
        count = SPARSE_CAP + 1;
    } else {
        if (high.id >= 0 && high.first >= bh) {
            record.x = high.id;
            count = 1;
        }

        if (low.id >= 0 && low.first >= bl &&
            low.id != record.x) {
            if (count == 0)
                record.x = low.id;
            else
                record.y = low.id;

            ++count;
        }
    }

    if (count) {
        int base = atomicAdd(shared_count, count);

        if (!ambiguous && base + count <= SPARSE_CAP) {
            shared_ids[base] = record.x;

            if (count == 2)
                shared_ids[base + 1] = record.y;
        }
    }

    __syncthreads();

    const int total = *shared_count;

    if (total > SPARSE_CAP) {
        dense[(size_t)p * T + t] = record;
    } else if (t < total) {
        lists[p].id[t] = shared_ids[t];
    }

    if (t == 0) {
        lists[p].count = total;
        lists[p].zero = *shared_zero == INT_MAX
                      ? -1 : *shared_zero;
    }

    // The next period's finish reuses the shared scratch.
    __syncthreads();
}

// Window metadata of one (event, period): unit step {offset, imax}, else {F, imax}.
template<bool UNIT> struct TileMeta;
template<> struct TileMeta<true> { int r; int imax; };
template<> struct alignas(16) TileMeta<false> { long long F; int imax; int pad; };

template<int T, int K, bool UNIT>
__global__ void __launch_bounds__(T)
screen_tile_kernel(
    const __half2 *__restrict__ packed,
    const Plan *__restrict__ plans,
    int np,
    Q last,
    Q step,
    int min_ses,
    int W,
    int G,
    Candidates *__restrict__ lists,
    int2 *__restrict__ dense)
{
    using Meta = TileMeta<UNIT>;

    const int t = (int)threadIdx.x;
    const int p0 = (int)blockIdx.x * K;

    extern __shared__ __align__(16) unsigned char tile_smem[];
    // [2][G][W] half2 windows, then [2][G][K] metadata.
    __half2 *wbuf = reinterpret_cast<__half2 *>(tile_smem);
    const size_t wbytes = ((size_t)2 * G * W * sizeof(__half2) + 15) & ~(size_t)15;
    Meta *mbuf = reinterpret_cast<Meta *>(tile_smem + wbytes);

    __shared__ Plan s_plan[K];
    __shared__ int shared_hi;
    __shared__ int shared_neg_lo;
    __shared__ int shared_zero;
    __shared__ int shared_count;
    __shared__ int shared_ids[SPARSE_CAP];

    if (t < K) {
        // Periods past the batch: end -2 (no output); end <= 0 handled as in screen_kernel.
        s_plan[t] = (p0 + t < np) ? plans[p0 + t] : Plan{0, -2, 0};
    }

    __syncthreads();

    // Tile summary, computed by every thread (K is small): smallest active period
    // (it has the most events) and the largest phase count.
    Q Pmin = 0;
    int maxend = 0;
    #pragma unroll
    for (int k = 0; k < K; ++k) {
        const Plan pl = s_plan[k];
        if (pl.end > 0) {
            if (maxend == 0 || pl.P < Pmin) Pmin = pl.P;
            maxend = max(maxend, pl.end);
        }
    }

    Side high[K], low[K];
    int first_zero[K];
    #pragma unroll
    for (int k = 0; k < K; ++k) {
        high[k].init();
        low[k].init();
        first_zero[k] = INT_MAX;
    }

    if (maxend > 0) {
        const Q nmax = last >> KF_SHIFT;          // last sample index
        const int nchunks = (int)(((long long)maxend + T - 1) / T);
        const Q ts = UNIT ? ((Q)t << KF_SHIFT) : (Q)t * step;

        // Events of chunk c: the most events any of its periods has (phase 0 of the
        // period has m events, its other phases m or fewer; extra events fail imax).
        auto chunk_events = [&](int c) -> int {
            const int base = c * T;
            int J = 0;
            #pragma unroll
            for (int k = 0; k < K; ++k) {
                const Plan pl = s_plan[k];
                if (pl.end > base) {
                    const int m = pl.signed_m < 0 ? -pl.signed_m : pl.signed_m;
                    J = max(J, m);
                }
            }
            return J;
        };

        // Fill buffer b with events [j0, min(j0+G, J)) of chunk c: metadata by plain
        // stores, windows by cp.async (one commit group per call).
        auto stage = [&](int c, int j0, int J, int b) {
            const int base = c * T;
            const Q qbase = UNIT ? ((Q)base << KF_SHIFT) : (Q)base * step;
            Meta *mb = mbuf + (size_t)b * G * K;

            for (int e = t; e < G * K; e += T) {
                const int g = e / K;
                const int k = e - g * K;
                const int j = j0 + g;
                const Plan pl = s_plan[k];
                const int m = pl.signed_m < 0 ? -pl.signed_m : pl.signed_m;
                int64_t F = 0;
                const int imax = (j < J)
                    ? kst_meta(qbase, j, pl.P, m, pl.end, Pmin, last, step, UNIT, &F)
                    : -1;
                Meta mt;
                if constexpr (UNIT) {
                    mt.r = (int)(F >> KF_SHIFT);
                    mt.imax = imax;
                } else {
                    mt.F = F;
                    mt.imax = imax;
                    mt.pad = 0;
                }
                mb[e] = mt;
            }

            __half2 *wb = wbuf + (size_t)b * G * W;
            const int ng = min(G, J - j0);
            for (int g = 0; g < ng; ++g) {
                const Q start = kst_start(qbase, j0 + g, Pmin);
                __half2 *row = wb + (size_t)g * W;
                for (int w = t; w < W; w += T) {
                    const Q idx = start + w;
                    if (idx <= nmax)
                        __pipeline_memcpy_async(row + w, packed + idx, sizeof(__half2));
                }
            }

            __pipeline_commit();
        };

        Acc3 a0[K], a1[K];
        int cnt[K];

        int c = 0, j0 = 0, b = 0;
        int J = chunk_events(0);

        stage(0, 0, J, 0);

        while (c < nchunks) {
            // Prefetch the next step (next event group, or the next chunk's first).
            int nc = c, nj0 = j0 + G, nJ = J;
            if (nj0 >= J) {
                nc = c + 1;
                nj0 = 0;
                nJ = nc < nchunks ? chunk_events(nc) : 0;
            }
            if (nc < nchunks)
                stage(nc, nj0, nJ, b ^ 1);
            else
                __pipeline_commit();               // keep one group per step

            __pipeline_wait_prior(1);
            __syncthreads();

            if (j0 == 0) {
                #pragma unroll
                for (int k = 0; k < K; ++k) {
                    a0[k].init();
                    a1[k].init();
                    cnt[k] = 0;
                }
            }

            const int i = c * T + t;
            const __half2 *wb = wbuf + (size_t)b * G * W;
            const Meta *mb = mbuf + (size_t)b * G * K;
            const int ng = min(G, J - j0);

            // j0 is a multiple of G (even), so event j0+g is even iff g is: a0 / a1 as
            // screen_kernel's pairs, in increasing event order.
            #pragma unroll 1
            for (int g = 0; g < ng; g += 2) {
                {
                    const __half2 *row = wb + (size_t)g * W;
                    const Meta *mg = mb + g * K;
                    #pragma unroll
                    for (int k = 0; k < K; ++k) {
                        const Meta mt = mg[k];
                        if (i <= mt.imax) {
                            int l;
                            if constexpr (UNIT) l = kst_local_unit(t, mt.r);
                            else l = kst_local(ts, mt.F);
                            a0[k].add(__half22float2(row[l]), cnt[k]);
                        }
                    }
                }
                if (g + 1 < ng) {
                    const __half2 *row = wb + (size_t)(g + 1) * W;
                    const Meta *mg = mb + (g + 1) * K;
                    #pragma unroll
                    for (int k = 0; k < K; ++k) {
                        const Meta mt = mg[k];
                        if (i <= mt.imax) {
                            int l;
                            if constexpr (UNIT) l = kst_local_unit(t, mt.r);
                            else l = kst_local(ts, mt.F);
                            a1[k].add(__half22float2(row[l]), cnt[k]);
                        }
                    }
                }
            }

            if (nj0 == 0) {
                // Chunk done: screen_kernel's per-phase code for phase i of each period.
                #pragma unroll
                for (int k = 0; k < K; ++k) {
                    const Plan pl = s_plan[k];
                    if (i < pl.end) {
                        const int m = pl.signed_m < 0 ? -pl.signed_m : pl.signed_m;
                        int ns = cnt[k];

                        if (ns < min_ses) {
                            first_zero[k] = min(first_zero[k], i);
                        } else {
                            float n = a0[k].n + a1[k].n;
                            float d = a0[k].d + a1[k].d;
                            float a = a0[k].a + a1[k].a;

                            Bounds bd = make_bounds(n, d, a, m);

                            high[k].add(bd.lo, bd.hi, i);
                            low[k].add(-bd.hi, -bd.lo, i);
                        }
                    }
                }
            }

            // Buffer b is refilled two steps from now.
            __syncthreads();

            c = nc;
            j0 = nj0;
            J = nJ;
            b ^= 1;
        }

        __pipeline_wait_prior(0);
    }

    #pragma unroll
    for (int k = 0; k < K; ++k) {
        const Plan pl = s_plan[k];
        const int p = p0 + k;

        if (pl.end == -2)
            continue;                              // past the batch

        if (pl.end <= 0) {
            if (t == 0) {
                lists[p].count = 0;
                lists[p].zero = (pl.end == 0) ? 0 : -1;
            }
            continue;
        }

        tile_finish<T>(p, pl, high[k], low[k], first_zero[k], lists, dense,
                       &shared_hi, &shared_neg_lo, &shared_zero, &shared_count, shared_ids);
    }
}

// ------------------------------------------------------------
// FP64 reference-ordered exact evaluation.
// ------------------------------------------------------------

__device__ __forceinline__
double exact_phase(
    const float2 *__restrict__ original,
    Q lag, Q P, Q last,
    int min_ses)
{
    double n = 0.0;
    double d = 0.0;
    int ns = 0;

    for (Q q = lag; q <= last; q += P) {
        int k = (int)((q + KF_HALF) >> KF_SHIFT);
        float2 x = original[k];

        // Explicitly preserve the sequential reference order.
        n = __dadd_rn(n, (double)x.x);
        d = __dadd_rn(d, (double)x.y);

        ns += x.y > 0.0f;
    }

    if (ns < min_ses || d == 0.0)
        return 0.0;

    return __ddiv_rn(n, __dsqrt_rn(d));
}

struct Extrema {
    double hi, lo;
    int ih, il;

    __device__ __forceinline__
    void init()
    {
        hi = -CUDART_INF;
        lo = CUDART_INF;
        ih = il = -1;
    }

    __device__ __forceinline__
    void add(int i, double v)
    {
        if (v > hi ||
            (v == hi && (ih < 0 || i < ih))) {
            hi = v;
            ih = i;
        }

        if (v < lo ||
            (v == lo && (il < 0 || i < il))) {
            lo = v;
            il = i;
        }
    }

    __device__ __forceinline__
    void merge(const Extrema &b)
    {
        if (b.ih >= 0)
            add(b.ih, b.hi);

        if (b.il >= 0)
            add(b.il, b.lo);
    }
};

__device__ __forceinline__
void put_output(Output *out, int p, const Extrema &e, Q step)
{
    Output o;

    if (e.ih < 0) {
        o.maximum = 0.0f;
        o.minimum = 0.0f;
        o.max_lag = -1;
        o.min_lag = -1;
    } else {
        o.maximum = __double2float_rn(e.hi);
        o.minimum = __double2float_rn(e.lo);

        o.max_lag = (Q)e.ih * step;
        o.min_lag = (Q)e.il * step;
    }

    out[p] = o;
}

__device__ __forceinline__
void check_phase(
    const float2 *original, const Plan &plan,
    int i, Q step, Q last, int min_ses,
    Extrema &e)
{
    Q lag = (Q)i * step;

    double v = exact_phase(
        original, lag, plan.P, last, min_ses);

    e.add(i, v);
}

// ------------------------------------------------------------
// Stage 2a: many periods per CTA, one thread per sparse period.
// ------------------------------------------------------------

__global__
void refine_sparse_kernel(
    const float2 *__restrict__ original,
    const Plan *__restrict__ plans,
    const Candidates *__restrict__ lists,
    int np,
    Q last,
    Q step,
    int min_ses,
    Output *__restrict__ out)
{
    int p = (int)(blockIdx.x * blockDim.x + threadIdx.x);

    if (p >= np)
        return;

    int count = lists[p].count;

    if (count > SPARSE_CAP)
        return;

    Plan plan = plans[p];

    Extrema e;
    e.init();

    int zero = lists[p].zero;

    if (zero >= 0)
        e.add(zero, 0.0);

    for (int j = 0; j < count; ++j) {
        int i = lists[p].id[j];

        check_phase(
            original, plan, i, step, last, min_ses, e);
    }

    put_output(out, p, e, step);
}

// ------------------------------------------------------------
// Stage 2b: dense or ambiguous periods.
//
// This never substitutes an approximate result for an exact one.
// ------------------------------------------------------------

template<int T>
__global__
void refine_dense_kernel(
    const float2 *__restrict__ original,
    const Plan *__restrict__ plans,
    const Candidates *__restrict__ lists,
    const int2 *__restrict__ dense,
    Q last,
    Q step,
    int min_ses,
    Output *__restrict__ out)
{
    int p = (int)blockIdx.x;
    int t = (int)threadIdx.x;

    if (lists[p].count <= SPARSE_CAP)
        return;

    Plan plan = plans[p];

    int2 rec = dense[(size_t)p * T + t];

    Extrema e;
    e.init();

    if (t == 0 && lists[p].zero >= 0)
        e.add(lists[p].zero, 0.0);

    if (rec.x == -2) {
        // The screen could not safely retain only one candidate
        // from this stripe. Re-evaluate the entire stripe.
        for (int i = t; i < plan.end; i += T) {
            check_phase(
                original, plan, i, step, last, min_ses, e);
        }
    } else {
        if (rec.x >= 0) {
            check_phase(
                original, plan, rec.x,
                step, last, min_ses, e);
        }

        if (rec.y >= 0) {
            check_phase(
                original, plan, rec.y,
                step, last, min_ses, e);
        }
    }

    __shared__ Extrema temp[T];

    temp[t] = e;
    __syncthreads();

    for (int w = T / 2; w; w >>= 1) {
        if (t < w)
            temp[t].merge(temp[t + w]);

        __syncthreads();
    }

    if (t == 0)
        put_output(out, p, temp[0], step);
}

// ------------------------------------------------------------
// Host utilities.
// ------------------------------------------------------------

template<typename T>
struct DeviceBuffer {
    T *p = nullptr;

    DeviceBuffer() = default;

    DeviceBuffer(const DeviceBuffer &) = delete;
    DeviceBuffer &operator=(const DeviceBuffer &) = delete;

    ~DeviceBuffer()
    {
        if (p)
            cudaFree(p);
    }

    cudaError_t allocate(size_t n)
    {
        return cudaMalloc(
            reinterpret_cast<void **>(&p),
            n * sizeof(T));
    }
};

struct EventPair {
    cudaEvent_t a = nullptr;
    cudaEvent_t b = nullptr;

    ~EventPair()
    {
        if (a) cudaEventDestroy(a);
        if (b) cudaEventDestroy(b);
    }
};

#define CF_CUDA(call)                                                \
    do {                                                             \
        cudaError_t error_ = (call);                                 \
        if (error_ != cudaSuccess) {                                 \
            fprintf(stderr, "CUDA %s:%d: %s\n",                      \
                    __FILE__, __LINE__, cudaGetErrorString(error_)); \
            return -1;                                               \
        }                                                            \
    } while (0)

static int scale_exponent(float largest)
{
    if (largest == 0.0f)
        return 0;

    // Largest scaled value lies in [2^14, 2^15).
    return 14 - std::ilogb(largest);
}

// ---- period-tiled screen dispatch (KR_SCREEN_TILE = 2, 4, 8 or 16 periods per block; unset or
// 0: screen_kernel). A batch whose widest window does not fit the shared-memory budget with at
// least two events per buffer uses screen_kernel; the counts are printed at exit.
constexpr int TILE_GMAX = 8;                       // events per buffer (even)
constexpr size_t TILE_SMEM = 48 * 1024;            // dynamic shared memory budget per block

static long long tile_batches = 0, untiled_batches = 0;
static int tile_k_used = 0;

static void tile_report()
{
    fprintf(stderr, "kfg_fold_periods_screen: KR_SCREEN_TILE=%d: %lld batches tiled, %lld untiled (window too wide)\n",
            tile_k_used, tile_batches, untiled_batches);
}

static int screen_tile_k()
{
    static int k = -1;
    if (k < 0) {
        const char *e = getenv("KR_SCREEN_TILE");
        k = e ? atoi(e) : 0;
        if (k != 2 && k != 4 && k != 8 && k != 16) k = 0;
        if (k) { tile_k_used = k; atexit(tile_report); }
    }
    return k;
}

template<int T, int K, bool UNIT>
static cudaError_t launch_tile_k(
    const __half2 *packed, const Plan *plans, int np, Q last, Q step, int min_ses,
    int W, int G, size_t smem, Candidates *lists, int2 *dense)
{
    auto kf = screen_tile_kernel<T, K, UNIT>;
    if (smem > 48 * 1024) {
        cudaError_t e = cudaFuncSetAttribute(kf, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem);
        if (e != cudaSuccess) return e;
    }
    kf<<<(np + K - 1) / K, T, smem>>>(packed, plans, np, last, step, min_ses, W, G, lists, dense);
    return cudaGetLastError();
}

// 0: launched; 1: window too wide for the budget (use screen_kernel); -1: CUDA error.
template<int T>
static int launch_tile(
    int K, const Plan *hplans, const __half2 *packed, const Plan *plans, int np,
    Q last, Q step, int min_ses, Candidates *lists, int2 *dense)
{
    const bool unit = step == KF_ONE;
    const size_t meta = unit ? sizeof(TileMeta<true>) : sizeof(TileMeta<false>);
    // Widest window the budget allows with two events per buffer.
    const int64_t cap = (int64_t)((TILE_SMEM - 2 * 2 * K * meta - 16) / (2 * 2 * sizeof(__half2)));

    int64_t W = 1;
    for (int s = 0; s < np; s += K) {
        Q pmin = 0, pmax = 0;
        int mmax = 0;
        bool any = false;
        for (int k = 0; k < K && s + k < np; ++k) {
            const Plan &pl = hplans[s + k];
            if (pl.end <= 0) continue;
            const int m = pl.signed_m < 0 ? -pl.signed_m : pl.signed_m;
            if (!any || pl.P < pmin) pmin = pl.P;
            if (!any || pl.P > pmax) pmax = pl.P;
            mmax = std::max(mmax, m);
            any = true;
        }
        if (!any) continue;
        const int64_t w = kst_window_width(T, step, mmax, pmin, pmax, cap);
        if (w < 0) return 1;
        W = std::max(W, w);
    }

    auto smem_of = [&](int G) {
        return (((size_t)2 * G * W * sizeof(__half2) + 15) & ~(size_t)15) + (size_t)2 * G * K * meta;
    };
    int G = TILE_GMAX;
    while (G > 2 && smem_of(G) > TILE_SMEM) G -= 2;
    if (smem_of(G) > TILE_SMEM) return 1;

    const size_t smem = smem_of(G);
    cudaError_t e;
#define KR_TL(K_) (unit ? launch_tile_k<T, K_, true>(packed, plans, np, last, step, min_ses, (int)W, G, smem, lists, dense) \
                        : launch_tile_k<T, K_, false>(packed, plans, np, last, step, min_ses, (int)W, G, smem, lists, dense))
    switch (K) {
    case 2: e = KR_TL(2); break;
    case 4: e = KR_TL(4); break;
    case 8: e = KR_TL(8); break;
    default: e = KR_TL(16); break;
    }
#undef KR_TL
    if (e != cudaSuccess) {
        fprintf(stderr, "CUDA %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(e));
        return -1;
    }
    return 0;
}

template<int T>
static int launch_batch(
    const __half2 *packed,
    const float2 *original,
    const Plan *plans,
    const Plan *hplans,
    int np,
    Q last,
    Q step,
    int min_ses,
    Candidates *lists,
    int2 *dense,
    Output *out)
{
    bool tiled = false;
    if (const int tk = screen_tile_k()) {
        const int rc = launch_tile<T>(tk, hplans, packed, plans, np, last, step, min_ses, lists, dense);
        if (rc < 0)
            return -1;
        tiled = rc == 0;
        ++(tiled ? tile_batches : untiled_batches);
    }

    if (tiled) {
        // screened by screen_tile_kernel
    } else if (step == KF_ONE) {
        static int tu = -1, tt = 0, tp = 0;
        if (tu < 0) {   /* KR_SCREEN_U (0, 4, 8), KR_SCREEN_TABLE (0/1), KR_SCREEN_POLICY (0 default, 2 ld.cg) */
            tu = getenv("KR_SCREEN_U") ? atoi(getenv("KR_SCREEN_U")) : 0;
            tt = getenv("KR_SCREEN_TABLE") ? atoi(getenv("KR_SCREEN_TABLE")) : 0;
            tp = getenv("KR_SCREEN_POLICY") ? atoi(getenv("KR_SCREEN_POLICY")) : 0;
            if (tu != 0 && tu != 4 && tu != 8) tu = 0;
            if (tp != 2) tp = 0;
        }
        const size_t sh = (size_t)MAX_EVENTS * sizeof(int);
#define KR_SV(U_, TB_, PO_) do { auto kf = screen_kernel<T, true, U_, TB_, PO_>; \
            if (TB_) cudaFuncSetAttribute(kf, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)sh); \
            kf<<<np, T, TB_ ? sh : 0>>>(packed, plans, last, step, min_ses, lists, dense); } while (0)
        if (tu == 0) KR_SV(0, false, 0);
        else if (tu == 4 && !tt && !tp) KR_SV(4, false, 0);
        else if (tu == 4 && !tt && tp) KR_SV(4, false, 2);
        else if (tu == 4 && tt && !tp) KR_SV(4, true, 0);
        else if (tu == 4 && tt && tp) KR_SV(4, true, 2);
        else if (tu == 8 && !tt && !tp) KR_SV(8, false, 0);
        else if (tu == 8 && !tt && tp) KR_SV(8, false, 2);
        else if (tu == 8 && tt && !tp) KR_SV(8, true, 0);
        else KR_SV(8, true, 2);
#undef KR_SV
    } else {
        screen_kernel<T, false><<<np, T>>>(
            packed, plans, last, step,
            min_ses, lists, dense);
    }

    CF_CUDA(cudaGetLastError());

    refine_sparse_kernel<<<(np + 127) / 128, 128>>>(
        original, plans, lists, np,
        last, step, min_ses, out);

    CF_CUDA(cudaGetLastError());

    refine_dense_kernel<T><<<np, T>>>(
        original, plans, lists, dense,
        last, step, min_ses, out);

    CF_CUDA(cudaGetLastError());

    return 0;
}

static int run(
    const float *corr,
    const float *norm2,
    int32_t n,
    const Q *periods,
    int32_t n_periods,
    Q step,
    int32_t min_ses,
    float *max_mes,
    Q *max_lag,
    float *min_mes,
    Q *min_lag,
    double *kernel_ms)
{
    const Q last = (Q)(n - 1) << KF_SHIFT;

    std::vector<Plan> hp((size_t)n_periods);

    // The GPU phase index is int32, with room for the loop's
    // final +=T update. Unsupported cases use the CPU reference.
    for (int p = 0; p < n_periods; ++p) {
        Q P = periods[p];

        if (P <= 0 || P > KF_MAX_PERIOD) {
            hp[p] = Plan{0, -1, 0};
            continue;
        }

        Q nph = (P + step - 1) / step;
        Q m = last / P + 1;

        if (m > MAX_EVENTS ||
            nph > (Q)INT_MAX - 256) {
            return 1; // request CPU fallback
        }

        if (m < min_ses) {
            hp[p] = Plan{P, 0, (int)m};
            continue;
        }

        Q active = nph;

        if (m == min_ses) {
            // last - (min_ses-1)*P == last % P here.
            // Avoid a potentially overflowing multiplication.
            active = (last % P) / step + 1;

            if (active > nph)
                active = nph;
        }

        int sm = active < nph ? -(int)m : (int)m;

        hp[p] = Plan{P, (int)active, sm};
    }

    float largest_x = 0.0f;
    float largest_y = 0.0f;

    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(corr[i]) ||
            !std::isfinite(norm2[i]) ||
            norm2[i] < 0.0f ||
            (norm2[i] == 0.0f && corr[i] != 0.0f)) {
            return -1;
        }

        largest_x = std::max(largest_x, std::fabs(corr[i]));
        largest_y = std::max(largest_y, norm2[i]);
    }

    // Exact shortcut, including the smallest-lag tie rule.
    if (largest_x == 0.0f) {
        for (int p = 0; p < n_periods; ++p) {
            Q lag = hp[p].end < 0 ? -1 : 0;

            if (max_mes) max_mes[p] = 0.0f;
            if (min_mes) min_mes[p] = 0.0f;
            if (max_lag) max_lag[p] = lag;
            if (min_lag) min_lag[p] = lag;
        }

        return 0;
    }

    int sx = scale_exponent(largest_x);
    int sy = scale_exponent(largest_y);

    std::vector<float2> hf((size_t)n);
    std::vector<__half2> hh((size_t)n);

    for (int i = 0; i < n; ++i) {
        hf[i] = make_float2(corr[i], norm2[i]);

        // Scale in double to avoid premature binary32 underflow.
        double xd = std::scalbn((double)corr[i], sx);
        double yd = std::scalbn((double)norm2[i], sy);

        float x = (float)xd;
        float y = (float)yd;

        if (norm2[i] > 0.0f)
            y = std::max(y, 0x1p-24f);
        else
            y = 0.0f;

        hh[i] = __floats2half2_rn(x, y);
    }

    std::vector<Output> results((size_t)n_periods);

    DeviceBuffer<float2> df;
    DeviceBuffer<__half2> dh;
    DeviceBuffer<Plan> dp;
    DeviceBuffer<Output> dout;
    DeviceBuffer<Candidates> dc;
    DeviceBuffer<int2> dense;

    int capacity = std::min((int)n_periods, BATCH);

    CF_CUDA(df.allocate((size_t)n));
    CF_CUDA(dh.allocate((size_t)n));
    CF_CUDA(dp.allocate((size_t)n_periods));
    CF_CUDA(dout.allocate((size_t)n_periods));
    CF_CUDA(dc.allocate((size_t)capacity));
    CF_CUDA(dense.allocate((size_t)capacity * 256));

    CF_CUDA(cudaMemcpy(
        df.p, hf.data(), (size_t)n * sizeof(float2),
        cudaMemcpyHostToDevice));

    CF_CUDA(cudaMemcpy(
        dh.p, hh.data(), (size_t)n * sizeof(__half2),
        cudaMemcpyHostToDevice));

    CF_CUDA(cudaMemcpy(
        dp.p, hp.data(), (size_t)n_periods * sizeof(Plan),
        cudaMemcpyHostToDevice));

    EventPair events;

    CF_CUDA(cudaEventCreate(&events.a));
    CF_CUDA(cudaEventCreate(&events.b));

    CF_CUDA(cudaEventRecord(events.a));

    // The supplied grid is sorted. The dispatch still works
    // correctly for unsorted grids: the choice of T is only
    // a performance decision.
    for (int base = 0; base < n_periods;) {
        int nb = std::min(BATCH, (int)n_periods - base);

        int representative = hp[base + nb / 2].end;

        int status;

        static int small_max = getenv("KR_SCREEN_SMALL") ? atoi(getenv("KR_SCREEN_SMALL")) : 512;   /* phases: 128-thread blocks up to this */
        if (representative > 0 && representative <= small_max) {
            status = launch_batch<128>(
                dh.p, df.p, dp.p + base, hp.data() + base, nb,
                last, step, min_ses,
                dc.p, dense.p, dout.p + base);
        } else {
            status = launch_batch<256>(
                dh.p, df.p, dp.p + base, hp.data() + base, nb,
                last, step, min_ses,
                dc.p, dense.p, dout.p + base);
        }

        if (status != 0)
            return -1;

        base += nb;
    }

    CF_CUDA(cudaEventRecord(events.b));
    CF_CUDA(cudaEventSynchronize(events.b));

    float ms = 0.0f;

    CF_CUDA(cudaEventElapsedTime(&ms, events.a, events.b));

    CF_CUDA(cudaMemcpy(
        results.data(), dout.p,
        (size_t)n_periods * sizeof(Output),
        cudaMemcpyDeviceToHost));

    // Stage all results before modifying the caller's outputs.
    for (int p = 0; p < n_periods; ++p) {
        const Output &o = results[p];

        if (max_mes) max_mes[p] = o.maximum;
        if (min_mes) min_mes[p] = o.minimum;
        if (max_lag) max_lag[p] = o.max_lag;
        if (min_lag) min_lag[p] = o.min_lag;
    }

    if (kernel_ms)
        *kernel_ms = ms;

    return 0;
}

#undef CF_CUDA

} // namespace certified_fold

extern "C"
void kfg_screen_tile_stats(long long *tiled, long long *untiled)
{
    if (tiled) *tiled = certified_fold::tile_batches;
    if (untiled) *untiled = certified_fold::untiled_batches;
}

extern "C"
int kfg_fold_periods_screen(
    const float *corr,
    const float *norm2,
    int32_t n,
    const kf_q *periods,
    int32_t n_periods,
    kf_q step,
    int32_t min_ses,
    float *max_mes,
    kf_q *max_lag,
    float *min_mes,
    kf_q *min_lag,
    float *mean_mes_est,
    float *valid_frac,
    const kf_hist_spec *hs,
    double *hist,
    double *kernel_ms)
{
    if (!kf_params_ok(n, 1, step) || n_periods < 0)
        return -1;

    if (kernel_ms)
        *kernel_ms = 0.0;

    auto reference = [&]() {
        fprintf(stderr, "kfg_fold_periods_screen: CPU reference used (%d periods)\n", (int)n_periods);
        return kf_fold_periods(
            corr, norm2, n,
            periods, n_periods, step, min_ses,
            max_mes, max_lag, min_mes, min_lag,
            mean_mes_est, valid_frac, hs, hist);
    };

    // Diagnostics need every phase, so a winners-only screen
    // cannot be used for those requests.
    if (n_periods == 0 ||
        mean_mes_est || valid_frac || (hs && hist) ||
        min_ses <= 0 || step > KF_ONE) {
        return reference();
    }

    try {
        int rc = certified_fold::run(
            corr, norm2, n,
            periods, n_periods, step, min_ses,
            max_mes, max_lag, min_mes, min_lag,
            kernel_ms);

        if (rc == 1) {
            /* Unsupported by the screen: more than MAX_EVENTS transits per phase (periods below about
               0.35 d over 4 years, ultra-short-period searches) or an over-long phase index. The exact
               GPU fold (kfg_fold_periods, no event limit; within 2e-5 of the CPU, not bitwise) is used:
               the CPU reference took over 30 minutes per star there (injB2/injC2, 2026-12-15). */
            fprintf(stderr, "kfg_fold_periods_screen: unsupported by the screen, exact GPU fold used (%d periods)\n", (int)n_periods);
            if (kfg_fold_periods(corr, norm2, n, periods, n_periods, step, min_ses,
                                 max_mes, max_lag, min_mes, min_lag, NULL, NULL, NULL, NULL, kernel_ms) == 0)
                return 0;
            return reference();
        }

        return rc;
    }
    catch (const std::bad_alloc &) {
        return -1;
    }
    catch (...) {
        return -1;
    }
}
