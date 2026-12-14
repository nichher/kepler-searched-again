/* kfold_cuda_screen (period-tiled variant: GPT-6.3 "tile_3090", 2026-12-14, KR_SCREEN_TILE=G KR_SCREEN_CHUNK=C, off by default): certified packed-FP16 screening fold with exact FP64 refinement of the possible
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

// Native integer warp reductions are available on SM80+.
// The screen always calls these with a full, participating warp.
__device__ __forceinline__
int screen_warp_max(int x)
{
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    return __reduce_max_sync(0xffffffffu, x);
#else
    #pragma unroll
    for (int d = 16; d != 0; d >>= 1) {
        int y = __shfl_xor_sync(0xffffffffu, x, d);
        x = max(x, y);
    }
    return x;
#endif
}

__device__ __forceinline__
int screen_warp_min(int x)
{
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    return __reduce_min_sync(0xffffffffu, x);
#else
    #pragma unroll
    for (int d = 16; d != 0; d >>= 1) {
        int y = __shfl_xor_sync(0xffffffffu, x, d);
        x = min(x, y);
    }
    return x;
#endif
}

// ------------------------------------------------------------
// Period-tiled certified screening.
//
// One CTA owns G periods and C consecutive unit-step phases.
//
// The CTA writes one Bounds record per ACTIVE phase. A reversed
// interval is an internal sentinel for a known-zero phase.
//
// The independently launched candidate kernel reconstructs exactly
// the original period-wide T-stripe reduction.
//
// No intermediate FP32 sums are rounded or written to memory.
// ------------------------------------------------------------

constexpr int TILE_PANEL = 32;

// Maximum extra samples beyond C in either shared-memory buffer.
// This is a PERFORMANCE limitation, not a correctness assumption.
//
// A wider tile uses a direct-load event tail instead.
template<int G>
struct TileWindow {
    static constexpr int EXTRA = G * 96;
};

__device__ __forceinline__
int tile_abs_m(const Plan &p)
{
    return p.signed_m < 0 ? -p.signed_m : p.signed_m;
}

__device__ __forceinline__
int tile_offset(int event, Q period)
{
    return (int)(((Q)event * period + KF_HALF) >> KF_SHIFT);
}

// A valid make_bounds result is never a reversed interval.
__device__ __forceinline__
Bounds tile_zero_bounds()
{
    return Bounds{1.0f, -1.0f};
}

__device__ __forceinline__
bool tile_is_zero(const Bounds &b)
{
    return b.lo > b.hi;
}

struct TileHeader {
    Q pmin;
    Q pmax;
    int width;       // Number of lags needed by at least one plan.
    int common;      // Even-length, fully valid event prefix.
};

// Called by one thread after the active plans have been collected.
//
// Every active plan has end > lag0. Inactive plans have end=-1.
template<int G>
__device__ __forceinline__
TileHeader make_tile_header(
    const Plan *sp,
    int lag0,
    int chunk,
    Q last)
{
    Q pmin = 0;
    Q pmax = 0;

    int max_end = lag0;
    int max_period_index = -1;

    #pragma unroll 1
    for (int g = 0; g < G; ++g) {
        const Plan q = sp[g];

        if (q.end <= lag0)
            continue;

        if (pmin == 0 || q.P < pmin)
            pmin = q.P;

        if (q.P > pmax) {
            pmax = q.P;
            max_period_index = g;
        }

        max_end = max(max_end, q.end);
    }

    // The caller has already established that a plan is active.
    const int width = min(chunk, max_end - lag0);
    const int last_lag = lag0 + width - 1;

    const Plan largest = sp[max_period_index];

    const int m = tile_abs_m(largest);

    const int last_full_phase =
        (int)((last - (Q)(m - 1) * pmax) >> KF_SHIFT);

    // last_lag < ceil(pmax / KF_ONE), because max_end is
    // bounded by the phase count of the largest active period.
    //
    // Therefore its valid event count is m or m-1.
    int common =
        m - 1 + (int)(last_lag <= last_full_phase);

    common &= ~1;

    // Guarantee that the actual rounded event windows fit.
    //
    // For non-negative A,B:
    // round(A+B) - round(A) <= ceil(B).
    //
    // Restrict the common prefix rather than rejecting the tile.
    // There is at most one slow path into this loop per CTA.
    if (common > 0 && pmax != pmin) {
        const Q delta = pmax - pmin;

        // The product is safe: common-1 is a valid event
        // index for pmax, and delta <= pmax.
        const Q span = (Q)(common - 1) * delta;

        constexpr int extra = TileWindow<G>::EXTRA;

        if ((span >> KF_SHIFT) >= extra) {
            // Largest event j with j*delta < extra*KF_ONE.
            //
            // This is deliberately conservative by at most
            // one sample on exact-integer boundaries.
            //
            // Use last as an upper bound when constructing the
            // fixed-point threshold, avoiding unnecessary wide
            // products for unusual fixed-point configurations.
            Q threshold;

            if ((last >> KF_SHIFT) < extra) {
                // This branch cannot require a narrower prefix
                // when span <= last, but keep it well-defined.
                threshold = last;
            } else {
                threshold = (Q)extra * KF_ONE - 1;
            }

            const Q max_j = threshold / delta;

            if (max_j < (Q)(common - 1)) {
                common = (int)(max_j + 1);
                common &= ~1;
            }
        }
    }

    return TileHeader{pmin, pmax, width, common};
}

// ------------------------------------------------------------
// Shared-memory window transfer.
//
// All copies are four bytes and naturally aligned. A __half2 is
// one shared-memory bank word.
//
// SM80+: real global-to-shared asynchronous copies.
// SM75:  ordinary load/store with the same CTA barriers.
// ------------------------------------------------------------

template<int NT>
__device__ __forceinline__
void tile_stage_window(
    __half2 *dst,
    const __half2 *__restrict__ packed,
    int begin,
    int length)
{
    const int t = (int)threadIdx.x;

    #pragma unroll 1
    for (int k = t; k < length; k += NT) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
        __pipeline_memcpy_async(
            dst + k,
            packed + begin + k,
            sizeof(__half2));
#else
        dst[k] = packed[begin + k];
#endif
    }

#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    __pipeline_commit();
#endif
}

__device__ __forceinline__
void tile_wait_window()
{
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    __pipeline_wait_prior(0);
#endif

    // Each thread waits for its own copies. The CTA barrier
    // makes all producer threads' writes visible to all consumers.
    __syncthreads();
}

// ------------------------------------------------------------
// Direct tail.
//
// common is always even, so the first event here goes into a0.
// This preserves both original accumulator streams exactly.
// ------------------------------------------------------------

__device__ __forceinline__
void tile_direct_tail(
    const __half2 *__restrict__ packed,
    int phase,
    Q period,
    int common,
    int ne,
    Acc &a0,
    Acc &a1)
{
    int j = common;

    #pragma unroll 1
    for (; j + 1 < ne; j += 2) {
        const Q q = (Q)j * period + KF_HALF;

        const int k0 =
            phase + (int)(q >> KF_SHIFT);

        const int k1 =
            phase + (int)((q + period) >> KF_SHIFT);

        const __half2 v0 = packed[k0];
        const __half2 v1 = packed[k1];

        a0.add(__half22float2(v0));
        a1.add(__half22float2(v1));
    }

    if (j < ne) {
        const int k = phase + tile_offset(j, period);
        a0.add(__half22float2(packed[k]));
    }
}

// ------------------------------------------------------------
// Thread mapping.
//
// R is the number of periods accumulated by one thread.
// NT = C * (G/R).
//
// Each cohort of C threads owns R periods and all C lags.
// Different cohorts reuse the same shared-memory windows.
//
// C is a multiple of 32, so each warp is entirely within one
// cohort and accesses consecutive lag positions.
// ------------------------------------------------------------

template<int G, int C>
struct TileShape {
    static_assert(G == 4 || G == 8 || G == 16,
                  "unsupported period tile");
    static_assert(C == 128 || C == 256 ||
                  C == 512 || C == 1024,
                  "unsupported lag chunk");

    // Keep the usual launches around 256-512 threads where
    // possible. The 1024-lag configurations necessarily require
    // at least 1024 threads under this full-window mapping.
    static constexpr int R =
        C == 128 ? (G == 4 ? 2 : G == 8 ? 2 : 4) :
        C == 256 ? (G == 4 ? 4 : G == 8 ? 4 : 8) :
        G;

    static constexpr int NT = C * (G / R);

    static_assert(G % R == 0, "invalid cohort shape");
    static_assert(NT <= 1024, "CTA too large");
    static_assert(NT % 32 == 0, "partial warp");
};

// ------------------------------------------------------------
// Main period-tiled bounds kernel.
// ------------------------------------------------------------

template<int G, int C, int R>
__global__ __launch_bounds__(C * (G / R))
void screen_tile_bounds_kernel(
    const __half2 *__restrict__ packed,
    const Plan *__restrict__ plans,
    int np,
    Q last,
    int min_ses,
    Bounds *__restrict__ rows,
    int pitch)
{
    constexpr int NT = C * (G / R);
    constexpr int EXTRA = TileWindow<G>::EXTRA;
    constexpr int WINDOW = C + EXTRA;
    constexpr int PANEL = TILE_PANEL;

    static_assert((PANEL & 1) == 0,
                  "event panel must contain pairs");
    static_assert(G % R == 0, "invalid period cohort");
    static_assert(NT <= 1024, "too many CTA threads");

    const int t = (int)threadIdx.x;

    const int group0 = (int)blockIdx.x * G;
    const int lag0 = (int)blockIdx.y * C;

    const int cohort = t / C;
    const int lane = t - cohort * C;
    const int first_g = cohort * R;

    const int phase = lag0 + lane;

    __shared__ Plan sp[G];
    __shared__ TileHeader hdr;

    // Metadata for up to PANEL consecutive events.
    //
    // relative[j*G+g] is period g's sample offset relative
    // to the start of event j's staged window.
    __shared__ int relative[PANEL * G];
    __shared__ int begin[PANEL];
    __shared__ int length[PANEL];

    // Use explicitly aligned raw storage, avoiding any dependence
    // on shared-memory construction of CUDA half wrapper types.
    __shared__ __align__(16)
        unsigned char window_storage[
            2 * WINDOW * sizeof(__half2)];

    __half2 *win0 =
        reinterpret_cast<__half2 *>(window_storage);

    __half2 *win1 = win0 + WINDOW;

    // Collect only the plans that have active phases in this
    // particular lag chunk. This handles:
    //
    //   - an incomplete final period tile;
    //   - skipped periods;
    //   - end==0;
    //   - differing phase counts;
    //   - chunks beyond an individual period's end.
    int active = 0;

    if (t < G) {
        const int p = group0 + t;

        Plan q{0, -1, 0};

        if (p < np) {
            const Plan in = plans[p];

            if (in.end > lag0) {
                q = in;
                active = 1;
            }
        }

        sp[t] = q;
    }

    // Uniform early exit for completely empty chunks.
    if (!__syncthreads_or(active))
        return;

    if (t == 0) {
        hdr = make_tile_header<G>(
            sp, lag0, C, last);
    }

    __syncthreads();

    const Q pmin = hdr.pmin;
    const Q pmax = hdr.pmax;
    const int width = hdr.width;
    const int common = hdr.common;

    // Dummy accesses by inactive lanes stay within the actual
    // staged window. Such lanes never write output records.
    const int shared_lane = min(lane, width - 1);

    Acc a0[R];
    Acc a1[R];

    #pragma unroll
    for (int r = 0; r < R; ++r) {
        a0[r].init();
        a1[r].init();
    }

    // --------------------------------------------------------
    // Common prefix: panels of even/odd event pairs.
    // --------------------------------------------------------

    #pragma unroll 1
    for (int panel0 = 0;
         panel0 < common;
         panel0 += PANEL) {

        const int count = min(PANEL, common - panel0);

        // Cooperatively prepare the fixed-point event metadata.
        //
        // No arithmetic here uses approximate periods. All
        // products are for events in the common valid prefix.
        //
        // A thread prepares one or more (event,period) pairs.
        #pragma unroll 1
        for (int z = t; z < count * G; z += NT) {
            const int j = z / G;
            const int g = z - j * G;
            const int event = panel0 + j;

            const Q pg =
                sp[g].end > lag0 ? sp[g].P : pmin;

            const int lo = tile_offset(event, pmin);
            const int at = tile_offset(event, pg);

            relative[z] = at - lo;

            if (g == 0) {
                const int hi =
                    tile_offset(event, pmax);

                begin[j] = lag0 + lo;
                length[j] = width + (hi - lo);
            }
        }

        __syncthreads();

        // Preload the first even event of this panel.
        tile_stage_window<NT>(
            win0,
            packed,
            begin[0],
            length[0]);

        #pragma unroll 1
        for (int j = 0; j < count; j += 2) {

            // Make the current even window visible.
            //
            // The barrier also establishes that all threads
            // finished consuming the previous odd window.
            tile_wait_window();

            // Start copying the odd event while consuming
            // the current even event.
            tile_stage_window<NT>(
                win1,
                packed,
                begin[j + 1],
                length[j + 1]);

            #pragma unroll
            for (int r = 0; r < R; ++r) {
                const int g = first_g + r;

                const int k =
                    shared_lane + relative[j * G + g];

                const __half2 v = win0[k];

                a0[r].add(__half22float2(v));
            }

            // Wait for the odd event, and ensure the even
            // window is no longer being read by any thread.
            tile_wait_window();

            if (j + 2 < count) {
                tile_stage_window<NT>(
                    win0,
                    packed,
                    begin[j + 2],
                    length[j + 2]);
            }

            #pragma unroll
            for (int r = 0; r < R; ++r) {
                const int g = first_g + r;

                const int k =
                    shared_lane +
                    relative[(j + 1) * G + g];

                const __half2 v = win1[k];

                a1[r].add(__half22float2(v));
            }
        }

        // No asynchronous copy remains pending at the end of
        // a panel. Protect metadata and the final odd window
        // before starting the next panel.
        __syncthreads();
    }

    // --------------------------------------------------------
    // Per-period direct tails and certified bounds.
    // --------------------------------------------------------

    #pragma unroll
    for (int r = 0; r < R; ++r) {
        const int g = first_g + r;
        const Plan plan = sp[g];

        // Inactive plans have end=-1. This also excludes
        // inactive lanes in a partial phase chunk.
        if (phase < plan.end) {
            const int p = group0 + g;
            const int m = tile_abs_m(plan);

            const int last_full_phase =
                (int)((last - (Q)(m - 1) * plan.P)
                      >> KF_SHIFT);

            const int ne =
                m - 1 + (int)(phase <= last_full_phase);

            tile_direct_tail(
                packed,
                phase,
                plan.P,
                common,
                ne,
                a0[r],
                a1[r]);

            const int ns =
                a0[r].count + a1[r].count;

            Bounds b;

            if (ns < min_ses) {
                b = tile_zero_bounds();
            } else {
                const float n = a0[r].n + a1[r].n;
                const float d = a0[r].d + a1[r].d;
                const float a = a0[r].a + a1[r].a;

                b = make_bounds(n, d, a, m);
            }

            rows[(size_t)p * (size_t)pitch +
                 (size_t)phase] = b;
        }
    }
}

// ------------------------------------------------------------
// Period-wide certified screening / candidate selection.
//
// REPLAY=false:
//     Existing screen. Fold samples and construct bounds.
//
// REPLAY=true:
//     Read bounds produced by screen_tile_bounds_kernel.
//
// Both paths preserve the same period-wide T-stripe candidate
// algorithm and the same dense-record encoding.
// ------------------------------------------------------------

template<
    int T,
    bool UNIT,
    int U = 0,
    bool TABLE = false,
    int POLICY = LOAD_DEFAULT,
    bool REPLAY = false>
__global__
void screen_kernel(
    const __half2 *__restrict__ packed,
    const Plan *__restrict__ plans,
    Q last,
    Q step,
    int min_ses,
    Candidates *__restrict__ lists,
    int2 *__restrict__ dense,
    const Bounds *__restrict__ rows,
    int pitch)
{
    static_assert(!REPLAY || UNIT,
                  "tiled bounds require unit phase step");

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
        plan.signed_m < 0
        ? -plan.signed_m
        : plan.signed_m;

    extern __shared__ int offsets[];

    int last_full_phase = 0;

    if constexpr (!REPLAY && UNIT && U != 0) {
        last_full_phase =
            (int)((last - (Q)(m - 1) * P)
                  >> KF_SHIFT);

        if constexpr (TABLE) {
            for (int j = t; j < m; j += T) {
                offsets[j] =
                    (int)(((Q)j * P + KF_HALF)
                          >> KF_SHIFT);
            }
        }
    }

    __shared__ int shared_hi;
    __shared__ int shared_neg_lo;
    __shared__ int shared_zero;
    __shared__ int shared_count;
    __shared__ int shared_ids[SPARSE_CAP];

    if (t == 0) {
        shared_hi = float_key(-CUDART_INF_F);
        shared_neg_lo = float_key(-CUDART_INF_F);

        shared_zero =
            (plan.signed_m < 0)
            ? plan.end
            : INT_MAX;

        shared_count = 0;
    }

    __syncthreads();

    Side high, low;
    high.init();
    low.init();

    int first_zero = INT_MAX;

    for (int i = t; i < plan.end; i += T) {
        Bounds b;

        if constexpr (REPLAY) {
            b = rows[(size_t)p * (size_t)pitch +
                     (size_t)i];

            if (tile_is_zero(b)) {
                first_zero = min(first_zero, i);
                continue;
            }
        } else {
            Acc a0, a1;
            a0.init();
            a1.init();

            if constexpr (UNIT && U != 0) {
                const int ne =
                    m - 1 + (int)(i <= last_full_phase);

                accumulate_unit<U, TABLE, POLICY>(
                    packed,
                    offsets,
                    i,
                    ne,
                    P,
                    a0,
                    a1);
            } else {
                Q q =
                    phase_position<UNIT>(i, step) +
                    KF_HALF;

                while (q <= limit - P) {
                    const float2 x0 =
                        read_packed(packed, q);

                    q += P;

                    const float2 x1 =
                        read_packed(packed, q);

                    q += P;

                    a0.add(x0);
                    a1.add(x1);
                }

                if (q <= limit) {
                    a0.add(read_packed(packed, q));
                }
            }

            const int ns = a0.count + a1.count;

            if (ns < min_ses) {
                first_zero = min(first_zero, i);
                continue;
            }

            const float n = a0.n + a1.n;
            const float d = a0.d + a1.d;
            const float a = a0.a + a1.a;

            b = make_bounds(n, d, a, m);
        }

        high.add(b.lo, b.hi, i);
        low.add(-b.hi, -b.lo, i);
    }

    const int wh =
        screen_warp_max(float_key(high.lower));

    const int wl =
        screen_warp_max(float_key(low.lower));

    const int wz =
        screen_warp_min(first_zero);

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

    const bool ambiguous =
        high.second >= bh ||
        low.second >= bl;

    if (ambiguous) {
        record = make_int2(-2, -1);
        count = SPARSE_CAP + 1;
    } else {
        if (high.id >= 0 && high.first >= bh) {
            record.x = high.id;
            count = 1;
        }

        if (low.id >= 0 &&
            low.first >= bl &&
            low.id != record.x) {

            if (count == 0)
                record.x = low.id;
            else
                record.y = low.id;

            ++count;
        }
    }

    if (count) {
        const int base =
            atomicAdd(&shared_count, count);

        if (!ambiguous &&
            base + count <= SPARSE_CAP) {

            shared_ids[base] = record.x;

            if (count == 2)
                shared_ids[base + 1] = record.y;
        }
    }

    __syncthreads();

    const int total = shared_count;

    if (total > SPARSE_CAP) {
        dense[(size_t)p * T + t] = record;
    } else if (t < total) {
        lists[p].id[t] = shared_ids[t];
    }

    if (t == 0) {
        lists[p].count = total;

        lists[p].zero =
            shared_zero == INT_MAX
            ? -1
            : shared_zero;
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

// ------------------------------------------------------------
// Runtime configuration.
//
// KR_SCREEN_TILE:
//     0 / unset : original screening kernel
//     4,8,16    : period-tiled bounds generation
//
// KR_SCREEN_CHUNK:
//     128,256,512,1024
//
// The existing U/TABLE/POLICY knobs continue to apply to the
// original screen and any original-screen fallback.
// ------------------------------------------------------------

constexpr size_t TILE_WORK_BYTES =
    (size_t)128 * 1024 * 1024;

constexpr size_t TILE_WORK_ITEMS =
    TILE_WORK_BYTES / sizeof(Bounds);

static_assert(sizeof(Bounds) == 8,
              "unexpected Bounds representation");

struct ScreenOptions {
    int tile;
    int chunk;
    int unroll;
    int table;
    int policy;
    int small_max;
};

static int screen_env_int(
    const char *name,
    int default_value)
{
    const char *s = std::getenv(name);

    if (!s || !*s)
        return default_value;

    char *end = nullptr;
    const long v = std::strtol(s, &end, 10);

    if (end == s || *end != '\0' ||
        v < INT_MIN || v > INT_MAX) {
        return default_value;
    }

    return (int)v;
}

static ScreenOptions get_screen_options(Q step)
{
    ScreenOptions o{};

    o.tile =
        screen_env_int("KR_SCREEN_TILE", 0);

    o.chunk =
        screen_env_int("KR_SCREEN_CHUNK", 256);

    o.unroll =
        screen_env_int("KR_SCREEN_U", 0);

    o.table =
        screen_env_int("KR_SCREEN_TABLE", 0) != 0;

    o.policy =
        screen_env_int("KR_SCREEN_POLICY", 0);

    o.small_max =
        screen_env_int("KR_SCREEN_SMALL", 512);

    if (o.tile != 4 &&
        o.tile != 8 &&
        o.tile != 16) {
        o.tile = 0;
    }

    if (o.chunk != 128 &&
        o.chunk != 256 &&
        o.chunk != 512 &&
        o.chunk != 1024) {
        o.chunk = 256;
    }

    if (o.unroll != 4 && o.unroll != 8)
        o.unroll = 0;

    if (o.policy != LOAD_CG)
        o.policy = LOAD_DEFAULT;

    // The tiled offset identity requires an integer sample
    // phase step. Fractional steps retain the old implementation.
    if (step != KF_ONE)
        o.tile = 0;

    return o;
}

// Return the bounded workspace size actually needed.
//
// An oversized plan is conservatively left to the baseline.
// The limit also keeps grid.y comfortably within CUDA's limit.
static size_t screen_tile_workspace_items(
    const std::vector<Plan> &hp,
    int batch_capacity,
    const ScreenOptions &o)
{
    if (o.tile == 0 || batch_capacity <= 0)
        return 0;

    int peak = 0;

    for (const Plan &p : hp) {
        if (p.end > peak)
            peak = p.end;
    }

    if (peak <= 0)
        return 0;

    const size_t rows = (size_t)batch_capacity;

    if ((size_t)peak > TILE_WORK_ITEMS / rows)
        return TILE_WORK_ITEMS;

    return (size_t)peak * rows;
}


// ------------------------------------------------------------
// Tiled bounds launchers.
// ------------------------------------------------------------

template<int G, int C>
static int launch_tile_shape(
    const __half2 *packed,
    const Plan *plans,
    int np,
    Q last,
    int min_ses,
    Bounds *rows,
    int pitch)
{
    constexpr int R = TileShape<G, C>::R;
    constexpr int NT = TileShape<G, C>::NT;

    if (np <= 0 || pitch <= 0)
        return 0;

    const unsigned gx =
        (unsigned)((np + G - 1) / G);

    const unsigned gy =
        (unsigned)(((size_t)pitch + C - 1) / C);

    if (gy > 65535u)
        return -1;

    const dim3 grid(gx, gy, 1);

    screen_tile_bounds_kernel<G, C, R>
        <<<grid, NT>>>(
            packed,
            plans,
            np,
            last,
            min_ses,
            rows,
            pitch);

    CF_CUDA(cudaGetLastError());

    return 0;
}

template<int G>
static int launch_tile_chunk(
    int chunk,
    const __half2 *packed,
    const Plan *plans,
    int np,
    Q last,
    int min_ses,
    Bounds *rows,
    int pitch)
{
    switch (chunk) {
    case 128:
        return launch_tile_shape<G, 128>(
            packed, plans, np, last,
            min_ses, rows, pitch);

    case 256:
        return launch_tile_shape<G, 256>(
            packed, plans, np, last,
            min_ses, rows, pitch);

    case 512:
        return launch_tile_shape<G, 512>(
            packed, plans, np, last,
            min_ses, rows, pitch);

    case 1024:
        return launch_tile_shape<G, 1024>(
            packed, plans, np, last,
            min_ses, rows, pitch);

    default:
        return -1;
    }
}

static int launch_tile_bounds(
    const ScreenOptions &o,
    const __half2 *packed,
    const Plan *plans,
    int np,
    Q last,
    int min_ses,
    Bounds *rows,
    int pitch)
{
    switch (o.tile) {
    case 4:
        return launch_tile_chunk<4>(
            o.chunk, packed, plans, np,
            last, min_ses, rows, pitch);

    case 8:
        return launch_tile_chunk<8>(
            o.chunk, packed, plans, np,
            last, min_ses, rows, pitch);

    case 16:
        return launch_tile_chunk<16>(
            o.chunk, packed, plans, np,
            last, min_ses, rows, pitch);

    default:
        return -1;
    }
}

template<int T>
static int launch_original_screen(
    const ScreenOptions &o,
    const __half2 *packed,
    const Plan *plans,
    int np,
    Q last,
    Q step,
    int min_ses,
    Candidates *lists,
    int2 *dense)
{
    if (step == KF_ONE) {
        const size_t sh =
            (size_t)MAX_EVENTS * sizeof(int);

        // 4096 offsets use 16 KiB, below the ordinary
        // dynamic shared-memory allocation limit on SM75+.
        // No opt-in shared-memory attribute is necessary.
#define KR_SV(U_, TB_, PO_)                                      \
        do {                                                     \
            screen_kernel<T, true, U_, TB_, PO_, false>          \
                <<<np, T, (TB_) ? sh : 0>>>(                     \
                    packed, plans, last, step, min_ses,           \
                    lists, dense, nullptr, 0);                   \
        } while (0)

        if (o.unroll == 0) {
            KR_SV(0, false, 0);
        } else if (o.unroll == 4 &&
                   !o.table && !o.policy) {
            KR_SV(4, false, 0);
        } else if (o.unroll == 4 &&
                   !o.table && o.policy) {
            KR_SV(4, false, 2);
        } else if (o.unroll == 4 &&
                   o.table && !o.policy) {
            KR_SV(4, true, 0);
        } else if (o.unroll == 4 &&
                   o.table && o.policy) {
            KR_SV(4, true, 2);
        } else if (o.unroll == 8 &&
                   !o.table && !o.policy) {
            KR_SV(8, false, 0);
        } else if (o.unroll == 8 &&
                   !o.table && o.policy) {
            KR_SV(8, false, 2);
        } else if (o.unroll == 8 &&
                   o.table && !o.policy) {
            KR_SV(8, true, 0);
        } else {
            KR_SV(8, true, 2);
        }

#undef KR_SV

    } else {
        screen_kernel<T, false>
            <<<np, T>>>(
                packed,
                plans,
                last,
                step,
                min_ses,
                lists,
                dense,
                nullptr,
                0);
    }

    CF_CUDA(cudaGetLastError());

    return 0;
}

template<int T>
static int launch_screen_slice(
    const ScreenOptions &o,
    const __half2 *packed,
    const float2 *original,
    const Plan *plans,
    int np,
    Q last,
    Q step,
    int min_ses,
    Candidates *lists,
    int2 *dense,
    Output *out,
    Bounds *rows,
    int pitch)
{
    if (np <= 0)
        return 0;

    if (o.tile != 0 &&
        step == KF_ONE &&
        rows != nullptr &&
        pitch > 0) {

        if (launch_tile_bounds(
                o,
                packed,
                plans,
                np,
                last,
                min_ses,
                rows,
                pitch) != 0) {
            return -1;
        }

        // The preceding kernel and this kernel execute in the
        // same stream. Its completed global writes are visible
        // here without a host synchronization.
        screen_kernel<
            T, true, 0, false, LOAD_DEFAULT, true>
            <<<np, T>>>(
                packed,
                plans,
                last,
                step,
                min_ses,
                lists,
                dense,
                rows,
                pitch);

        CF_CUDA(cudaGetLastError());
    } else {
        if (launch_original_screen<T>(
                o,
                packed,
                plans,
                np,
                last,
                step,
                min_ses,
                lists,
                dense) != 0) {
            return -1;
        }
    }

    // FP64 refinement is unchanged.
    refine_sparse_kernel
        <<<(np + 127) / 128, 128>>>(
            original,
            plans,
            lists,
            np,
            last,
            step,
            min_ses,
            out);

    CF_CUDA(cudaGetLastError());

    refine_dense_kernel<T>
        <<<np, T>>>(
            original,
            plans,
            lists,
            dense,
            last,
            step,
            min_ses,
            out);

    CF_CUDA(cudaGetLastError());

    return 0;
}

struct ScreenSlice {
    int count;
    int pitch;
    bool tiled;
};

// Determine the longest prefix of complete G-period groups
// whose rectangular bounds workspace fits.
//
// The final group of a batch is allowed to be partial.
//
// Oversized individual groups retain the original screen. Using
// actual host plans here also prevents a single outlying phase
// count from forcing every later group to use its large pitch.
static ScreenSlice make_screen_slice(
    const Plan *host_plans,
    int remaining,
    const ScreenOptions &o,
    size_t workspace_items)
{
    if (remaining <= 0)
        return ScreenSlice{0, 0, false};

    if (o.tile == 0 || workspace_items == 0)
        return ScreenSlice{remaining, 0, false};

    const int G = o.tile;

    int count = 0;
    int pitch = 0;

    while (count < remaining) {
        const int ng =
            std::min(G, remaining - count);

        int next_pitch = pitch;

        for (int g = 0; g < ng; ++g) {
            next_pitch = std::max(
                next_pitch,
                host_plans[count + g].end);
        }

        const int next_count = count + ng;

        // grid.y must not exceed 65535.
        const bool grid_ok =
            next_pitch <= 0 ||
            ((size_t)next_pitch +
             (size_t)o.chunk - 1) /
                (size_t)o.chunk <= 65535u;

        // Avoid a potentially overflowing product.
        const bool workspace_ok =
            next_pitch <= 0 ||
            (size_t)next_pitch <=
                workspace_items / (size_t)next_count;

        if (!grid_ok || !workspace_ok) {
            if (count == 0) {
                // Even this group alone cannot fit.
                return ScreenSlice{ng, 0, false};
            }

            break;
        }

        pitch = next_pitch;
        count = next_count;

        // Optional rectangular-work limiter:
        //
        // Split at a substantial pitch discontinuity on later
        // iterations via the workspace check above. Empty
        // (period,chunk) blocks also return immediately on GPU.
    }

    // An all-skipped / all-known-zero slice needs no bounds.
    if (pitch <= 0)
        return ScreenSlice{count, 0, false};

    return ScreenSlice{count, pitch, true};
}

template<int T>
static int launch_batch(
    const ScreenOptions &o,
    const __half2 *packed,
    const float2 *original,
    const Plan *plans,
    const Plan *host_plans,
    int np,
    Q last,
    Q step,
    int min_ses,
    Candidates *lists,
    int2 *dense,
    Output *out,
    Bounds *workspace,
    size_t workspace_items)
{
    if (np <= 0)
        return 0;

    // Preserve the original single-launch behavior by default.
    if (o.tile == 0 ||
        step != KF_ONE ||
        workspace == nullptr ||
        workspace_items == 0) {

        return launch_screen_slice<T>(
            o,
            packed,
            original,
            plans,
            np,
            last,
            step,
            min_ses,
            lists,
            dense,
            out,
            nullptr,
            0);
    }

    int base = 0;

    while (base < np) {
        const ScreenSlice s =
            make_screen_slice(
                host_plans + base,
                np - base,
                o,
                workspace_items);

        if (s.count <= 0 || s.count > np - base)
            return -1;

        Bounds *rows = s.tiled ? workspace : nullptr;

        const int status =
            launch_screen_slice<T>(
                o,
                packed,
                original,
                plans + base,
                s.count,
                last,
                step,
                min_ses,
                lists,
                dense,
                out + base,
                rows,
                s.pitch);

        if (status != 0)
            return -1;

        // All launches use the same stream. The preceding
        // slice's refinement finishes before lists, dense or
        // workspace can be overwritten by the next slice.
        base += s.count;
    }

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

    const ScreenOptions options =
        get_screen_options(step);

    std::vector<Plan> hp((size_t)n_periods);

    // The GPU phase index is int32, with room for the loop's
    // final +=T update. Unsupported cases use the CPU reference.
    for (int p = 0; p < n_periods; ++p) {
        const Q P = periods[p];

        if (P <= 0 || P > KF_MAX_PERIOD) {
            hp[p] = Plan{0, -1, 0};
            continue;
        }

        const Q nph = (P + step - 1) / step;
        const Q m = last / P + 1;

        if (m > MAX_EVENTS ||
            nph > (Q)INT_MAX - 256) {
            return 1;
        }

        if (m < min_ses) {
            hp[p] = Plan{P, 0, (int)m};
            continue;
        }

        Q active = nph;

        if (m == min_ses) {
            active = (last % P) / step + 1;

            if (active > nph)
                active = nph;
        }

        const int sm =
            active < nph ? -(int)m : (int)m;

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

        largest_x =
            std::max(largest_x, std::fabs(corr[i]));

        largest_y =
            std::max(largest_y, norm2[i]);
    }

    // Exact shortcut, including smallest-lag ties.
    if (largest_x == 0.0f) {
        for (int p = 0; p < n_periods; ++p) {
            const Q lag = hp[p].end < 0 ? -1 : 0;

            if (max_mes) max_mes[p] = 0.0f;
            if (min_mes) min_mes[p] = 0.0f;
            if (max_lag) max_lag[p] = lag;
            if (min_lag) min_lag[p] = lag;
        }

        return 0;
    }

    const int sx = scale_exponent(largest_x);
    const int sy = scale_exponent(largest_y);

    std::vector<float2> hf((size_t)n);
    std::vector<__half2> hh((size_t)n);

    for (int i = 0; i < n; ++i) {
        hf[i] = make_float2(corr[i], norm2[i]);

        const double xd =
            std::scalbn((double)corr[i], sx);

        const double yd =
            std::scalbn((double)norm2[i], sy);

        const float x = (float)xd;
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

    // Allocated only when period tiling is enabled.
    DeviceBuffer<Bounds> tile_workspace;

    const int capacity =
        std::min((int)n_periods, BATCH);

    const size_t workspace_items =
        screen_tile_workspace_items(
            hp, capacity, options);

    CF_CUDA(df.allocate((size_t)n));
    CF_CUDA(dh.allocate((size_t)n));
    CF_CUDA(dp.allocate((size_t)n_periods));
    CF_CUDA(dout.allocate((size_t)n_periods));
    CF_CUDA(dc.allocate((size_t)capacity));
    CF_CUDA(dense.allocate((size_t)capacity * 256));

    if (workspace_items != 0) {
        CF_CUDA(tile_workspace.allocate(workspace_items));
    }

    CF_CUDA(cudaMemcpy(
        df.p,
        hf.data(),
        (size_t)n * sizeof(float2),
        cudaMemcpyHostToDevice));

    CF_CUDA(cudaMemcpy(
        dh.p,
        hh.data(),
        (size_t)n * sizeof(__half2),
        cudaMemcpyHostToDevice));

    CF_CUDA(cudaMemcpy(
        dp.p,
        hp.data(),
        (size_t)n_periods * sizeof(Plan),
        cudaMemcpyHostToDevice));

    EventPair events;

    CF_CUDA(cudaEventCreate(&events.a));
    CF_CUDA(cudaEventCreate(&events.b));

    CF_CUDA(cudaEventRecord(events.a));

    for (int base = 0; base < n_periods;) {
        const int nb =
            std::min(BATCH, (int)n_periods - base);

        const int representative =
            hp[base + nb / 2].end;

        int status;

        // Keep exactly the same T decision for each original
        // batch, even if the tiled workspace requires slices.
        if (representative > 0 &&
            representative <= options.small_max) {

            status = launch_batch<128>(
                options,
                dh.p,
                df.p,
                dp.p + base,
                hp.data() + base,
                nb,
                last,
                step,
                min_ses,
                dc.p,
                dense.p,
                dout.p + base,
                tile_workspace.p,
                workspace_items);
        } else {
            status = launch_batch<256>(
                options,
                dh.p,
                df.p,
                dp.p + base,
                hp.data() + base,
                nb,
                last,
                step,
                min_ses,
                dc.p,
                dense.p,
                dout.p + base,
                tile_workspace.p,
                workspace_items);
        }

        if (status != 0)
            return -1;

        base += nb;
    }

    CF_CUDA(cudaEventRecord(events.b));
    CF_CUDA(cudaEventSynchronize(events.b));

    float ms = 0.0f;

    CF_CUDA(cudaEventElapsedTime(
        &ms, events.a, events.b));

    CF_CUDA(cudaMemcpy(
        results.data(),
        dout.p,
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

        if (rc == 1)
            return reference();

        return rc;
    }
    catch (const std::bad_alloc &) {
        return -1;
    }
    catch (...) {
        return -1;
    }
}
