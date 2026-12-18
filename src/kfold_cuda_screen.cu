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

#include <cuda_runtime.h>
#include <cuda_fp16.h>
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

#define KGS_FN __device__ __host__ __forceinline__
#define KGS_SHIFT KF_SHIFT
#include "kfold_gapskip.h"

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
    int2 *__restrict__ dense,
    kgs_runs runs)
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

    // Gap skipping (src/kfold_gapskip.h): event ranges that are zero-weight samples for every phase of
    // this period are not read. Same sums bit for bit. Thread r works out the skip range of run r (two
    // 64-bit divisions, so they are spread over threads); every thread then builds the segment list.
    __shared__ int skip_first[KGS_MAX_RUNS];
    __shared__ int skip_last[KGS_MAX_RUNS];

    if (t < runs.count) {
        int ja = 0, jb = -1;
        if (!kgs_skip_range(P, phase_position<UNIT>(plan.end - 1, step) + KF_HALF,
                            runs.start[t], runs.end[t], &ja, &jb)) { ja = 0; jb = -1; }
        skip_first[t] = ja;
        skip_last[t] = jb;
    }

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

    // Keep-segments of the event index (as kgs_segments): closed [seg_begin, seg_end), then an open one.
    int seg_begin[KGS_MAX_RUNS], seg_end[KGS_MAX_RUNS];
    int nclosed = 0, open_from = 0;
    if (runs.count > 0) {
        int sf[KGS_MAX_RUNS], sl[KGS_MAX_RUNS];
        for (int r = 0; r < runs.count; ++r) { sf[r] = skip_first[r]; sl[r] = skip_last[r]; }
        nclosed = kgs_segments_from_ranges(sf, sl, runs.count, seg_begin, seg_end, &open_from);
    }

    for (int i = t; i < plan.end; i += T) {
        Acc a0, a1;
        a0.init();
        a1.init();
        if constexpr (UNIT && U != 0) {
            accumulate_unit<U, TABLE, POLICY>(packed, offsets, i, m - 1 + (int)(i <= last_full_phase), P, a0, a1);
        } else {
        const Q q0 = phase_position<UNIT>(i, step) + KF_HALF;

        // Closed segments: every event exists for every phase (no end-of-data test). Event j goes to
        // a0 when j is even and to a1 when j is odd, as in the plain loop below.
        for (int r = 0; r < nclosed; ++r) {
            int j = seg_begin[r];
            const int je = seg_end[r];
            Q qs = q0 + (Q)j * P;

            if ((j & 1) && j < je) {
                a1.add(read_packed(packed, qs));
                qs += P;
                ++j;
            }

            for (; j + 2 <= je; j += 2) {
                float2 x0 = read_packed(packed, qs);
                qs += P;
                float2 x1 = read_packed(packed, qs);
                qs += P;
                a0.add(x0);
                a1.add(x1);
            }

            if (j < je) {
                a0.add(read_packed(packed, qs));
            }
        }

        // Open last segment, from event open_from to the end of the data (INT32_MAX: nothing left).
        Q q = limit + 1;

        if (open_from != INT_MAX) {
            q = q0 + (Q)open_from * P;

            if ((open_from & 1) && q <= limit) {
                a1.add(read_packed(packed, q));
                q += P;
            }
        }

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

// Grow-only device buffer kept for the life of the process: kr_search calls the fold once per trial duration
// and pass (84+ calls per star), and each call used to cudaMalloc and cudaFree six buffers (~0.2 s per star in
// nsys, kbprof 2026-12-16). Contents are never assumed zero (cudaMalloc does not zero either), so reuse
// cannot change a result. Freed by the driver at process exit.
template<typename T>
struct CachedBuffer {
    T *p = nullptr;
    size_t cap = 0;

    cudaError_t allocate(size_t n)
    {
        if (n <= cap && p)
            return cudaSuccess;
        if (p) {
            cudaFree(p);
            p = nullptr;
            cap = 0;
        }
        size_t want = std::max(n, cap + cap / 4);     // grow by >= 25 % to avoid reallocating every star
        cudaError_t e = cudaMalloc(reinterpret_cast<void **>(&p), (want ? want : 1) * sizeof(T));
        if (e == cudaSuccess)
            cap = want ? want : 1;
        else
            p = nullptr;
        return e;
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

template<int T>
static int launch_batch(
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
    const kgs_runs &runs)
{
    if (step == KF_ONE) {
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
            kf<<<np, T, TB_ ? sh : 0>>>(packed, plans, last, step, min_ses, lists, dense, runs); } while (0)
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
            min_ses, lists, dense, runs);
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

    // Zero-weight runs of the packed data (both halves +-0): what the screen may skip (kfold_gapskip.h).
    // KR_SCREEN_GAPSKIP=0 turns it off (timing comparisons; results are the same either way).
    kgs_runs runs;
    runs.count = 0;
    for (int k = 0; k < KGS_MAX_RUNS; ++k) runs.start[k] = runs.end[k] = 0;
    {
        static int gapskip = getenv("KR_SCREEN_GAPSKIP") ? atoi(getenv("KR_SCREEN_GAPSKIP")) : 1;
        if (gapskip) {
            std::vector<unsigned char> zero((size_t)n);
            for (int i = 0; i < n; ++i) {
                float2 v = __half22float2(hh[i]);
                zero[i] = (v.x == 0.0f && v.y == 0.0f);
            }
            kgs_find_runs(zero.data(), n, &runs);
        }
    }

    std::vector<Output> results((size_t)n_periods);

    static thread_local CachedBuffer<float2> df;
    static thread_local CachedBuffer<__half2> dh;
    static thread_local CachedBuffer<Plan> dp;
    static thread_local CachedBuffer<Output> dout;
    static thread_local CachedBuffer<Candidates> dc;
    static thread_local CachedBuffer<int2> dense;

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
                dh.p, df.p, dp.p + base, nb,
                last, step, min_ses,
                dc.p, dense.p, dout.p + base, runs);
        } else {
            status = launch_batch<256>(
                dh.p, df.p, dp.p + base, nb,
                last, step, min_ses,
                dc.p, dense.p, dout.p + base, runs);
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
