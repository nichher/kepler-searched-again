## Executive recommendation

I would pursue two optimizations, in this order:

1. **A packed FP16 screening fold, with FP32 accumulation, certified error intervals, and sparse FP64 re-evaluation of the possible winners.** This attacks the dominant traffic, removes the Kahan dependency chains, and can actually improve numerical agreement with the CPU reference.
2. **A separate incremental algorithm for subsequent search passes.** This is particularly attractive for long-period detections, but its overall benefit is limited by the fact that every star needs the first pass.

I would also specialize the screening kernel for short versus long periods, and eliminate phases that cannot possibly meet `min_ses` before entering the folding loop.

I would **not** start with shared-memory tiling across periods, tensor cores, FFTs, or a general-purpose fast folding algorithm. The exact rounding convention makes those considerably less attractive than they initially appear.

My planning estimate, before benchmarking, is:

| Configuration | Effective speedup over today's search | GPU seconds/star, including repeat passes |
|---|---:|---:|
| Current | 1.00× | 9.57 |
| Optimized existing layout, still Kahan | 1.05–1.20× | 7.98–9.11 |
| Certified packed screening | 1.20–1.60× | 5.98–7.98 |
| Screening plus useful incremental passes | 1.35–1.85× | 5.17–7.09 |
| Optimistic engineering target | 2.00× | 4.79 |

These are **engineering estimates, not measured results**. In particular, whether the packed screening kernel wins depends on the actual L2 throughput, the cost of interval construction, and the candidate multiplicity on real Kepler data.

Below I give a complete replacement CUDA implementation for the first approach, including the sparse exact refinement and a fallback for ambiguous cases. I have not compiled or benchmarked it here; I would use the validation gates described below before deploying it.

---

# 1. Where the time is going

## 1.1 The actual amount of work

Your approximate traffic calculation is right:

\[
3.84\times10^6 \times 214000
=8.218\times10^{11}
\]

sample visits, or

\[
8.218\times10^{11}\times 8
=6.574\ {\rm TB}
\]

of logical input traffic.

At 6.6 seconds that is approximately **996 GB/s of logical useful bandwidth**.

There is one important correction: periods with `step < KF_ONE` require more visits than this estimate.

You can count the exact number of visits without performing a fold. Define all positions in your existing Q40 representation:

\[
L=(n-1)2^{40},\quad
J=\lfloor L/P\rfloor,\quad
R=L\bmod P,\quad
H=\lceil P/s\rceil.
\]

Then the exact number of visits for this period is

\[
\boxed{V(P)=JH+\lfloor R/s\rfloor+1.}
\]

Every phase gets \(J\) events, and the phases with lag at most \(R\) get one additional event.

For periods well below the data span, this is approximately \(n/s\), with \(s\) expressed in samples.

For example, if 30% of the periods have `step = 0.5` and the remainder have `step = 1`, your actual logical traffic is closer to 8.55 TB than 6.57 TB.

I would add the following to the benchmark immediately:

```cpp
static uint64_t fold_visits(int32_t n, kf_q P, kf_q step)
{
    kf_q L = (kf_q)(n - 1) << KF_SHIFT;
    if (P <= 0 || P > KF_MAX_PERIOD) return 0;

    uint64_t h = (uint64_t)((P + step - 1) / step);

    return (uint64_t)(L / P) * h
         + (uint64_t)((L % P) / step) + 1;
}
```

Report both logical sample visits/s and physical memory traffic from Nsight Compute.

**Logical bandwidth is not necessarily L2 bandwidth.** In particular, fractional-step periods can have duplicate loads within a warp, which the GPU can service with fewer physical cache sectors.

## 1.2 Hardware considerations

Approximate relevant hardware characteristics:

| GPU | SMs | L2 capacity | DRAM bandwidth | FP32 peak | FP64 peak |
|---|---:|---:|---:|---:|---:|
| RTX A4000 | 48 | 4 MB | 448 GB/s | 19.2 TF/s | 0.30 TF/s |
| RTX 3090 | 82 | 6 MB | 936 GB/s | 35.6 TF/s | 0.56 TF/s |
| RTX 4090 | 128 | 72 MB | 1008 GB/s | 82.6 TF/s | 1.29 TF/s |

The A4000 is particularly interesting: a 1.71 MB duration array fits in L2, but two independent CUDA processes working on different duration arrays simultaneously will put significant pressure on that cache.

Your `KR_GPU_SLOTS=2` setting is worth benchmarking against `KR_GPU_SLOTS=1`.

Two independent GPU processes are not necessarily beneficial when one process already saturates the folding kernel. Depending on scheduling, they may increase cache eviction and context-switch overhead.

### The current inner loop

Ignoring address arithmetic, each sample performs:

- One 64-bit input load.
- Eight dependent FP32 arithmetic operations for the two Kahan accumulators.
- A comparison and count update.
- Fixed-point addition, comparison, and index extraction.
- Loop control.

At \(8.22\times10^{11}\) visits in 6.6 seconds, the eight Kahan operations account for only about 1 TFLOP/s.

That is far below peak FP32 throughput. The issue is not primarily the number of floating-point operations; it is the combination of:

- Memory bandwidth.
- Instruction issue rate.
- Address-generation overhead.
- Load-to-use latency.
- Sequential dependency chains.

For each Kahan accumulator:

```cpp
y = x - c;
t = s + y;
c = (t - s) - y;
s = t;
```

the next iteration depends on the completed compensation update. A four-instruction dependency chain at roughly four cycles per dependent FP32 instruction can cost around 16 cycles of dependent latency per iteration, before considering memory.

The numerator and denominator chains are independent of one another, but neither is independent across events.

That makes packed screening with ordinary, independently unrolled FP32 accumulators attractive even if memory bandwidth alone does not explain the full execution time.

---

# 2. Ranking the optimizations

The following are estimated speedups **in isolation**, relative to the supplied implementation. They are not multiplicative.

| Rank | Optimization | Expected speedup | Implementation risk | Numerical risk |
|---|---|---:|---|---|
| 1 | Certified FP16-pair screening plus exact refinement | 1.20–1.60× | Medium-high | Low with the proof below |
| 2 | Incremental subsequent passes | 1.05–1.25× overall; potentially much more on individual repeat passes | Medium-high | Low with exact touched-phase enumeration |
| 3 | Specialize short/long periods, eliminate impossible phases, expose load ILP | 1.05–1.20× | Low | Very low |
| 4 | Packed 16-bit fixed-point screening | 1.10–1.50× on favorable data | Medium-high | Low with proper bounds |
| 5 | Reduce Kahan cost without input compression | 1.00–1.20× | Low-medium | Medium unless certified |
| 6 | Better batching, allocation reuse, GPU process scheduling | 1.00–1.10× | Low | None |
| 7 | Multi-period shared-memory tiling | 0.75–1.25× generally; potentially better in selected short-period ranges | High | Low if implemented exactly |
| 8 | Exact partial-sum reuse across nearby periods | Highly workload-dependent | Very high | Medium-high |
| 9 | FFT/Fast Folding Algorithm replacement | Unlikely to win under this contract without substantial research | Very high | High |

There are three especially important details in this ranking.

## 2.1 Short and long periods are fundamentally different kernels

Assuming `step = 1` for illustration:

| Period in samples | Number of phases | Events/phase | Current 256-thread layout |
|---:|---:|---:|---|
| 75 | 75 | ~2853 | Only 29% of lanes useful |
| 125 | 125 | ~1712 | Only 49% useful |
| 256 | 256 | ~836 | Good |
| 1000 | 1000 | ~214 | Good |
| 10000 | 10000 | ~21 | Good, more phase overhead |
| 70000 | 70000 | ~3 | Phase overhead important |
| 100000 | 100000 | 2–3 | Many impossible phases |

For your actual period grid, the shortest periods often have fractional steps, so the phase count is larger than this table suggests. For example, a 1.5-hour duration gives approximately 160 phases at its minimum period under the supplied grid parameters.

I would use:

- **128 threads per CTA** for small phase counts.
- **256 threads per CTA** for large phase counts.
- Two-way or four-way independent accumulation in the screening loop.
- One thread per phase, not one warp per phase, as the default mapping.

A warp per phase makes the events of that phase approximately \(P\) samples apart in memory. That destroys the coalescing that your current layout gets right.

For a step-one warp:

- Current layout: 32 adjacent `float2` records, typically eight or nine 32-byte sectors.
- Packed layout: 32 adjacent `half2` records, typically four or five sectors.
- Warp-per-phase layout for a large period: potentially 32 sectors.

A warp per phase is useful for sparse exact rechecks or very unusual tiny phase counts, but it is not the main folding layout I would choose.

### Occupancy

Ampere GA10x and Ada AD10x have a maximum of 48 resident warps per SM and approximately 65,536 32-bit registers per SM.

Ignoring allocation granularity and other limits:

| Registers/thread | 128-thread CTAs resident | Resident warps | Occupancy |
|---:|---:|---:|---:|
| 32 | 12 | 48 | 100% |
| 48 | 10 | 40 | 83% |
| 64 | 8 | 32 | 67% |
| 80 | 6 | 24 | 50% |
| 96 | 5 | 20 | 42% |

The screening kernel should be kept around **48–64 registers/thread if possible**.

I would not blindly impose `--maxrregcount=48`. Register spilling into local memory can be much worse than accepting 50–67% occupancy.

## 2.2 Skip phases that cannot possibly count

This is an exact improvement that is missing from the present implementation.

A phase can only have at least \(m=\texttt{min_ses}\) events if

\[
\text{lag}+(m-1)P\le L.
\]

Therefore:

\[
H_{\rm active}=
\begin{cases}
0,&(m-1)P>L,\\
\min(H,\lfloor(L-(m-1)P)/s\rfloor+1),&\text{otherwise}.
\end{cases}
\]

All remaining phases have MES **exactly zero**.

They cannot simply be discarded, because zero may win the maximum or minimum. Instead insert one zero-valued candidate at the smallest omitted lag.

For `min_ses=3`, `n=214000`, `step=1`:

| P | Original phase count | Potentially valid phase count | Original sample visits avoided, approximately |
|---:|---:|---:|---:|
| 70000 | 70000 | 70000 | 0% |
| 80000 | 80000 | 54000 | 24% |
| 90000 | 90000 | 34000 | 52% |
| 100000 | 100000 | 14000 | 80% |
| 106000 | 106000 | 2000 | 97% |

This is especially valuable because those phases also incur relatively expensive per-phase square root, division, and extrema bookkeeping in the existing kernel.

The implementation below includes it.

## 2.3 Why not just use double sums?

An important roofline check: the A4000's peak FP64 throughput is about 300 GFLOP/s. Two FP64 additions per visit would require

\[
\frac{2(8.22\times10^{11})}{300\times10^9}
\approx5.48\ \text{s}
\]

even under ideal FP64 utilization.

That excludes conversions, indexing, square roots, divisions, extrema reductions, and memory stalls.

Consequently, a full FP64 folding kernel is unlikely to be an optimization on the A4000. It is still worth implementing as a correctness oracle, and possibly benchmarking on the 4090.

Sparse FP64 refinement is an entirely different proposition.

---

# 3. Recommended algorithm: certified packed screening

## 3.1 Data layout

For each duration, create two device arrays:

```cpp
float2 *original;   // unchanged binary32 inputs, 8 bytes/sample
__half2 *packed;    // independently scaled corr and norm2, 4 bytes/sample
```

Multiply the two input channels by different powers of two before conversion to FP16.

This is critical: there is no reason for `corr` and `norm2` to use the same scale.

Choose the scales so that the largest magnitude in each channel lies in

\[
[2^{14},2^{15}).
\]

This avoids overflow in FP16, while making good use of its exponent range.

For `norm2 > 0`, force the stored FP16 value to be at least the smallest positive FP16 subnormal, \(2^{-24}\).

Thus:

```text
packed_norm2 > 0  if and only if  original_norm2 > 0
```

The number of valid samples is exact.

For the screening fold, convert each loaded `half2` to two floats and accumulate:

\[
N=\operatorname{fl}_{32}\left(\sum q_x\right),
\]

\[
D=\operatorname{fl}_{32}\left(\sum q_y\right),
\]

\[
A=\operatorname{fl}_{32}\left(\sum |q_x|\right).
\]

The additional absolute-value accumulator is what lets us rigorously handle cancellation in the numerator.

Ordinary relative error bounds directly on MES are **not sufficient**. The numerator may be arbitrarily close to zero after cancellation.

## 3.2 The numerical guarantee

The guarantee below is against `kf_fold_periods` operating on the supplied float32 arrays and Q40 positions.

It is not a claim that the separately rounded Q40 positions always equal NASA's original running-double position sequence. Your `kfold.h` already identifies that intentional difference.

### Quantization error

Let \(x,y\) be the exactly power-of-two-scaled original floating-point inputs, and \(q_x,q_y\) their stored half values, interpreted as real numbers.

With round-to-nearest FP16 conversion, including the positive-norm clamp, conservative bounds are:

\[
|x-q_x|\le 2^{-11}|q_x|+2^{-25},
\]

\[
|y-q_y|\le 2^{-11}q_y+2^{-24}.
\]

The additive terms handle FP16 subnormals and underflow. They are essential for the guarantee.

### FP32 summation error

Let \(M\) be an upper bound on the number of events in a phase.

The implementation below uses the certified screen when

\[
M\le4096.
\]

This covers the supplied Kepler grid. Outside that range it falls back to the CPU reference.

With binary32 unit roundoff \(u=2^{-24}\):

\[
\gamma_M=\frac{Mu}{1-Mu}
\le 0.000244201.
\]

The standard summation bound gives

\[
\left|N-\sum q_x\right|
\le\gamma_M\sum |q_x|,
\]

and likewise for \(D\) and \(A\).

Combining quantization, FP32 summation, and the much smaller FP64 summation error of the CPU reference, the following conservative bounds suffice:

\[
\boxed{
|N_{\rm ref}-N|
\le 0.00074 A+0.51M2^{-24}
}
\]

\[
\boxed{
|D_{\rm ref}-D|
\le 0.00074 D+1.01M2^{-24}
}
\]

Here \(N_{\rm ref},D_{\rm ref}\) are the scaled CPU-reference sums.

The FP64 contribution is included in the slack of the constants. Its corresponding \(\gamma_{4096}\) is below \(4.6\times10^{-13}\).

The power-of-two scaling does not change the ordering of MES values. Every phase of a period is multiplied by the same positive factor.

### MES interval

For a valid phase, calculate

\[
r=\operatorname{fl}_{32}(1/\sqrt D),
\qquad
w=\operatorname{fl}_{32}(Nr),
\]

and

\[
b=M2^{-24},\qquad t=br^2.
\]

When \(t\ge0.125\), do not try to certify this phase. Give it an unbounded interval, forcing exact refinement if necessary.

Otherwise use the following radius:

\[
\boxed{
E=(0.00085A+b)r
 +(0.00048+0.625t)|w|.
}
\]

Then use outward-rounded endpoints:

\[
\ell=\operatorname{roundDown}_{32}(w-E),\qquad
h=\operatorname{roundUp}_{32}(w+E).
\]

The scaled CPU-reference MES lies inside \([\ell,h]\).

To see why, write

\[
D_{\rm ref}=D(1+\delta).
\]

From the preceding bound, accounting for computation of \(r\) and \(t\),

\[
|\delta|\le0.00074+1.01001t<0.127.
\]

Throughout that range,

\[
(1+\delta)^{-1/2}\le1.071,
\]

and

\[
|(1+\delta)^{-1/2}-1|
\le0.56|\delta|.
\]

Consequently, before the deliberately conservative rounding slack, the coefficients required for the two components are at most approximately

\[
1.071(0.00074)=0.000793,
\]

\[
1.071(0.51)=0.547,
\]

\[
0.56(0.00074)=0.000415,
\]

\[
0.56(1.01001)=0.566.
\]

The implementation uses \(0.00085,1,0.00048,0.625\), respectively. These leave substantially more than the required FP32 roundoff allowance for evaluation of the radius and the correctly rounded square root/division.

**This bound is deliberately not tight.** Its purpose is to make the common path inexpensive while ensuring that an uncertain case is never silently excluded.

Do not compile this implementation with `--use_fast_math` or `--ftz=true`.

## 3.3 The refinement rule

For every phase \(i\), construct an interval

\[
[\ell_i,h_i]
\]

containing its true reference score.

Define

\[
B_{\max}=\max_i\ell_i,
\qquad
B_{\min}=\min_i h_i.
\]

The only possible maximum winners are

\[
\boxed{\{i:h_i\ge B_{\max}\}.}
\]

The only possible minimum winners are

\[
\boxed{\{i:\ell_i\le B_{\min}\}.}
\]

Evaluate these candidates again using the **original `float2` input**, FP64 sums in the same sequential order as the CPU, and correctly rounded FP64 square root and division.

Use FP64 extrema comparisons and the original smallest-lag tie break.

This guarantees the CPU extrema, even for phases that are arbitrarily close or exactly tied.

The equality in the pruning comparisons is important.

### Avoiding a gigantic candidate buffer

We do not want to store an interval per phase.

The implementation below assigns each thread the same strided phase ownership as the original kernel.

For each thread, independently for maximum and minimum, retain:

- The best lower bound.
- The largest upper bound and its phase.
- The second-largest upper bound.

After the block reduction:

- If the second-largest upper bound is below the global threshold, at most the best candidate from this thread can qualify.
- Otherwise, mark this thread's stripe for complete exact refinement.

The minimum uses the identical algorithm on negated intervals.

This is somewhat more conservative than enumerating every qualifying phase, but it avoids an enormous intermediate array and remains exact.

There are two refinement paths:

1. **Sparse:** at most six candidate phases for the whole period. A thread in a second kernel handles that period.
2. **Dense:** a block rechecks the retained candidates and any ambiguous phase stripes.

The sparse kernel processes many different periods concurrently. That is intentional: putting one exact candidate into a 256-thread CTA would leave 255 idle threads.

---

# 4. Complete CUDA replacement

The following is a replacement for `src/kfold_cuda.cu`.

It preserves the `kfg_fold_periods` public signature. The optimized path is for the search's max/min-only calls.

For diagnostic requests, unsupported grids, or unusual parameters it delegates to `kf_fold_periods`. This provides CPU-reference diagnostic behavior rather than duplicating the existing approximate diagnostic GPU implementation.

It requires CUDA targeting SM 8.0 or newer, which includes all three GPUs in the question.

```cpp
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

#include <algorithm>
#include <cmath>
#include <cfloat>
#include <climits>
#include <cstdint>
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

template<int T, bool UNIT>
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
        Q q = phase_position<UNIT>(i, step) + KF_HALF;

        Acc a0, a1;
        a0.init();
        a1.init();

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
    Output *out)
{
    if (step == KF_ONE) {
        screen_kernel<T, true><<<np, T>>>(
            packed, plans, last, step,
            min_ses, lists, dense);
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

        if (representative > 0 && representative <= 512) {
            status = launch_batch<128>(
                dh.p, df.p, dp.p + base, nb,
                last, step, min_ses,
                dc.p, dense.p, dout.p + base);
        } else {
            status = launch_batch<256>(
                dh.p, df.p, dp.p + base, nb,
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
int kfg_fold_periods(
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
```

## 4.1 Why the implementation is exact

There are five independent parts to the guarantee.

### A. Positions

The screening loop starts with:

```cpp
q = i * step + KF_HALF;
```

and continues while:

```cpp
q <= last + KF_HALF
```

with event indices:

```cpp
k = q >> KF_SHIFT;
```

This is algebraically identical to the original:

```cpp
for (c = i * step; c <= last; c += P)
    k = (c + KF_HALF) >> KF_SHIFT;
```

The paired loop executes the same positions; it only changes the association of the approximate sums.

The final refinement uses the original loop directly.

### B. Counting

Every positive original normalization is encoded as a positive half normalization. Every zero remains zero.

Thus the `min_ses` test is exact.

### C. Pruning

Every valid phase's reference score lies within its screening interval.

If a potential winner would be the second or later qualifying candidate from a thread's stripe, the second-upper-bound test forces the entire stripe to be rechecked.

There is no fixed-size candidate-list truncation.

### D. Exact refinement

The original float32 values are converted exactly to FP64.

The numerator and denominator additions occur in the original event order.

The final square root and division use correctly rounded FP64 operations. The extrema comparisons are done in FP64 and ties select the smaller phase index.

Under the usual IEEE round-to-nearest CPU build, this should produce the same stored float32 extrema and Q40 lags as `kf_fold_periods`, not merely a relative-error tolerance of \(2\times10^{-7}\).

### E. Invalid phases

`kf_fold_periods` assigns invalid phases a score of zero, rather than excluding them from extrema.

The new kernel explicitly retains the earliest zero-valued invalid phase.

For example, when all valid scores are negative and at least one invalid phase exists, the maximum is zero at the earliest invalid phase, exactly as in the reference.

## 4.2 Expected memory traffic

The main comparison is:

| Component | Current kernel | New screening kernel |
|---|---:|---:|
| Input bytes per logical visit | 8 | 4 |
| Accumulator operations | 8 Kahan FP ops | 3 ordinary FP additions |
| Number of independent accumulation streams | 2 | 6 |
| Additional absolute-value operation | No | Yes |
| Exact valid-sample counting | Yes | Yes |
| Interval construction | No | Once per valid phase |
| Exact recheck | No | Candidate phases only |

At the stated \(8.22\times10^{11}\) visits, the packed inputs require 3.29 TB of useful traffic instead of 6.57 TB.

For a rough refinement-cost calculation, suppose a period has \(H\) phases and two candidate phases need exact refinement.

The extra logical bytes per original visit are approximately

\[
8\frac{2}{H}.
\]

The exact reads will often be poorly coalesced. If each exact `float2` load consumes a complete 32-byte cache sector, a conservative sector-traffic estimate is

\[
32\frac{2}{H}.
\]

| Phases/period | Packed bytes/visit | Extra exact bytes/visit, sector estimate | Total |
|---:|---:|---:|---:|
| 125 | 4.00 | 0.512 | 4.512 |
| 256 | 4.00 | 0.250 | 4.250 |
| 1000 | 4.00 | 0.064 | 4.064 |
| 10000 | 4.00 | 0.006 | 4.006 |
| 100000 | 4.00 | 0.0006 | 4.001 |

This is why I think screening is worth trying.

The main performance risk is not the ordinary two-candidate refinement. It is:

- A loose error bound on highly cancelling phases.
- Dense stripe rechecks.
- Per-phase interval overhead at long periods.
- Sparse FP64 threads with very long dependent loops.
- Register pressure and occupancy.

The dense buffer is provisioned for the worst case, but is written only for dense periods. With the supplied batch size its maximum device allocation is 128 MiB. It is not a 128 MiB traffic cost per batch unless every period takes the dense path.

## 4.3 First changes I would benchmark after implementing it

The implementation is intentionally conservative rather than maximally tuned.

In this order:

1. Replace the host-side per-call allocations with reusable buffers.
2. Improve dispatch by splitting batches precisely at the 128/256-thread threshold.
3. Benchmark two-way versus four-way independent screening sums.
4. Measure the distribution of candidate counts and ambiguous stripes.
5. Benchmark `SPARSE_CAP = 4, 6, 8, 12`.
6. If sparse FP64 refinement is expensive, bucket candidates by event count and launch separate refinement kernels.
7. For long-period ranges, specialize loops for 3, 4, 5, … events.

I would not change the numerical interval calculation until candidate statistics show that it is necessary.

---

# 5. FP16 versus BF16 versus 16-bit fixed point

## 5.1 FP16

FP16 has unit roundoff \(2^{-11}\approx4.88\times10^{-4}\).

It is the most attractive default format here because:

- It provides approximately a factor-two reduction in input traffic.
- The numerator and denominator can be independently scaled.
- It retains relative precision across a fairly broad dynamic range.
- It has efficient conversion instructions.
- Its worst-case quantization error is small enough to make sparse refinement plausible.

The kernel does not perform the sums in half precision. That would be a considerably less attractive proposition.

## 5.2 BF16

BF16 has unit roundoff \(2^{-8}\approx3.91\times10^{-3}\), eight times worse than FP16.

The wider exponent range is unlikely to compensate for that on normalized Kepler statistics.

A numerator error bound proportional to

\[
0.004\sum|x_k|
\]

can become quite loose when thousands of events cancel.

As an example, suppose the normalized per-event contribution is order one, with an average absolute contribution of 0.8, and the denominator is approximately \(\sqrt M\).

Then the numerator quantization component of the MES bound is of order

\[
u_q\,0.8\sqrt M.
\]

| Events | FP16 quantization component | BF16 quantization component |
|---:|---:|---:|
| 3 | 0.00068 | 0.0054 |
| 100 | 0.0039 | 0.031 |
| 1000 | 0.0124 | 0.099 |
| 3000 | 0.0214 | 0.171 |

These are conservative, not RMS errors.

BF16 saves the same number of bytes as FP16 but will generally generate more candidates. I would not start there.

## 5.3 Signed/unsigned 16-bit fixed point

This deserves a real benchmark, especially if the input distributions are well behaved.

Let

\[
q_x=\operatorname{round}(x/\Delta_x),
\qquad
q_y=\operatorname{round}(y/\Delta_y).
\]

Store a signed `int16_t` numerator and unsigned `uint16_t` denominator in one 32-bit word.

With \(M\le4096\), signed 32-bit accumulators are sufficient:

\[
4096\cdot32767=134213632,
\]

\[
4096\cdot65535=268431360.
\]

Both fit comfortably.

The inner loop can then be as simple as:

```cpp
uint32_t v = packed[k];

int x = (int16_t)(v & 0xffffu);
int y = (int)(v >> 16);

num += x;
den += y;
ns += y > 0;
```

The integer sums are exact.

With nearest rounding and a positive normalization clamp:

\[
|N-\Delta_x S_x|\le M\Delta_x/2,
\]

\[
|D-\Delta_y S_y|\le M\Delta_y.
\]

Include the tiny FP64-reference accumulation allowance, construct the corresponding conservative MES interval, and use the same refinement rule.

The problem is the maximum input magnitude.

If one normalized correlation outlier has magnitude 100 and most correlations have magnitude one, global fixed-point scaling gives

\[
\Delta_x\approx100/32767\approx0.00305.
\]

At 3000 events the conservative absolute numerator error is about 4.58, or about 0.084 MES for a denominator of \(\sqrt{3000}\).

In such a case FP16 is likely better.

If the maximum is only 5, this fixed-point method becomes very competitive.

**Decision rule:** measure

\[
\frac{\max|x|}{\operatorname{mean}|x|}
\]

and the analogous normalization distribution for a few hundred real duration arrays.

If the correlation ratio is routinely below roughly 20–30, I would seriously benchmark the fixed-point implementation.

---

# 6. Why shared-memory tiling across several periods is difficult

The tempting argument is:

> Load a tile once, fold it into eight nearby periods, and reduce L2 traffic by eight.

Unfortunately, folding is not a simple pointwise kernel. Every sample contributes to a period-dependent phase accumulator.

For one period with \(H\) phases, even storing just

```cpp
float numerator;
float denominator;
int valid_count;
```

requires \(12H\) bytes of accumulator state.

For Kahan sums it is closer to \(20H\) bytes.

Suppose a CTA handles four periods:

| Phases per period | Four-period ordinary accumulator storage | Four-period Kahan storage |
|---:|---:|---:|
| 128 | 6 KiB | 10 KiB |
| 256 | 12 KiB | 20 KiB |
| 1000 | 47 KiB | 78 KiB |
| 10000 | 469 KiB | 781 KiB |
| 100000 | 4.58 MiB | 7.63 MiB |

That is before allocating any shared-memory tile.

For short periods the approach is feasible. For long periods it usually is not.

### A layout worth prototyping for short periods

For \(H\le256\):

- One CTA handles two to four nearby periods.
- Each period gets one or several warps.
- Load a 2048–4096-sample tile into shared memory.
- Keep phase accumulators in registers.
- Advance through events whose rounded positions lie in the tile.
- Double-buffer with `cp.async` where beneficial.
- Synchronize before reusing the tile.

For a 4096-sample tile:

- `float2`: 32 KiB.
- Packed `half2`: 16 KiB.

Four periods can potentially amortize L2 traffic by a factor of four, but all samples still need shared-memory reads, and the CTA has to finish a tile for every participating period before moving on.

For \(n=214000\), there are about 53 such tiles.

The practical liabilities are:

- Additional shared-memory load instructions.
- CTA-wide synchronization.
- Shared-memory bank conflicts.
- Unequal event counts among periods.
- Keeping enough independent warps resident.
- Register pressure from multiple phase accumulators.

The theoretical fourfold L2 reuse is not a fourfold kernel speedup.

I would first use Nsight Compute to establish that the relevant short-period range is strongly L2-throughput-limited even after packing. Only then would I develop this kernel.

---

# 7. Sorting, batching and exact partial-sum reuse

## 7.1 Sorting and batching

Your period grid is already increasing, which is favorable.

Do not add a general sort to the hot path.

Instead, annotate or partition the grid when it is built:

```text
A: H <= 128
B: 129 <= H <= 256
C: H > 256, M > 64
D: 17 <= M <= 64
E: 5 <= M <= 16
F: M <= 4
```

Here

\[
M=\lfloor L/P\rfloor+1.
\]

These groups have quite different instruction mixes and optimal layouts.

For long periods, exact specialization by `M` is particularly useful. For example, the `M=3`, `min_ses=3` screening fold can be expressed as three unconditional loads for the active prefix:

```cpp
a = data[round(lag)];
b = data[round(lag + P)];
c = data[round(lag + 2*P)];
```

No event-count loop is required. The active prefix calculation guarantees that all three positions exist.

For `step == KF_ONE`, the addressing can be simplified further using the exact identity

\[
\operatorname{round}(i+jP)=i+\operatorname{round}(jP)
\]

when \(i\) is an integer sample lag.

In Q40:

```cpp
int base_j = (int)((jP + KF_HALF) >> KF_SHIFT);
int k = i + base_j;
```

This permits computing event offsets once per CTA or once per warp, instead of performing general multiply-and-shift positioning independently for every thread.

The endpoint must still be checked against the unrounded Q40 position. Do not replace that with `k < n`.

## 7.2 Reusing partial sums across nearby periods

For `step == KF_ONE`, write

\[
b_j(P)=\left\lfloor jP+\frac12\right\rfloor
\]

in sample units.

The numerator vector over a common active phase range is

\[
N_P[i]=\sum_j x[i+b_j(P)].
\]

For periods \(P\) and \(P+\Delta\), individual terms can be shared exactly whenever

\[
b_j(P+\Delta)=b_j(P).
\]

More generally, if over a group of events

\[
b_j(P+\Delta)-b_j(P)=c
\]

is a constant integer, the corresponding partial-sum vector for the second period is a shifted view of the first.

That is an exact combinatorial reuse opportunity.

The difficulty is the grid spacing. Your grid uses approximately

\[
\Delta=\frac{\text{maxSep}}{M}.
\]

By the final events, the shift has accumulated to approximately `maxSep`, which is often several samples or more.

Thus the difference sequence

\[
b_j(P+\Delta)-b_j(P)
\]

will change repeatedly during the fold. It is not a single constant shift.

For fractional steps the reusable groups become more complicated because

\[
\operatorname{round}(is+jP)
\]

does not decompose into \(i+\operatorname{round}(jP)\).

There are two further issues:

1. Computing and tracking the reusable groups has a cost.
2. Reusing floating-point partial sums changes addition order.

The second issue can be resolved by using exact integer screening sums followed by the same certified refinement. That is an attractive research direction if fixed-point screening works well.

I would not attempt to reuse rounded floating-point partial sums and assume agreement based solely on the closeness of periods.

---

# 8. Incremental subsequent passes

This is the best algorithmic optimization after the initial full fold.

The crucial observation is stronger than simply tracking which samples were masked:

> A phase whose complete set of rounded sample indices avoids the newly modified samples has exactly the same MES as in the previous pass.

The zeroed samples can change both numerator and denominator. A touched phase's MES can increase, decrease, or become zero.

Therefore it is not safe to consider only the previous winner.

## 8.1 Exact enumeration of touched phases

Suppose the new mask includes a contiguous inclusive sample interval

\[
[a,b].
\]

Because sample indexing is round-half-up,

\[
a\le\operatorname{round}(q)\le b
\]

if and only if the Q40 position lies in the half-open interval

\[
[aF-F/2,\ (b+1)F-F/2),
\qquad F=2^{40}.
\]

Clip this interval to

\[
[0,L+1)
\]

where `+1` is one Q40 tick, not one sample.

Call the resulting endpoints \(A,B\).

For a trial period \(P\), a phase lag is touched when

\[
A\le is+jP<B
\]

for some nonnegative integer \(j\).

Equivalently, project the position interval modulo \(P\). For each intersected period cell:

\[
u=\max(0,A-jP),
\]

\[
v=\min(P,B-jP).
\]

The exact touched phase-index interval is

\[
\boxed{
\left[
\left\lceil\frac{u}{s}\right\rceil,
\left\lceil\frac{v}{s}\right\rceil
\right).
}
\]

Merge overlaps from all masks.

If a clipped interval has length at least \(P\), it touches every phase.

Here is the exact integer mapping as a reusable host/device-style helper. It emits at most two intervals when the mask is shorter than one trial period.

```cpp
struct PhaseRange {
    int64_t first;
    int64_t end;      // exclusive
};

static inline kf_q ceil_nonnegative(kf_q x, kf_q y)
{
    return x / y + (x % y != 0);
}

static int project_mask(
    int32_t a,
    int32_t b,
    int32_t n,
    kf_q P,
    kf_q step,
    PhaseRange out[2])
{
    const kf_q last = (kf_q)(n - 1) << KF_SHIFT;

    kf_q A = (kf_q)a * KF_ONE - KF_HALF;
    kf_q B = ((kf_q)b + 1) * KF_ONE - KF_HALF;

    if (A < 0)
        A = 0;

    if (B > last + 1)
        B = last + 1;

    if (A >= B)
        return 0;

    const kf_q H = ceil_nonnegative(P, step);

    if (B - A >= P) {
        out[0] = PhaseRange{0, H};
        return 1;
    }

    // Since B-A<P, at most two cells are intersected.
    kf_q start = A % P;
    kf_q width = B - A;

    int count = 0;

    if (width <= P - start) {
        kf_q lo = ceil_nonnegative(start, step);
        kf_q hi = ceil_nonnegative(start + width, step);

        if (lo < hi)
            out[count++] = PhaseRange{lo, hi};
    } else {
        kf_q lo = ceil_nonnegative(start, step);

        if (lo < H)
            out[count++] = PhaseRange{lo, H};

        kf_q remainder = width - (P - start);
        kf_q hi = ceil_nonnegative(remainder, step);

        if (hi > 0)
            out[count++] = PhaseRange{0, hi};
    }

    return count;
}
```

Use the actual integer mask ranges produced by lines 423–427 of `kr_search.cu`. Do not independently reconstruct the masks on the GPU using slightly different floating-point arithmetic.

It is safe to project a superset of the newly changed samples; that merely causes extra work.

## 8.2 Preserving the previous winner

Store the previous extrema and their lags for each period.

At minimum:

```cpp
struct Previous {
    kf_q max_lag;
    kf_q min_lag;
};
```

The exact previous scalar values can either be stored as doubles or recomputed from these two lags using the current arrays when the phase is untouched.

The latter is cheap and avoids propagating any float32 extrema rounding into an exact comparison.

For each period:

1. Project and merge all new mask intervals.
2. Determine whether the old maximum lag is touched.
3. Determine whether the old minimum lag is touched, if minimum output is required.
4. If both requested winners are untouched:
   - Seed extrema with those winners, evaluated exactly.
   - Recompute all touched phases.
   - Reduce using the original lag tie rule.
5. If an old requested winner is touched:
   - Fall back to a full fold of that period, unless a previous exact retained candidate proves the best untouched score.

The proof is simple. All untouched phases have their original scores, and the previous untouched winner was at least as good as every one of them.

It follows that the new winner is either that previous winner or one of the newly touched phases.

### Retaining a few runners-up

A useful extension is to store the previous top-4 or top-8 phase extrema for each period.

If the previous best is touched, but the first untouched item in the ordered top-\(K\) list is known, it is the exact best untouched phase.

Thus no full fold is needed.

Storage cost for four phase indices per period:

\[
3.84\times10^6 \times 4 \times 4
=61.4\ {\rm MB}
\]

for 32-bit phase indices.

This is reasonable.

However, the top-\(K\) list must itself be certified. The maximum-only screening threshold cannot simply be reused to claim exact second-through-fourth place. A top-\(K\) screen requires the corresponding \(K\)-th largest lower bound.

I would implement \(K=1\) first and measure the untouched-winner rate.

## 8.3 Important simplification in your actual search

`kr_search.cu` uses `mn[i]` only to report `minm` on the first pass.

The subsequent search decision depends on `mx` and `lx`.

Therefore, on subsequent passes you can use:

```cpp
min_mes = NULL;
min_lag = NULL;
```

and omit the minimum entirely.

This matters more for the incremental implementation than the ordinary full-fold implementation: you only need the previous maximum to remain untouched.

It also makes the certified screening refinement almost half as expensive in the common two-candidate case.

## 8.4 How much work is saved?

Let \(f\) be the fraction of samples newly masked, and \(M\) the number of events in a trial phase.

Under an independence approximation, the touched-phase fraction is

\[
q(M,f)=1-(1-f)^M.
\]

This is not a correctness assumption; it is only a performance model. The actual periodic masks have correlations that can make the estimate inaccurate at harmonics.

| Newly masked fraction | 3 events | 10 events | 50 events | 200 events | 1000 events |
|---:|---:|---:|---:|---:|---:|
| 0.1% | 0.30% | 1.00% | 4.88% | 18.1% | 63.2% |
| 0.5% | 1.49% | 4.89% | 22.2% | 63.3% | 99.3% |
| 1% | 2.97% | 9.56% | 39.5% | 86.6% | ~100% |
| 5% | 14.3% | 40.1% | 92.3% | ~100% | ~100% |

This shows exactly where incremental folding helps:

- Long trial periods: often excellent.
- Short trial periods with many events: frequently almost no saving.
- Short-period **detected signals**: masks may cover a substantial fraction of the input, reducing the incremental opportunity across all periods.

For example, suppose the detected and trial durations are both 5 hours.

The window length is approximately

\[
(1.5\times5+5)\times6.12
\approx76.5
\]

super-resolution samples.

A 10-day detection has a period of about 1468 super-resolution samples, so the window mask covers approximately 5.2% of the data before accounting for gaps and overlaps.

A 100-day detection covers about 0.52%.

These are very different incremental workloads.

### Hard upper bound on total savings

The average number of passes is 1.45.

Even if every repeat pass became free:

\[
S_{\rm incremental,max}=1.45.
\]

If repeat passes cost a fraction \(r\) of an ordinary full pass:

\[
\boxed{
S_{\rm incremental}=\frac{1.45}{1+0.45r}.
}
\]

| Repeat-pass cost fraction \(r\) | Overall speedup |
|---:|---:|
| 0.90 | 1.03× |
| 0.75 | 1.08× |
| 0.50 | 1.18× |
| 0.25 | 1.30× |
| 0.10 | 1.39× |
| 0.00 | 1.45× |

My realistic initial target is repeat passes costing 40–70% of an ordinary fold, for an overall speedup of roughly 1.10–1.23×.

Start by instrumenting the touched-phase and touched-winner fractions. That measurement does not require building the complete incremental kernel.

---

# 9. Equivalence tests

There are two different kinds of testing needed.

The mathematical interval argument establishes why pruning is sufficient. Testing establishes that the implementation actually obeys that argument, including boundary conditions, compiler behavior, and the data distributions in the real search.

## 9.1 First gate: exact CPU comparison

The acceptance test should now be stricter than the existing `2e-7` relative error test.

For the max/min-only path:

```text
max_mes: identical binary32 result
min_mes: identical binary32 result
max_lag: identical int64 result
min_lag: identical int64 result
```

Use the same CPU compiler settings that produced the validated scientific reference, without fast-math reassociation.

Here is a complete comparison helper that can be linked into your existing benchmark or called after loading a real duration array.

```cpp
#include "kfold.h"
#include "kfold_cuda.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>

static uint32_t float_bits(float x)
{
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

int check_certified_fold(
    const float *corr,
    const float *norm2,
    int32_t n,
    const kf_q *periods,
    int32_t np,
    kf_q step,
    int32_t min_ses)
{
    std::vector<float> cmax(np), cmin(np);
    std::vector<float> gmax(np), gmin(np);

    std::vector<kf_q> cmaxlag(np), cminlag(np);
    std::vector<kf_q> gmaxlag(np), gminlag(np);

    int rc = kf_fold_periods(
        corr, norm2, n,
        periods, np, step, min_ses,
        cmax.data(), cmaxlag.data(),
        cmin.data(), cminlag.data(),
        nullptr, nullptr, nullptr, nullptr);

    if (rc != 0) {
        fprintf(stderr, "CPU reference failed\n");
        return -1;
    }

    double ms = 0.0;

    rc = kfg_fold_periods(
        corr, norm2, n,
        periods, np, step, min_ses,
        gmax.data(), gmaxlag.data(),
        gmin.data(), gminlag.data(),
        nullptr, nullptr, nullptr, nullptr,
        &ms);

    if (rc != 0) {
        fprintf(stderr, "GPU fold failed\n");
        return -1;
    }

    int mismatches = 0;

    for (int32_t p = 0; p < np; ++p) {
        bool bad =
            float_bits(cmax[p]) != float_bits(gmax[p]) ||
            float_bits(cmin[p]) != float_bits(gmin[p]) ||
            cmaxlag[p] != gmaxlag[p] ||
            cminlag[p] != gminlag[p];

        if (!bad)
            continue;

        if (mismatches < 20) {
            fprintf(stderr,
                "period[%d] Q=%lld P=%.14g step=%.14g\n"
                "  CPU max %.9g (%08x) lag %lld\n"
                "  GPU max %.9g (%08x) lag %lld\n"
                "  CPU min %.9g (%08x) lag %lld\n"
                "  GPU min %.9g (%08x) lag %lld\n",
                p,
                (long long)periods[p],
                kf_from_q(periods[p]),
                kf_from_q(step),

                cmax[p], float_bits(cmax[p]),
                (long long)cmaxlag[p],

                gmax[p], float_bits(gmax[p]),
                (long long)gmaxlag[p],

                cmin[p], float_bits(cmin[p]),
                (long long)cminlag[p],

                gmin[p], float_bits(gmin[p]),
                (long long)gminlag[p]);
        }

        ++mismatches;
    }

    printf("periods=%d mismatches=%d GPU_ms=%.3f\n",
           np, mismatches, ms);

    return mismatches ? 1 : 0;
}
```

The CPU call must not accidentally be exercising the replacement GPU function's CPU fallback. On a normal DR25 grid, verify `kernel_ms > 0` in this test, except for all-zero inputs.

## 9.2 Second gate: adversarial synthetic tests

I would explicitly test the following cases.

### Fixed-point boundaries

For integer \(a\), include event positions at

```cpp
a * KF_ONE + KF_HALF - 1
a * KF_ONE + KF_HALF
a * KF_ONE + KF_HALF + 1
```

and endpoints at:

```cpp
last - 1
last
last + 1
```

Include periods one Q40 tick either side of integer sample periods and exact phase-count transitions.

### Signal and cancellation cases

- All correlations zero.
- All normalizations zero.
- Exactly two positive normalizations in every phase.
- Exactly three positive normalizations in selected phases.
- Positive correlations only.
- Negative correlations only.
- Alternating large positive and negative correlations.
- Numerators that cancel exactly.
- Numerators that cancel to a tiny nonzero result.
- Repeated data producing exact extrema ties.
- A valid negative maximum competing against an invalid zero.
- Widely separated powers-of-two in both channels.
- Positive normalizations that would underflow without the half-positive clamp.
- Values around FP16 normal/subnormal boundaries.

### Refinement cases

Force:

- A unique possible maximum.
- Many near-tied maxima.
- Two overlapping candidates belonging to the same thread stripe.
- More than `SPARSE_CAP` candidates.
- Every phase to have an unbounded interval.
- All phases to be invalid.
- A period whose active prefix contains only one phase.

The dense path should be tested deliberately, not left to chance.

## 9.3 Third gate: real Kepler data

Your existing `KR_DUMP_FOLD` facility already provides most of the required data.

I would use:

1. Approximately 100–300 real stars covering a wide range of noise and variability.
2. All 14 durations.
3. Stratified periods from every event-count and phase-count range.
4. All periods for a smaller set of representative stars.
5. Every successive mask state for stars with multiple detections.

For the stratified sample, I would include at least:

```text
M = 3, 4, 5, 6, 8, 16, 32, 64, 128, 256,
    512, 1024, 2048, and maximum M
```

and periods around the exact points where `M` changes.

The CPU reference can be expensive, so sample periods rather than uniformly sampling only stars. A period sample covering the arithmetic boundaries is more valuable than thousands of nearly identical neighboring grid points.

## 9.4 Fourth gate: validate the complete search

The final scientific comparison is not merely per-period extrema.

Compare:

- `fold` summary lines, excluding timing.
- Number of periods above the detection threshold.
- `peak` period indices and lags.
- Winning duration.
- TCE period and epoch.
- Detection decision at 7.1.
- Exact sample masks generated after each detection.
- Number of passes.
- `mes_unmasked`, `events_unmasked`, and `masked_frac`.

A near-tie that changes an epoch may change a mask, which may change the entire sequence of subsequent search results.

That is one of the main reasons I prefer exact FP64 extrema refinement over accepting approximate FP16 maxima after a statistical error study.

One caveat: if CPU-reference agreement improves relative to the old Kahan CUDA implementation, a very small number of old GPU search results may change. In that situation the CPU reference, not the old GPU result, should be authoritative.

---

# 10. Benchmarking and profiling plan

## 10.1 Separate the phases of execution

Instrument the following independently:

```text
host packing
host period planning
device allocation
H2D inputs
screen kernel
sparse refinement kernel
dense refinement kernel
D2H outputs
total wall time
```

Your existing `kernel_ms` measures only GPU kernel execution, while `fold_s` includes the host-side overhead. Both are useful.

The code supplied above uses CUDA events around all three stages, but I would add separate events during performance development.

## 10.2 Candidate statistics

These are the most important new counters:

```text
number of periods
number of screened phases
number of screened sample visits
number of impossible phases skipped
number of sparse periods
number of dense periods
number of candidate phases
number of ambiguous stripes
number of exact sample visits
number of unbounded intervals
```

I would record them by duration and by event-count bucket.

My initial Go/No-Go targets would be:

| Metric | Good initial target |
|---|---:|
| Exact recheck visits / original visits | < 3% |
| Dense periods | < 5% |
| Unbounded intervals | Much less than 1% |
| Screening speedup before refinement | > 1.5× |
| Refinement time / total new kernel time | < 20% |
| Local-memory spilling | Essentially zero |

These are targets, not assumptions.

A high dense-period count alone is not necessarily fatal if only two short stripes are rechecked in each dense period.

## 10.3 Nsight Compute

Start with a representative subset of periods, not an entire star:

```bash
ncu \
  --section SpeedOfLight \
  --section MemoryWorkloadAnalysis \
  --section Occupancy \
  --section SchedulerStats \
  --section WarpStateStats \
  --section SourceCounters \
  ./bench_gpu ...
```

Useful metrics, subject to Nsight Compute version and architecture support, include:

```text
gpu__time_duration.sum

dram__bytes_read.sum
dram__bytes_write.sum

lts__t_sectors_op_read.sum
lts__t_sectors_op_write.sum

l1tex__t_sectors_pipe_lsu_mem_global_op_ld.sum

sm__warps_active.avg.pct_of_peak_sustained_active

smsp__warp_issue_stalled_long_scoreboard_per_warp_active.pct
smsp__warp_issue_stalled_short_scoreboard_per_warp_active.pct
smsp__warp_issue_stalled_math_pipe_throttle_per_warp_active.pct

launch__registers_per_thread
```

Interpretation:

- **High L2 throughput and high long-scoreboard stalls:** packing should help.
- **Low L2 throughput and high dependency stalls:** independent accumulator streams and unrolling should help.
- **High register count and spills:** simplify screen bookkeeping or split kernel specializations.
- **High DRAM traffic despite fitting inputs in L2:** examine concurrent processes, cache thrashing, and output traffic.
- **Dominant sparse refinement:** bucket exact candidates by event count and improve its scheduling.
- **Dominant long-period interval overhead:** implement the fixed-event-count specializations.

Also inspect the generated SASS. Confirm that the packed input is loaded as one 32-bit word and the original as one 64-bit record, rather than being decomposed into inefficient separate loads.

---

# 11. Cost per 200,000 stars

## 11.1 Current GPU arithmetic

Using your measured time:

\[
6.6\times1.45=9.57\ {\rm GPU\ seconds/star}.
\]

For 200,000 stars:

\[
200000\times9.57
=1\,914\,000\ {\rm GPU\ seconds},
\]

or

\[
531.67\ {\rm GPU\ hours}.
\]

At \$0.25/hour:

\[
\boxed{\$132.92}
\]

of perfectly utilized GPU time.

Your observed estimate is about \$170, corresponding to:

\[
170/0.25=680\ {\rm billed\ hours}.
\]

This implies an effective utilization factor of approximately

\[
531.67/680=78.2\%.
\]

The difference is plausible given CPU scheduling, startup, GPU waits, pod overhead, and periods without perfectly overlapped work.

I would therefore use both numbers: the theoretical GPU-only cost and the empirically calibrated pod cost.

## 11.2 Projected savings

Assuming the same utilization factor continues to apply:

| Effective total speedup | GPU seconds/star | GPU hours | Ideal GPU cost | Proportional pod estimate |
|---:|---:|---:|---:|---:|
| 1.00× | 9.57 | 531.7 | $132.92 | $170.00 |
| 1.10× | 8.70 | 483.3 | $120.83 | $154.55 |
| 1.20× | 7.98 | 443.1 | $110.76 | $141.67 |
| 1.30× | 7.36 | 409.0 | $102.24 | $130.77 |
| 1.40× | 6.84 | 379.8 | $94.94 | $121.43 |
| 1.50× | 6.38 | 354.4 | $88.61 | $113.33 |
| 1.60× | 5.98 | 332.3 | $83.07 | $106.25 |
| 1.80× | 5.32 | 295.4 | $73.84 | $94.44 |
| 2.00× | 4.79 | 265.8 | $66.46 | $85.00 |

The proportional pod estimate is optimistic if some of the existing overhead is fixed or the CPU becomes limiting.

## 11.3 CPU bottleneck after acceleration

Your CPU work is about 60 CPU-seconds/star.

For 200,000 stars:

\[
12\,000\,000\ {\rm CPU\ seconds}
=3333.3\ {\rm CPU\ core\ hours}.
\]

To keep one fully utilized GPU fed, the effective CPU parallelism required is approximately

\[
C_{\rm required}=\frac{60}{9.57/S}
=6.27S.
\]

| GPU speedup | Effective CPU cores required per GPU |
|---:|---:|
| 1.00× | 6.27 |
| 1.20× | 7.52 |
| 1.40× | 8.78 |
| 1.50× | 9.40 |
| 1.60× | 10.03 |
| 1.80× | 11.29 |
| 2.00× | 12.54 |

This is an important constraint on the financial value of GPU optimization.

For example, on a pod with eight effective CPU cores, perfectly overlapped processing cannot beat

\[
60/8=7.5\ {\rm seconds/star}.
\]

The corresponding lower bound on pod cost at \$0.25/hour is

\[
\frac{200000\times7.5}{3600}\times0.25
=\boxed{\$104.17}.
\]

At that point, a 2× GPU speedup and a 1.3× GPU speedup would produce approximately the same steady-state throughput.

The ideal overlapped pod economics, ignoring other overheads, are:

| Effective CPU cores | Baseline cost | 1.4× GPU | 1.6× GPU | 2.0× GPU |
|---:|---:|---:|---:|---:|
| 6 | $138.89 | $138.89 | $138.89 | $138.89 |
| 8 | $132.92 | $104.17 | $104.17 | $104.17 |
| 10 | $132.92 | $94.94 | $83.33 | $83.33 |
| 12 | $132.92 | $94.94 | $83.07 | $69.44 |
| 16 | $132.92 | $94.94 | $83.07 | $66.46 |

These assume the CPU cores are included in the hourly pod price and provide the effective CPU throughput implied by your 60 CPU-seconds/star measurement.

For comparing rentals, the objective should therefore be:

\[
\boxed{
\text{cost per star}
=
\frac{\text{pod hourly price}}{3600}
\max\left(
  t_{\rm GPU},
  \frac{60}{C_{\rm effective}}
\right)
}
\]

with an additional allowance for measured pipeline overhead.

I would not pay a substantial premium for a 4090 pod with insufficient CPU capacity.

---

# 12. What I would actually implement first

I would divide the work into three engineering milestones.

### Milestone A — low risk

- Count exact visits using the formula above.
- Measure 128 versus 256 threads by period range.
- Eliminate impossible phase suffixes.
- Benchmark one versus two concurrent GPU processes.
- Reuse CUDA allocations and duration-independent period grids.

**Target:** reduce 6.6 seconds to approximately 5.6–6.2 seconds without changing the summation algorithm.

### Milestone B — highest expected return

Implement and validate the certified packed screening kernel above.

Measure candidate multiplicity, exact recheck visits, and performance independently for short and long periods.

If packing is beneficial for short periods but interval construction is expensive for long periods, use a hybrid dispatch. There is no requirement that one CUDA kernel win across the entire grid.

**Target:** approximately 4.1–5.5 seconds per full star-pass, while matching the CPU-reference extrema and lags.

### Milestone C — incremental search

Retain previous winning phase indices, save newly masked integer intervals, and measure the untouched-winner and touched-phase distributions.

Only implement the incremental GPU fold for period ranges where the measured touched fraction is sufficiently small. For example, start with a dispatch threshold of 35–50% touched phases and benchmark the crossover.

**Target:** repeat passes requiring 40–70% of the optimized full-fold time.

---

**Bottom line:** I would budget for a **1.4–1.6× end-to-end GPU improvement as a credible engineering target**, with approximately \$106–\$121 per 200,000 stars under proportional pod utilization, subject to sufficient CPU capacity. A result approaching 2× is worth pursuing, but I would not base the project's cost model on it until the packed kernel's candidate statistics and physical cache traffic have been measured. The main scientific advantage of the proposed approach is that the speedup does not require relaxing the existing numerical contract; the final extrema can instead be made exactly reference-ordered FP64 results.
