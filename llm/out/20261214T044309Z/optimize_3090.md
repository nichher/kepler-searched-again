## Executive recommendation

I would optimize this for the 3090 as a **cache-resident, mixed integer/FP32 computation**, not as a conventional streaming-memory kernel. The distinction matters considerably for choosing optimizations.

Your assessment of the other assistant's suggestions is largely correct. However, I think there are two opportunities that neither proposal adequately addresses:

1. **Exploit the fact that the rounded event offsets are identical for every integer phase of a period.** This can remove most of the 64-bit fixed-point arithmetic from the inner loop without sacrificing a single bit of positional accuracy.
2. **Explicitly schedule more independent loads, without changing the accumulation order.** The present two-event loop interleaves accumulators, but that is not necessarily sufficient to expose enough memory-level parallelism on GA102.

I would also investigate the cost of `make_bounds` for long periods. The cost per phase, rather than per event, becomes important there.

My initial engineering priorities would be:

| Priority | Optimization | Potential benefit on applicable screening work | Risk |
|---|---|---:|---|
| 1 | Exact integer-phase event-offset specialization | 5–25% | Low |
| 2 | Four- and eight-event load unrolling | 5–25% | Low |
| 3 | Better block-size and period-class dispatch | 3–15% | Low |
| 4 | Faster certified bounds for long periods | 5–30% on long periods | Requires additional numerical verification |
| 5 | Load cache policy and L1 carveout | 0–10% | Low |
| 6 | Persistent allocations and CPU/GPU pipelining | 1–10% of wall time, workload dependent | Low–medium |
| 7 | Cooperative multi-period shared-memory kernel | Possibly 10–30% on short periods; could also regress | High |
| 8 | Fixed-point input packing | Uncertain; potentially negative | High |

These are **engineering estimates to prioritize experiments, not measurements**, and they overlap substantially.

For planning purposes, I would expect:

- **Current screening implementation on a 3090:** approximately **3.0–4.2 seconds per pass** of Kepler-7.
- **Reasonable optimization target:** **1.15–1.35×** over that implementation.
- **Excellent result:** **1.4–1.6×**, particularly if the short-period kernel responds well to specialization.
- I would not budget the production run assuming a 2× improvement.

The most important prerequisite is to establish the proportion of work at `step == KF_ONE`, the distribution of `plan.end` and `m`, and the actual refinement time. Those are not recoverable from the supplied timing totals.

---

# 1. Performance model for the RTX 3090

## 1.1. The size of the computation

For the stated workload, assuming unit phase step and ignoring skipped periods and end effects:

\[
N_{\rm events} \simeq 214000 \times 3.84\times10^6
=8.2176\times10^{11}.
\]

That is **822 billion screened sample contributions per pass**.

The corresponding logical input traffic is:

| Representation | Bytes/event | Logical traffic/pass |
|---|---:|---:|
| Original `float2` | 8 | 6.574 TB |
| Packed `__half2` | 4 | 3.287 TB |
| Packed pair of 16-bit integers | 4 | 3.287 TB |

At 936 GB/s, reading the packed representation from DRAM on every access would take **3.51 seconds**, even at perfect utilization.

But that is not the correct bandwidth floor.

Your packed array occupies:

\[
214000 \times 4 = 856000\ {\rm bytes}.
\]

This is approximately **13.6% of the 3090's 6 MiB L2 cache**. Even the packed and original arrays together occupy only 2.45 MiB.

The screen reads the packed array repeatedly. It does not need to fetch it from DRAM repeatedly.

In fact, your existing measurements are evidence of this:

| GPU | Screen time | Effective packed input bandwidth |
|---|---:|---:|
| RTX 4090 | 1.3 s | 2.53 TB/s |
| RTX A4000 | 6.3 s | 522 GB/s |
| RTX 3090, hypothetical | 3.3 s | 996 GB/s |

The A4000 has approximately 448 GB/s of nominal DRAM bandwidth. The 4090 has about 1 TB/s. Both are already processing more logical input than their nominal DRAM bandwidth would permit.

**Do not optimize to maximize GDDR6X bandwidth utilization.** Low DRAM bandwidth utilization can be a sign that this kernel is working well.

One qualification: if a duration uses `step < KF_ONE`, the number of logical sample contributions can be substantially larger than the estimate above. Also, even at unit step, fractional periods mean that “each sample once per period” is an excellent approximation, not a mathematical identity.

## 1.2. Why I expect roughly 3–4 seconds on the 3090

Two crude extrapolations using SM count and nominal boost clocks:

From A4000:

\[
6.3 \times
\frac{48 \times 1.56}{82 \times 1.695}
=3.39\ {\rm s}.
\]

From 4090:

\[
1.3 \times
\frac{128 \times 2.52}{82 \times 1.695}
=3.02\ {\rm s}.
\]

Neither is a proper architectural performance model. The 4090 has Ada's much larger L2 and different instruction behavior, and the A4000 has a different power envelope and cache configuration.

Nevertheless, they agree sufficiently well that I would use **3.4 seconds/pass as a provisional planning number**, with considerable uncertainty.

The A4000 result is also informative: halving the packed input traffic did not make the screen faster than Kahan. That strongly suggests that this is not simply a DRAM bandwidth problem.

## 1.3. What the inner loop actually costs

An approximate instruction inventory for one event in the existing screen is:

| Work | Approximate scalar instructions/event |
|---|---:|
| Advance 64-bit position | 2 |
| Extract rounded sample index | 1–2 |
| Address generation | 1–2 |
| Global load | 1 |
| Convert packed half values to FP32 | 1–2 |
| FP32 additions for `n`, `d`, `a` | 3 |
| Positive-weight test and count | 1–2 |
| Loop control, amortized | 1–2 |
| **Total** | **11–16** |

Actual SASS is authoritative here. In particular, `fabsf` can often be an operand modifier rather than an additional instruction, and address-generation instructions may combine some operations.

At roughly 1.7 GHz, GA102 has a theoretical issue capacity of:

\[
82 \times 4 \times 32 \times 1.7\,{\rm GHz}
\simeq 17.8\times10^{12}
\]

scalar-equivalent instruction issue slots per second, assuming four warp schedulers per SM issuing one warp instruction each cycle.

At 14 instructions/event:

\[
\frac{822\times10^9 \times 14}{17.8\times10^{12}}
\simeq 0.65\ {\rm s}.
\]

That is an **optimistic instruction-issue lower bound**, excluding bounds generation, reductions, refinement, inactive lanes, pipeline limitations, and stalls. It is not an achievable runtime estimate.

GA102 also cannot use its full advertised FP32 peak simultaneously with arbitrary amounts of integer arithmetic. Some of its execution capacity is shared between FP32 and INT32 operations.

The kernel combines:

- Integer additions and comparisons.
- 64-bit fixed-point arithmetic.
- Global load instructions.
- Half conversions.
- FP32 accumulation.
- Score-bound calculations.
- Per-phase selection.
- Inter-warp synchronization.

Consequently, the advertised 35.6 TFLOPS figure is not very useful for predicting its performance.

## 1.4. L1 and L2 behavior

For consecutive integer phases, a warp requests 32 packed values, or 128 useful bytes per event.

An aligned access requires four 32-byte sectors. An arbitrarily aligned access typically requires five.

Assuming uniformly distributed alignment modulo eight samples, the average is:

\[
\frac18(4)+\frac78(5)=4.875
\]

sectors per warp load, or 156 bytes for 128 useful bytes.

That is approximately **82% sector utilization** before considering cache reuse between adjacent warp requests.

Thus, the packed screen could generate about **4.0 TB/pass of L1-sector requests** rather than just 3.29 TB.

The L2 request traffic depends on the L1 hit rate:

| Hypothetical L1 sector hit rate | Approximate packed L2 read traffic/pass |
|---:|---:|
| 0% | 4.0 TB |
| 25% | 3.0 TB |
| 50% | 2.0 TB |
| 75% | 1.0 TB |

This simplified model ignores other loads, partial warps, merged outstanding requests, and metadata.

**I would not assume a low L1 hit rate just because the packed array is larger than L1.**

Each SM may have several resident CTAs, each processing a nearby period, and the warps of those CTAs may be visiting similar sections of the same array around the same time. Adjacent warps can also share boundary sectors.

There are therefore two different types of locality:

- **L2 locality:** very strong in principle because the complete packed array fits.
- **L1 locality:** potentially substantial, but strongly dependent on period distribution, CTA residency, and how far apart the resident CTAs have progressed.

This is a good reason to preserve sorted period order and not blindly bypass L1.

## 1.5. Occupancy on sm_86

The important GA102 limits are:

- 48 resident warps/SM.
- 1,536 resident threads/SM.
- 16 resident blocks/SM.
- 65,536 32-bit registers/SM.
- Up to 100 KiB shared memory/SM from the unified 128 KiB L1/shared resource.

The current screening kernel uses only about 40 bytes of explicit static shared memory. Registers are much more likely to constrain occupancy.

Approximate register-limited occupancy, including allocation granularity for these examples:

| Registers/thread | 64-thread CTA | 128-thread CTA | 256-thread CTA |
|---:|---:|---:|---:|
| 40 | 32 warps | 48 warps | 48 warps |
| 48 | 32 | 40 | 40 |
| 64 | 32 | 32 | 32 |
| 72 | 28 | 28 | 24 |
| 80 | 24 | 24 | 24 |
| 96 | 20 | 20 | 16 |

These are theoretical maxima, before shared-memory constraints and workload imbalance.

A particularly relevant consequence is that **64-thread blocks cannot exceed 32 resident warps on GA102**, because of the 16-block limit.

I would initially target:

- At least 24 resident warps.
- Preferably 32–40.
- No spills in the hot event loop.

I would not force 48 warps through `-maxrregcount` if doing so introduces local-memory traffic or prevents useful unrolling.

For this kernel, 28 warps with four independent outstanding loads each might easily outperform 40 warps with insufficient independent loads.

## 1.6. Refinement: count the work rather than assuming it is negligible

For a period with \(P\) phases and \(c\) exact candidate phases:

\[
\frac{\text{exact sample contributions}}
     {\text{screened sample contributions}}
\simeq \frac{c}{P}.
\]

For two candidates:

| Period in samples | Exact contributions relative to screen |
|---:|---:|
| 100 | 2% |
| 200 | 1% |
| 500 | 0.4% |
| 1,000 | 0.2% |
| 10,000 | 0.02% |

But exact contributions are disproportionately expensive:

- GA102 FP64 throughput is approximately 1/64 of its FP32 FMA throughput.
- Exact evaluation has two sequential FP64 accumulator chains.
- Adjacent sparse-refinement threads generally do not have coalesced accesses.
- Candidate counts and event counts diverge across threads.
- The sparse kernel has relatively little parallelism at the end of each batch.

For example, if 1% of the 822 billion contributions require refinement, that is 8.22 billion exact contributions and 16.4 billion FP64 additions. Even the ideal FP64 add-throughput floor is approximately 60 ms, before loads and dependency stalls.

My starting hypothesis for real, nondegenerate inputs would be:

| Stage | Provisional share of current GPU time |
|---|---:|
| Screen | 75–95% |
| Sparse refinement | 4–20% |
| Dense refinement and overhead | 1–10% |

These are hypotheses to measure, not inferred profile results. Pathological dense inputs could completely change that breakdown.

I would measure the fraction of periods entering dense refinement and, importantly, the number of `record.x == -2` stripes. Dense-period count alone is insufficient.

---

# 2. The most important optimization: eliminate per-phase Q40 arithmetic

This is the part I would implement first.

For unit phase step, the current loop computes:

```cpp
q = ((Q)i << KF_SHIFT) + KF_HALF;

for (...) {
    k = q >> KF_SHIFT;
    q += P;
}
```

Mathematically,

\[
\begin{aligned}
k(i,j)
&=\left\lfloor
\frac{i\,2^{40}+jP+2^{39}}{2^{40}}
\right\rfloor\\
&=i+
\left\lfloor
\frac{jP+2^{39}}{2^{40}}
\right\rfloor.
\end{aligned}
\]

Consequently, define:

```cpp
offset[j] = (j * P + KF_HALF) >> KF_SHIFT;
```

Then every phase uses:

```cpp
packed[i + offset[j]]
```

The offsets do not depend on phase.

This is **exact**, including the rounding-half-up convention. It is not a reduced-precision approximation.

Furthermore, the existing host plan already computes:

```cpp
m = last / P + 1;
```

Every phase has either `m` or `m-1` potential events, because every phase lag is less than `P`.

For unit phase steps, the last event is valid precisely when:

```cpp
i <= (last - (m - 1) * P) >> KF_SHIFT
```

Notice that this last test uses the unrounded position. Using the rounded sample index for this test would be incorrect.

Thus, the inner loop can use an integer event count:

```cpp
ne = m - 1 + (i <= last_full_phase);
```

No per-event 64-bit comparison is needed.

I would benchmark two implementations:

### A. Direct counted loop

Each thread maintains the Q40 position of the event at phase zero:

```cpp
Q pos = KF_HALF;

for (int j = 0; j < ne; ++j) {
    int k = i + (int)(pos >> KF_SHIFT);
    pos += P;
    ...
}
```

This retains the 64-bit increment but removes the general positional exit test and makes explicit unrolling easier.

### B. Shared event-offset table

At the beginning of the CTA:

```cpp
for (int j = t; j < m; j += T)
    offsets[j] = (int)(((Q)j * P + KF_HALF) >> KF_SHIFT);
```

Then:

```cpp
for (int j = 0; j < ne; ++j) {
    float2 x = __half22float2(packed[i + offsets[j]]);
    ...
}
```

This shares something that actually has considerable reuse: **the event-position calculation**, not the input values.

Every warp typically reads the same `offset[j]`, which is a shared-memory broadcast rather than a 32-way bank conflict.

The shared-memory cost is modest:

| Period | Approx. `m` | Offset table |
|---:|---:|---:|
| 100 | 2,140 | 8.36 KiB |
| 200 | 1,070 | 4.18 KiB |
| 400 | 535 | 2.09 KiB |
| 1,000 | 214 | 856 B |
| 10,000 | 22 | 88 B |
| Worst supported | 4,096 | 16 KiB |

The existing initialization barrier can also serve as the offset-table readiness barrier.

For \(P=200\), you are calculating about 1,070 offsets once, instead of performing the corresponding positional arithmetic about 214,000 times.

**Why it might not win:** it introduces a shared-memory-load → global-address dependency and extra shared-memory traffic. Some integer position arithmetic might also be cheaper than expected if the compiler exploits uniform execution. Hence the need to benchmark both versions.

This is substantially more promising than copying the packed data into shared memory without reuse.

---

# 3. Concrete changes to `src/kfold_cuda_screen.cu`

Below is the first implementation I would put into the autotuner. It preserves:

- The existing `make_bounds` arithmetic.
- The original even/odd FP32 accumulator assignment.
- The exact FP64 refinement implementation.
- The candidate-selection logic.
- The CPU fallback.
- The existing non-unit-step path.

I have not compiled or benchmarked these changes on a 3090 here.

## 3.1. Add selectable packed loads and counted event accumulation

Insert after the existing `read_packed` function, around line 181.

```cpp
// Compile-time cache policy for the packed screen.
enum LoadPolicy : int {
    LOAD_DEFAULT = 0,
    LOAD_LDG     = 1,
    LOAD_CG      = 2,
    LOAD_CS      = 3
};

template<int POLICY>
__device__ __forceinline__
__half2 load_half2(const __half2 *p)
{
    if constexpr (POLICY == LOAD_LDG)
        return __ldg(p);
    else if constexpr (POLICY == LOAD_CG)
        return __ldcg(p);
    else if constexpr (POLICY == LOAD_CS)
        return __ldcs(p);
    else
        return *p;
}

template<bool TABLE, int POLICY>
__device__ __forceinline__
__half2 load_unit_event(
    const __half2 *__restrict__ packed,
    const int *offsets,
    int phase,
    int event,
    Q &pos,
    Q P)
{
    int k;

    if constexpr (TABLE) {
        k = offsets[event] + phase;
    } else {
        k = (int)(pos >> KF_SHIFT) + phase;
        pos += P;
    }

    return load_half2<POLICY>(packed + k);
}

// Preserve exactly the original even/odd accumulation order.
//
// U controls independent loads, not the number of floating-point
// accumulator streams. A different U therefore does not invalidate
// the existing screening error analysis.
template<int U, bool TABLE, int POLICY>
__device__ __forceinline__
void accumulate_unit(
    const __half2 *__restrict__ packed,
    const int *offsets,
    int phase,
    int ne,
    Q P,
    Acc &a0,
    Acc &a1)
{
    static_assert(U == 2 || U == 4 || U == 8,
                  "unsupported unroll factor");

    Q pos = KF_HALF;
    int j = 0;

    // Request an entire group of samples before consuming them.
    // Keep the temporary values packed to reduce live registers.
    #pragma unroll 1
    for (; j + U <= ne; j += U) {
        __half2 v[U];

        #pragma unroll
        for (int r = 0; r < U; ++r) {
            v[r] = load_unit_event<TABLE, POLICY>(
                packed, offsets, phase, j + r, pos, P);
        }

        #pragma unroll
        for (int r = 0; r < U; r += 2) {
            a0.add(__half22float2(v[r]));
            a1.add(__half22float2(v[r + 1]));
        }
    }

    // Preserve parity in the remainder.
    if constexpr (U > 2) {
        #pragma unroll 1
        for (; j + 2 <= ne; j += 2) {
            __half2 x0 = load_unit_event<TABLE, POLICY>(
                packed, offsets, phase, j, pos, P);

            __half2 x1 = load_unit_event<TABLE, POLICY>(
                packed, offsets, phase, j + 1, pos, P);

            a0.add(__half22float2(x0));
            a1.add(__half22float2(x1));
        }
    }

    if (j < ne) {
        __half2 x = load_unit_event<TABLE, POLICY>(
            packed, offsets, phase, j, pos, P);

        a0.add(__half22float2(x));
    }
}
```

Why keep the temporary values as `__half2` rather than `float2`?

An eight-event tile is nominally eight 32-bit packed values versus sixteen unpacked FP32 values. The compiler can still reorder conversions, so inspect register counts and SASS, but this gives it a better opportunity to limit register pressure.

Also, the code deliberately does not use four or eight independent summation streams yet. It first tests independent **loads** with unchanged summation order.

## 3.2. Extend the screening kernel template

Change:

```cpp
template<int T, bool UNIT>
__global__
void screen_kernel(
```

to:

```cpp
template<int T, bool UNIT,
         int U = 0,
         bool TABLE = false,
         int POLICY = LOAD_DEFAULT>
__global__
void screen_kernel(
```

`U == 0` designates the original implementation, which remains available as the baseline.

After the declaration of `m`, add:

```cpp
    extern __shared__ int offsets[];

    int last_full_phase = 0;

    if constexpr (UNIT && U != 0) {
        // (m - 1) * P <= last, hence this multiplication
        // cannot overflow on a supported plan.
        const Q last_base = (Q)(m - 1) * P;

        last_full_phase =
            (int)((last - last_base) >> KF_SHIFT);

        if constexpr (TABLE) {
            for (int j = t; j < m; j += T) {
                offsets[j] =
                    (int)(((Q)j * P + KF_HALF) >> KF_SHIFT);
            }
        }
    }
```

The existing `__syncthreads()` at line 250 makes the offsets available to every warp.

It is important that this code be after the uniform `plan.end <= 0` early return.

## 3.3. Replace the current event loop

Replace lines 258–284:

```cpp
    for (int i = t; i < plan.end; i += T) {
        Q q = phase_position<UNIT>(i, step) + KF_HALF;

        Acc a0, a1;
        a0.init();
        a1.init();

        // ...
    }
```

through the end of its current event accumulation, with:

```cpp
    for (int i = t; i < plan.end; i += T) {
        Acc a0, a1;

        a0.init();
        a1.init();

        if constexpr (UNIT && U != 0) {
            const int ne =
                m - 1 + (int)(i <= last_full_phase);

            accumulate_unit<U, TABLE, POLICY>(
                packed, offsets, i, ne, P, a0, a1);
        } else {
            // Original implementation, including all non-unit steps.
            Q q = phase_position<UNIT>(i, step) + KF_HALF;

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

        // Existing code continues unchanged from here.
```

Remove the original duplicate `int ns` declaration when applying the replacement.

In particular, leave this part unchanged:

```cpp
        float n = a0.n + a1.n;
        float d = a0.d + a1.d;
        float a = a0.a + a1.a;

        Bounds b = make_bounds(n, d, a, m);

        high.add(b.lo, b.hi, i);
        low.add(-b.hi, -b.lo, i);
```

### Why the modified accumulation is safe

For every supported unit-step input:

- Event indices are identical to the original.
- Event termination is identical.
- Even-numbered events enter `a0` in the original order.
- Odd-numbered events enter `a1` in the original order.
- The final accumulator reductions are unchanged.
- Weight-counting is unchanged.
- The candidate bounds are unchanged.

It should therefore produce the same per-phase screen values as the current implementation, not just the same final refined extrema.

The `TABLE` version also avoids any dependence on a lower-precision approximation of `P`.

## 3.4. Replace `launch_batch` with an autotunable version

Replace the existing function at lines 665–703 with:

```cpp
template<int T,
         int U = 0,
         bool TABLE = false,
         int POLICY = LOAD_DEFAULT>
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
    int max_m,
    int carveout)
{
    if (step == KF_ONE) {
        const size_t shmem =
            TABLE ? (size_t)max_m * sizeof(int) : 0;

        // -1 leaves the kernel's existing/default preference alone.
        // For production, set this once during context setup rather
        // than repeatedly on every batch.
        if (carveout >= 0) {
            CF_CUDA(cudaFuncSetAttribute(
                screen_kernel<T, true, U, TABLE, POLICY>,
                cudaFuncAttributePreferredSharedMemoryCarveout,
                carveout));
        }

        screen_kernel<T, true, U, TABLE, POLICY>
            <<<np, T, shmem>>>(
                packed, plans, last, step,
                min_ses, lists, dense);
    } else {
        screen_kernel<T, false>
            <<<np, T>>>(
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
```

The dynamic shared-memory allocation is per batch. It must cover the **largest** `m` of any active period in that batch, not the median.

Now add a variant dispatcher:

```cpp
template<int T, typename... Args>
static int launch_variant(int mode, Args... args)
{
    switch (mode) {
    case 0:
        return launch_batch<T, 0, false, LOAD_DEFAULT>(args...);

    case 1:
        return launch_batch<T, 2, false, LOAD_DEFAULT>(args...);

    case 2:
        return launch_batch<T, 4, false, LOAD_DEFAULT>(args...);

    case 3:
        return launch_batch<T, 8, false, LOAD_DEFAULT>(args...);

    case 4:
        return launch_batch<T, 2, true, LOAD_DEFAULT>(args...);

    case 5:
        return launch_batch<T, 4, true, LOAD_DEFAULT>(args...);

    case 6:
        return launch_batch<T, 8, true, LOAD_DEFAULT>(args...);

    case 7:
        return launch_batch<T, 4, false, LOAD_LDG>(args...);

    case 8:
        return launch_batch<T, 4, false, LOAD_CG>(args...);

    case 9:
        return launch_batch<T, 4, false, LOAD_CS>(args...);

    case 10:
        return launch_batch<T, 4, true, LOAD_LDG>(args...);

    case 11:
        return launch_batch<T, 4, true, LOAD_CG>(args...);

    case 12:
        return launch_batch<T, 4, true, LOAD_CS>(args...);

    default:
        return -1;
    }
}
```

This generates a reasonable number of kernel variants without compiling the full Cartesian product of every imaginable parameter.

## 3.5. Host-side experimental dispatch

Add:

```cpp
#include <cstdlib>
```

and, in the namespace:

```cpp
static int env_int(const char *name, int fallback)
{
    const char *s = std::getenv(name);
    return s && *s ? std::atoi(s) : fallback;
}
```

At the beginning of `run`, or before the timing events:

```cpp
    const int tune_mode = env_int("CF_MODE", 0);
    const int force_t = env_int("CF_T", 0);
    const int carveout = env_int("CF_CARVE", -1);

    const int requested_batch =
        env_int("CF_BATCH", BATCH);

    const int actual_batch =
        std::max(1, std::min(BATCH, requested_batch));
```

Replace the batching loop at lines 855–878 with:

```cpp
    for (int base = 0; base < n_periods;) {
        int nb = std::min(
            actual_batch, (int)n_periods - base);

        const int representative = hp[base + nb / 2].end;

        int max_m = 0;

        for (int j = 0; j < nb; ++j) {
            const Plan &pl = hp[base + j];

            if (pl.end > 0) {
                const int m = pl.signed_m < 0
                            ? -pl.signed_m : pl.signed_m;

                max_m = std::max(max_m, m);
            }
        }

        int threads = force_t;

        if (threads == 0) {
            // Preserve the old policy for baseline comparisons.
            threads =
                representative > 0 && representative <= 512
                ? 128 : 256;
        }

        int status;

        #define CF_LAUNCH(TT)                                         \
            launch_variant<TT>(                                      \
                tune_mode,                                           \
                dh.p, df.p, dp.p + base, nb,                          \
                last, step, min_ses,                                 \
                dc.p, dense.p, dout.p + base,                         \
                max_m, carveout)

        switch (threads) {
        case 64:
            status = CF_LAUNCH(64);
            break;

        case 128:
            status = CF_LAUNCH(128);
            break;

        case 256:
            status = CF_LAUNCH(256);
            break;

        default:
            status = -1;
            break;
        }

        #undef CF_LAUNCH

        if (status != 0)
            return -1;

        base += nb;
    }
```

The existing `dense.allocate(capacity * 256)` is sufficient for these variants, and the existing `INT_MAX - 256` phase limit remains safe.

For the final production implementation, precompute the batch descriptors, including `max_m`, outside the timed section. The above version is intended to minimize the amount of code you need to change for the first experiment.

The baseline can then be selected with:

```bash
CF_MODE=0 CF_T=0 CF_BATCH=65536
```

My first two experimental configurations would be:

```bash
CF_MODE=2 CF_T=128 CF_BATCH=65536
```

and:

```bash
CF_MODE=5 CF_T=128 CF_BATCH=32768 CF_CARVE=50
```

Do not assume either is the eventual winner.

---

# 4. Evaluation of the individual optimization options

## 4.1. Block size and separate short/long period kernels

The present policy is:

```cpp
if (representative <= 512)
    T = 128;
else
    T = 256;
```

where `representative` is one plan in the middle of a batch containing up to 65,536 periods.

This is too coarse for final tuning.

Two quantities matter:

- `end`: number of active phases, determining the number of stripes and CTA utilization.
- `m`: maximum events per phase, determining how much loop work amortizes the per-phase operations.

For unit step they are strongly related, except near the `min_ses` cutoff.

My initial dispatch candidates:

| Active phases | Approx. events/phase at n=214k | Block sizes to test | Unroll to test |
|---:|---:|---|---|
| 1–127 | 1,685+ ordinarily | 64, 128 | 4, 8 |
| 128–255 | 840–1,672 | 64, 128, 256 | 4, 8 |
| 256–511 | 419–836 | 128, 256 | 2, 4, 8 |
| 512–1,023 | 210–418 | 128, 256 | 2, 4, 8 |
| 1,024–4,095 | 53–209 | 128, 256 | 2, 4 |
| 4,096–16,383 | 14–52 | 128, 256 | 2, 4 |
| 16,384+ | 1–14 | 128, 256 | 2, specialized |

These are tuning divisions, not a recommendation to maintain seven different production kernels.

I would expect the eventual policy to be closer to three classes:

```text
Short:   m >= 256
Medium:  32 <= m < 256
Long:    m < 32
```

with a separate small-`end` block-size override.

### Why smaller blocks can help short periods

Suppose `end == 270`.

- T=256 gives one full stripe and a stripe with 14 active threads.
- T=128 gives two full stripes and one with 14 active threads.
- T=64 gives four full stripes and one with 14 active threads.

Ignoring warp granularity, the stripe-slot utilization is:

| T | Useful phases / allocated stripe slots |
|---:|---:|
| 64 | 270/320 = 84% |
| 128 | 270/384 = 70% |
| 256 | 270/512 = 53% |

Actual execution is better than those numbers suggest because fully inactive warps skip work, but the disparity still affects synchronization, scheduling, and the final partially active CTA.

Conversely, smaller T increases the number of phase stripes and can increase dense-refinement work because a thread owns more phases.

**Measure combined screen and refinement time when selecting T.**

I would not try T=512 in the first sweep. It would require increasing the dense allocation and changing the phase-index safety check, and it is unlikely to offer enough benefit to justify that initially.

## 4.2. L1/shared carveout

For the existing screening kernel:

```cpp
__shared__ int shared_hi;
__shared__ int shared_neg_lo;
__shared__ int shared_zero;
__shared__ int shared_count;
__shared__ int shared_ids[6];
```

there is no justification for requesting 100 KiB of shared memory.

On GA102, the unified L1/shared resource is 128 KiB, with supported shared-memory configurations selected by the driver.

Test:

```text
CF_CARVE=-1   default
CF_CARVE=0    prefer maximum L1
CF_CARVE=25   prefer modest shared allocation
CF_CARVE=50   prefer larger shared allocation
CF_CARVE=100  maximum shared preference
```

The attribute is a **preference**, not a guarantee of the exact partition. The driver must still use a configuration capable of running the kernel.

For the original screen, I expect default or maximum L1 to perform best.

For the offset-table screen, the answer may be different. For example, with T=128 and a 4.2 KiB table, 10 resident CTAs require approximately 42 KiB of explicit table storage, plus allocation overhead. A larger shared partition could therefore be necessary to maintain occupancy.

That is why I would treat the carveout and table selection as a joint experiment.

Also, the dense refinement kernel has `24*T` bytes of shared `Extrema` storage, approximately 6 KiB at T=256. Do not globally force the same carveout policy onto all three kernels without testing.

## 4.3. Cache hints

The other assistant's suggestion conflates several different behaviors.

| CUDA operation | Typical PTX behavior | Relevance |
|---|---|---|
| `*p` | Normal global load, compiler-selected policy | Baseline |
| `__ldg(p)` | Read-only/non-coherent global load | May already be inferred |
| `__ldcg(p)` | Cache globally, bypass normal L1 data caching | Useful diagnostic and possible optimization |
| `__ldcs(p)` | Streaming/evict-first policy | Potentially harmful to cross-period reuse |
| `__ldca(p)` | Cache at all applicable levels | Often similar to normal load |

Important distinctions:

- `.nc` does **not** mean “no cache.” It indicates the non-coherent read-only path.
- `.cs` is not equivalent to `.cg`.
- The packed input is immutable during the kernel, making read-only loads appropriate.
- `const __restrict__` already gives the compiler considerable information.

On Ampere, these alternatives may not produce dramatically different SASS. Inspect the generated machine code before interpreting the timings.

My expectations:

| Policy | Expected relative result |
|---|---|
| Default | Baseline |
| `__ldg` | Usually within a few percent; possibly identical |
| `__ldcg` | Approximately −10% to +10% |
| `__ldcs` | More likely neutral or slower |

If `__ldcg` wins significantly, that tells you the L1 fill traffic or replacement behavior was expensive relative to the useful L1 reuse.

If the default wins, the resident CTAs are probably obtaining valuable L1 locality, or at least the default path is better scheduled.

I would not introduce explicit L2 persistence windows initially. The working set already fits comfortably, and the API adds complexity. Revisit only if the profiler's L2 miss rate is surprisingly high.

## 4.4. Unrolling and independent accumulators

The present `a0`, `a1` split is sensible. Keep it initially.

There are two different optimizations:

1. Increasing independent outstanding loads.
2. Increasing independent floating-point accumulator chains.

They should be tested separately.

### First experiment: more independent loads

The patch above loads U=2, 4, or 8 packed samples before consuming them.

This can help conceal L2 latency without increasing accumulator state nearly as much as adding four or eight `Acc` structures.

I would expect:

- U=4 to be the strongest general candidate.
- U=8 to be attractive on long event chains when register pressure permits.
- U=2 to remain competitive at small `m`.

Inspect whether the compiled SASS actually places independent `LDG` instructions before their dependent half conversions. C++ source order is not a guarantee of instruction scheduling.

### Second experiment: four accumulator streams

Only after measuring the first experiment would I consider:

```cpp
Acc a0, a1, a2, a3;
```

with a balanced reduction:

```cpp
float n = (a0.n + a1.n) + (a2.n + a3.n);
float d = (a0.d + a1.d) + (a2.d + a3.d);
float a = (a0.a + a1.a) + (a2.a + a3.a);
```

This changes the screening results numerically, although it should reduce the conventional worst-case accumulation-depth bound. It also adds eight nominal scalar registers relative to two `Acc` structures, before compiler effects.

I would verify the certification argument against the revised summation tree before accepting this variant. Passing the CPU comparison test is necessary but not a replacement for that argument.

The exact FP64 loop must **not** be altered to use independent partial sums. Its sequential order is part of your CPU-equivalence contract.

## 4.5. FP16 versus 16-bit fixed-point packing

There is no input bandwidth advantage to fixed-point packing over your present `__half2`.

However, fixed-point has a potentially interesting arithmetic advantage.

For example:

```text
int16  corr
uint16 norm2
```

could be accumulated exactly into 32-bit integers over at most 4,096 events:

\[
4096 \times 32768 = 134217728
\]

and:

\[
4096 \times 65535 = 268431360.
\]

Those are safely representable.

Potential benefits:

- Exact integer sums of quantized inputs.
- No FP16-to-FP32 conversions.
- No FP32 accumulation error.
- Potential removal of `a += fabsf(x.x)` if a new absolute quantization bound replaces it.
- Conversion to floating point only at the phase's end.

Potential disadvantages:

- More integer-pipeline pressure on GA102.
- Bit extraction and sign extension.
- A substantially worse representation of values small relative to the global largest input.
- More ambiguous candidates.
- More expensive FP64 refinement.
- A new proof for the screening intervals.

Consider a signed fixed-point quantizer scaled to use approximately 32,767 levels relative to the largest correlation. Its maximum absolute quantization error is roughly:

\[
1.53\times10^{-5} \times \max |x|.
\]

For a value of only 1% of that maximum, this is approximately 0.153% relative error, versus FP16's usual approximately 0.049% maximum relative rounding error for normal half values.

That matters for SES data with large outliers or strongly varying weights.

The other concern is that your original code deliberately prevents positive `norm2` values from becoming zero during quantization:

```cpp
if (norm2[i] > 0.0f)
    y = std::max(y, 0x1p-24f);
```

Any fixed-point design must preserve the positive-weight indicator exactly and account for the resulting quantization error.

**Recommendation:** retain FP16 for the production optimization. Treat integer packing as a separate research branch, and benchmark its total screen-plus-refinement cost. I would not spend the first rental session developing that proof.

## 4.6. Period batching and sorting

Your present batch size has a useful property:

```cpp
BATCH = 65536;
```

This provides about 799 screen CTAs per SM across the entire launch, which is ample.

However, the sparse kernel has only:

\[
65536/32=2048
\]

warps total, approximately 25 warps per SM assuming uniform distribution, and fewer useful threads for skipped or dense periods.

At BATCH=8192, there are only about three sparse warps per SM on average. That can significantly hurt refinement latency hiding.

I would start with:

```text
16,384
32,768
65,536
```

and only test smaller batches to diagnose effects.

The dense scratch allocation at 65,536 periods is:

\[
65536 \times 256 \times 8 =
134217728\ {\rm bytes}.
\]

That's 128 MiB. It is a **capacity allocation**, not 128 MiB of mandatory traffic per batch. The current screen only writes dense records for genuinely dense periods.

Do not optimize based on that allocation size alone.

### Sorting

The grid is already sorted, which is appropriate.

I would preserve the monotonic order and split batches at important kernel-class transitions, rather than selecting the class using the midpoint of an arbitrary 65,536-period interval.

For example:

```cpp
static int period_class(const Plan &p)
{
    if (p.end <= 0)
        return 0;

    int m = p.signed_m < 0
          ? -p.signed_m : p.signed_m;

    if (p.end < 128)
        return 1;

    if (m >= 256)
        return 2;

    if (m >= 32)
        return 3;

    return 4;
}
```

Then find contiguous runs of the same class and divide each into batches of up to 65,536.

Avoid creating very small batches at every change in `m`. The resulting sparse-refinement underutilization and kernel launch overhead could outweigh the benefits.

For an unsorted input grid, retain the existing generic dispatch unless you explicitly implement a plan permutation and inverse output permutation.

---

# 5. Long-period specialization: optimize `make_bounds`

This is the second investigation I would undertake after the counted/event-table kernels.

The current `make_bounds` performs:

```cpp
float r = __fdiv_rn(1.0f, __fsqrt_rn(d));
```

followed by a number of explicit rounded operations.

This is a deliberate numerical design, but the relative cost increases sharply at long periods.

Suppose the event loop costs 14 scalar instructions/event and the phase-level score, bounds, validity, and selection machinery costs 50 instructions/phase. Those are illustrative numbers:

| `m` | Event work | Phase work | Phase fraction |
|---:|---:|---:|---:|
| 1,000 | 14,000 | 50 | 0.4% |
| 100 | 1,400 | 50 | 3.4% |
| 20 | 280 | 50 | 15% |
| 5 | 70 | 50 | 42% |
| 3 | 42 | 50 | 54% |

This is why an optimization that wins at P=200 may make little difference at P=50,000.

### First long-period optimization: specialize small event counts

For periods with very small `m`, instantiate kernels for a few common values, such as 3, 4, 5, 6, 8.

The inner event loop can then be fully unrolled with:

- Compile-time event count.
- One conditional final event.
- Precomputed offsets.
- No variable-length pair loop.

Preserve the even/odd accumulator order.

I would only implement specialized event counts that account for substantial measured GPU time. Generating a large family of rarely used kernels increases code size and testing complexity.

### Second long-period optimization: a faster reciprocal square root with a widened certificate

I would not simply replace the existing calculation with:

```cpp
float r = rsqrtf(d);
```

and leave the rest of the interval code untouched.

A safer route is to prove that a modified interval **contains the current certified interval**. This avoids having to rederive the original half-quantization certification from scratch.

One candidate for investigation is:

```cpp
float r = rsqrtf(d);

// Deliberately increase b by 1/256.
float b = (float)m * 0x1.01p-24f;

float t = __fmul_rn(__fmul_rn(b, r), r);

if (!(t < 0.125f))
    return Bounds{-FLT_MAX, FLT_MAX};

float w = __fmul_rn(n, r);

float ex = __fadd_rn(
    __fmul_rn(0.00086f, a), b);

float ed = __fadd_rn(
    0.00049f, __fmul_rn(0.625f, t));

float radius = __fadd_rn(
    __fmul_rn(ex, r),
    __fmul_rn(ed, fabsf(w)));

return Bounds{
    __fsub_rd(w, radius),
    __fadd_ru(w, radius)
};
```

The reason for increasing all three sources of radius is that the approximation affects the center, the numerator-error component, and the denominator-error component.

A sufficient numerical verification strategy is:

1. Establish a relative discrepancy bound between `rsqrtf(d)` and the original two-operation calculation, for example \(2^{-20}\).
2. Establish that the increased `b` makes the new `t` no smaller than the original `t`, including floating-point rounding. This also preserves the original wide-interval fallback.
3. Bound the displacement in `w` by approximately \(1.2\times10^{-6}|w_{\rm old}|\) under that discrepancy assumption.
4. Verify that the widened radius covers that displacement and the small rounding differences in radius construction.

The increased `0.00049f` coefficient alone supplies roughly \(10^{-5}|w|\) of additional radius; the other increases provide additional slack.

For this particular implementation, the positive screened denominator is in a limited, normal FP32 range:

\[
2^{-24} \leq d \leq 2^{27}.
\]

There are approximately 428 million positive FP32 numbers in that range. A one-time exhaustive GPU test of the reciprocal-square-root discrepancy is practical. It should use the actual compiled functions and flags.

**I would keep this variant disabled until the interval-containment argument has been independently checked.** The main patch in Section 3 does not need this additional assumption.

I would also measure the change in sparse and dense candidate counts. A faster interval that increases refinement substantially is not necessarily an improvement.

---

# 6. When register tiling and shared-memory staging actually make sense

## 6.1. The proposed two 48 KiB buffers

I would reject this as proposed.

A 48 KiB buffer holds only:

\[
49152 / 4 = 12288
\]

packed samples.

Processing the full array requires approximately 18 such tiles.

Two buffers consume 96 KiB of shared memory, leaving room for only one such CTA per SM on GA102.

For a 256-thread CTA, that gives:

\[
8 / 48 = 16.7\%
\]

maximum warp occupancy.

For 128 threads, it gives 8.3%.

If the CTA still processes only one period, the tile sequence becomes:

```text
global → shared → registers → consume once
```

instead of:

```text
global → registers → consume once
```

The asynchronous copy may hide some latency, but does not create reuse. The extra data movement, synchronization, and occupancy loss make this a poor trade.

**Your assessment of this proposal is correct.**

## 6.2. A shared-memory design that genuinely reuses packed samples

There is, however, a more interesting version for short periods.

Suppose:

```text
P approximately 128–256 samples
G = 4 periods per CTA
W = 128 threads per period
CTA size = 512 threads
```

Each group of 128 threads processes one period. For periods up to 256 active phases, each thread owns at most two phases.

The CTA cooperatively loads a small time-domain tile of the packed array:

```text
Tile payload:       2,048 samples = 8 KiB
Halo:                 256 samples = 1 KiB
Double buffering:                   18 KiB
```

Each period group processes the events whose rounded phase-zero offsets fall within the payload tile.

For period group `g`:

```cpp
base = offset_g[j];
sample = tile[base - tile_start + i];
```

The halo ensures that phases crossing the tile boundary can be read without loading the next tile prematurely.

Event validity must still use the exact unrounded positional test.

With four period groups, each packed global sample can serve approximately four periods, apart from halo and boundary overhead.

The important design choice is that **phase accumulators should normally remain in registers**, not shared memory.

For two phases per thread and the existing double-accumulator design:

```text
2 phases × 2 Acc × 4 scalars = 16 scalar registers
```

for the accumulators alone.

This is potentially manageable. Once the time-domain tiles are finished, each period group performs its own candidate reductions and writes the existing candidate representation.

Sketch:

```cpp
for (each time-domain tile) {
    // All 512 threads cooperate, using aligned vector copies.
    async_load_tile_and_halo();

    wait_for_tile();
    __syncthreads();

    // Each period group consumes the same shared input tile.
    for (each event of my period in this tile) {
        update_my_register_accumulators();
    }

    __syncthreads();
}
```

For an actual `cp.async` implementation, align the tile payload to 16-byte transfers and explicitly handle the final partially valid tile.

No group can return early before CTA-wide barriers; inactive periods must instead participate in the synchronization without updating accumulators.

### Why this is still speculative

This design replaces some L2 traffic with:

- Shared-memory instructions.
- Additional offset bookkeeping.
- CTA-wide barriers.
- Less flexible scheduling.
- Larger per-thread state.

The effective reduction in traffic to L2 will be much smaller than fourfold if the existing kernel already achieves good L1 reuse.

It also cannot reduce the actual accumulation arithmetic by a factor of four.

A reasonable experimental space would be:

| Parameter | Values |
|---|---|
| Periods/CTA | 2, 4 |
| Threads/period | 64, 128 |
| Payload samples | 2,048, 4,096 |
| Buffers | 1, 2 |
| Maximum active phases | 128, 256 |

I would only implement this after establishing that short-period screening is actually L2/long-scoreboard limited.

If the profile indicates instruction issue or conversion throughput is the dominant limit, this approach is unlikely to pay off.

## 6.3. A register-reuse opportunity across nearby periods

For two nearby unit-step periods `P0` and `P1`, define:

```cpp
k0 = round(j * P0);
k1 = round(j * P1);
```

When the spacing is sufficiently small, many events will have:

```cpp
k0 == k1
```

or:

```cpp
k1 == k0 + 1;
```

A paired-period CTA could exploit this by sharing a converted sample between the two period accumulators, or by exchanging neighboring values using warp shuffles when the offset differs by one.

This is genuine register-level data reuse.

However, it requires:

- Additional per-period accumulators.
- An exact test of the offsets.
- Handling warp-boundary values.
- Handling different period lengths and terminal-event conditions.
- Separate candidate reductions.

Before even writing that kernel, I would collect a host-side histogram for adjacent actual trial periods:

```text
fraction of common events with delta_offset == 0
fraction with delta_offset == 1
fraction with delta_offset > 1
```

If most events have substantially different offsets, abandon it.

The shared event-offset table is a much simpler first application of the same underlying observation.

---

# 7. Multi-stream overlap and block-to-array affinity

## 7.1. Block-to-array affinity

You are already doing the important part correctly.

In the current screen launch:

```cpp
screen_kernel<<<np, T>>>(packed, ...);
```

every CTA reads the same packed array.

All 82 SMs are therefore working on the same L2-resident input array.

CUDA does not provide a conventional mechanism to pin arbitrary independent CTAs to individual SMs, and I would not introduce a persistent-CTA scheduler merely to approximate this.

Sorted nearby periods are enough for the first implementation.

## 7.2. Concurrent durations

Each packed array is approximately 0.816 MiB.

| Concurrent packed arrays | Packed working set |
|---:|---:|
| 1 | 0.82 MiB |
| 2 | 1.63 MiB |
| 4 | 3.27 MiB |
| 7 | 5.71 MiB |
| 14 | 11.43 MiB |

Two packed arrays could fit comfortably in L2. Two packed **and original** array pairs would occupy approximately 4.90 MiB, leaving much less headroom for the other traffic.

But capacity is not the only constraint. Concurrent kernels also compete for:

- L1 locality.
- L2 bandwidth.
- Register and CTA residency.
- SM issue capacity.
- Refinement resources.

Your screen launches are already big enough to saturate the GPU. Running another screen kernel concurrently cannot create additional SMs.

I would use:

```text
One compute stream for screening.
One transfer/preparation stream.
Possibly another stream for sparse refinement experiments.
```

The most sensible pipeline is:

```text
CPU:  prepare duration B      prepare duration C
GPU:  screen/refine A         screen/refine B
DMA:       upload B                upload C
```

using:

- Persistent device buffers.
- Pinned host staging buffers.
- `cudaMemcpyAsync`.
- Stream-specific events.
- One or two independent duration buffer sets.
- A fixed context rather than repeated initialization.

Respect any dependency between search passes; overlapping independent stars or independently prepared durations is different from overlapping dependent iterations of one search.

## 7.3. The current implementation has avoidable allocation overhead

Every call to `run` allocates:

```cpp
df
dh
dp
dout
dc
dense
```

and then destroys those allocations.

For 14 durations and three passes, that is 42 rounds of buffer allocation and destruction per star, including the 128 MiB dense scratch allocation.

I would eventually introduce an explicit reusable context:

```cpp
struct FoldWorkspace {
    DeviceBuffer<float2> original;
    DeviceBuffer<__half2> packed;
    DeviceBuffer<Plan> plans;
    DeviceBuffer<Output> output;
    DeviceBuffer<Candidates> candidates;
    DeviceBuffer<int2> dense;

    int n_capacity;
    int period_capacity;
    int batch_capacity;

    cudaStream_t stream;
    cudaEvent_t start;
    cudaEvent_t stop;
};
```

Allocate or grow it only when capacity is insufficient.

If the same trial-period grid is reused between passes, also cache the host and device plans when all plan-defining parameters are unchanged.

This will not necessarily improve the reported `kernel_ms`, because most allocations and transfers currently occur outside the timed interval. It can improve the number that matters for the rental: **stars completed per hour**.

## 7.4. Two searches in different processes

Your A4000 experiment gives an aggregate throughput of:

\[
2/3.8 = 0.526
\]

times single-process throughput.

That is a severe regression, not just two searches sharing the device equally.

Separate CUDA contexts, scheduling, working-set interference, and resource contention are all plausible contributors. The result does not prove that an explicitly pipelined, single-process implementation will behave the same way.

Nevertheless, I would start production with **one GPU-owning process, one active screen at a time**, and use the 24 CPU cores to maintain a queue of ready work.

---

# 8. Profiling the rented 3090

I would make the first few minutes of the rental session diagnostic rather than immediately running a large sweep.

## 8.1. Build for the actual architecture

Use:

```bash
mkdir -p build

gcc -O3 -march=native -fopenmp \
    -c src/kfold.c -o build/kfold.o

gcc -O3 -march=native \
    -c src/whiten.c -o build/whiten.o

nvcc -O3 -std=c++17 -arch=sm_86 \
    -lineinfo \
    -Xptxas=-v \
    -Xcompiler -fopenmp \
    -c src/kfold_cuda_screen.cu \
    -o build/kfold_cuda_screen.o \
    2>&1 | tee build/screen_ptxas.log
```

Compile the screen object once and link it into the checker and search tool rather than compiling every screen specialization twice.

For example:

```bash
nvcc -O3 -std=c++17 -arch=sm_86 \
    -Xcompiler -fopenmp \
    tools/fold_gpu_check.cu \
    src/kfold_cuda.cu \
    build/kfold_cuda_screen.o \
    build/kfold.o \
    -o build/fold_gpu_check -lgomp
```

and:

```bash
nvcc -O3 -std=c++17 -arch=sm_86 \
    -Xcompiler -fopenmp \
    tools/kr_search.cu \
    src/kfold_cuda.cu \
    build/kfold_cuda_screen.o \
    build/kfold.o build/whiten.o \
    -o build/kr_search -lgomp -lfftw3
```

Do not use:

```text
--use_fast_math
--ftz=true
```

Also avoid CPU fast-math settings in the reference build.

Inspect the SASS:

```bash
cuobjdump --dump-sass build/kfold_cuda_screen.o \
    > build/screen.sass
```

Look for:

- Registers per specialization.
- Spill loads/stores.
- Local-memory accesses in the event loop.
- Number of `LDG` operations between dependency waits.
- Integer addition/shift instructions.
- Half conversion instructions.
- Changes in load encodings between cache policies.
- Retained loop-control instructions after unrolling.

I would immediately deprioritize a variant that spills accumulator or load-tile state.

## 8.2. Record operating conditions

```bash
nvidia-smi \
  --query-gpu=name,uuid,pstate,clocks.sm,clocks.mem,power.draw,power.limit,temperature.gpu,utilization.gpu \
  --format=csv
```

During tuning:

```bash
nvidia-smi \
  --query-gpu=timestamp,clocks.sm,clocks.mem,power.draw,power.limit,temperature.gpu,utilization.gpu \
  --format=csv -l 1 > build/gpu_monitor.csv &
MONITOR_PID=$!
```

Rental 3090s can differ materially in power limits, cooling, and sustained clock. Warm the GPU before comparing timings and interleave baseline measurements so that gradual thermal changes cannot masquerade as optimizations.

## 8.3. Separate timings for the three stages

Your current event interval measures the entire sequence, which is appropriate for production comparison but insufficient for diagnosis.

For the benchmark harness, place four events around each batch:

```cpp
cudaEventRecord(e0, stream);

screen_kernel<<<...>>>(...);

cudaEventRecord(e1, stream);

refine_sparse_kernel<<<...>>>(...);

cudaEventRecord(e2, stream);

refine_dense_kernel<<<...>>>(...);

cudaEventRecord(e3, stream);
```

After the workload completes:

```cpp
cudaEventElapsedTime(&screen_ms, e0, e1);
cudaEventElapsedTime(&sparse_ms, e1, e2);
cudaEventElapsedTime(&dense_ms, e2, e3);
```

Use a pool of event records and retrieve the timings after the final synchronization. Do not synchronize the GPU between every stage merely to collect timing.

Also record, using separate diagnostic runs:

```text
number of periods
number of active periods
number of active phases
number of screened events
number of sparse periods
number of dense periods
sum of sparse candidate counts
number of ambiguous (-2) stripes
number of exact phases evaluated
```

The exact screened event count is obtainable cheaply on the host for unit steps.

```cpp
static uint64_t counted_events(const Plan &p, Q last)
{
    if (p.end <= 0)
        return 0;

    const int m = p.signed_m < 0
                ? -p.signed_m : p.signed_m;

    Q rem = last - (Q)(m - 1) * p.P;

    int extra = (int)(rem >> KF_SHIFT) + 1;
    extra = std::min(extra, p.end);

    return (uint64_t)(m - 1) * p.end + extra;
}
```

This gives you accurate `Gevents/s`, not just periods/s.

## 8.4. Nsight Compute

If performance-counter permissions are available:

```bash
ncu \
  --kernel-name 'regex:.*screen_kernel.*' \
  --launch-skip 2 \
  --launch-count 1 \
  --section SpeedOfLight \
  --section SchedulerStats \
  --section WarpStateStats \
  --section Occupancy \
  --section MemoryWorkloadAnalysis \
  --cache-control none \
  ./build/kr_search tests/data/k7_stitch
```

Profile a representative short-period batch and a representative long-period batch separately. One arbitrary batch is not representative of the whole search.

Set `KR_PASSES=1` for profiling.

Useful raw counters, depending on the installed Nsight Compute version:

```text
gpu__time_duration.sum

sm__warps_active.avg.pct_of_peak_sustained_active
smsp__issue_active.avg.pct_of_peak_sustained_active
smsp__warps_eligible.avg.per_cycle_active
smsp__inst_executed.sum

smsp__warp_issue_stalled_long_scoreboard_per_warp_active.pct
smsp__warp_issue_stalled_short_scoreboard_per_warp_active.pct
smsp__warp_issue_stalled_barrier_per_warp_active.pct

l1tex__t_sectors_pipe_lsu_mem_global_op_ld.sum
l1tex__t_sector_hit_rate.pct

lts__t_sectors_srcunit_tex_op_read.sum
lts__t_sector_hit_rate.pct

dram__bytes_read.sum
dram__bytes_write.sum
```

Use `ncu --query-metrics` to resolve version-specific names.

Compute:

```text
Logical packed bandwidth = 4 × screened_events / screen_seconds

L2 read bandwidth ≈ 32 × L2 read sectors / screen_seconds

DRAM read bandwidth = DRAM read bytes / screen_seconds

Instructions/event ≈ 32 × executed warp instructions / screened_events
```

The last quantity is a scalar-equivalent issue cost, not a count of useful active-lane instructions.

Nsight's replay and cache handling can perturb normal execution. Use normal CUDA-event timings for final ranking.

### What would change my recommendations?

| Observed profile | Interpretation | Next action |
|---|---|---|
| High L2 hit, high long-scoreboard stalls, low eligible warps | Cached-load latency limitation | U=4/8, improve occupancy and independent addressing |
| High L2 throughput relative to measured sustainable level | L2 bandwidth limitation | Investigate shared cross-period reuse |
| High issue utilization, modest memory stalls | Instruction throughput limitation | Offset table, fewer integer operations, fewer conversions |
| Low active occupancy and spills | Register pressure | Reduce U, test smaller CTA, simplify live state |
| High short-scoreboard stalls in table variant | Shared dependency cost | Prefer direct counted loop |
| High L1 hit rate; `.cg` regresses | Useful inter-CTA L1 locality | Keep normal caching |
| Long-period score calculation dominates | Per-phase arithmetic | Small-m specialization, certified faster bounds |
| Sparse refinement >15–20% | Refinement is worth optimizing | Batch size, candidate distributions, sparse-event prefetching |
| Dense refinement substantial | Certificate width or candidate representation problem | Analyze ambiguous stripes before further screen tuning |

On some rented machines, Nsight Compute counter access is disabled. If that happens, do not spend the whole rental trying to obtain it. The CUDA-event stage breakdown, achieved event rates, ptxas resource counts, and variant timings are still sufficient for a useful autotune.

---

# 9. Correctness: strengthen the current checker before tuning

There is a significant issue in the supplied `tools/fold_gpu_check.cu`.

The comment describes a certified check, but the actual check at lines 69–78:

- Checks maximum lag only.
- Does not request minimum lag.
- Allows a relative MES tolerance of \(10^{-6}\).
- Does not establish bitwise equality with CPU results.
- Runs the explicit tie cases against the Kahan implementation, not the certified implementation.

That is insufficient for your stated production contract.

## 9.1. Replace the certified check with a strict one

Add:

```cpp
#include <string.h>
```

Then replace the certified-screen block with something equivalent to:

```cpp
{
    double ms4 = 0.0;
    int bad4 = 0;

    float *mx4 = (float *)malloc((size_t)np * sizeof(float));
    float *mn4 = (float *)malloc((size_t)np * sizeof(float));

    kf_q *lx4 = (kf_q *)malloc((size_t)np * sizeof(kf_q));
    kf_q *ln4 = (kf_q *)malloc((size_t)np * sizeof(kf_q));

    kf_q *ln_cpu =
        (kf_q *)malloc((size_t)np * sizeof(kf_q));

    if (kf_fold_periods(
            c, w, n, pq, np, step, 3,
            mx, lx, mn, ln_cpu,
            NULL, NULL, NULL, NULL)) {
        puts("CPU reference failed");
        return 2;
    }

    if (kfg_fold_periods_screen(
            c, w, n, pq, np, step, 3,
            mx4, lx4, mn4, ln4,
            NULL, NULL, NULL, NULL, &ms4)) {
        puts("certified GPU screen failed");
        return 2;
    }

    for (int32_t p = 0; p < np; ++p) {
        bool mismatch =
            memcmp(&mx4[p], &mx[p], sizeof(float)) != 0 ||
            memcmp(&mn4[p], &mn[p], sizeof(float)) != 0 ||
            lx4[p] != lx[p] ||
            ln4[p] != ln_cpu[p];

        if (mismatch) {
            if (bad4 < 10) {
                fprintf(stderr,
                    "Mismatch p=%d P=%.12g "
                    "max CPU=%a GPU=%a "
                    "min CPU=%a GPU=%a "
                    "maxlag CPU=%lld GPU=%lld "
                    "minlag CPU=%lld GPU=%lld\n",
                    p, kf_from_q(pq[p]),
                    (double)mx[p], (double)mx4[p],
                    (double)mn[p], (double)mn4[p],
                    (long long)lx[p],
                    (long long)lx4[p],
                    (long long)ln_cpu[p],
                    (long long)ln4[p]);
            }

            ++bad4;
        }
    }

    printf("certified screen: %d/%d mismatches, %.3f ms\n",
           bad4, np, ms4);

    free(mx4);
    free(mn4);
    free(lx4);
    free(ln4);
    free(ln_cpu);

    if (bad4 != 0)
        return 1;
}
```

If you intentionally consider positive and negative zero equivalent for reported MES, document that exception rather than silently introducing a general numerical tolerance. I would initially retain strict bitwise comparison.

Also change the shell gate:

```bash
OMP_NUM_THREADS=24 KR_FOLD_SCREEN=1 \
  ./build/fold_gpu_check || exit 1
```

Your current script prints the checker exit status but continues even after a failure.

## 9.2. Additional required test cases

Each candidate variant should pass:

| Test | Purpose |
|---|---|
| Existing synthetic search | Ordinary SES behavior |
| Real Kepler-7 input windows | Real quantization and candidate rates |
| All-zero correlation | Host shortcut and tie semantics |
| Nonzero constant correlation and constant weight | Many tied phases; actual dense path |
| Periodic repeated patterns | Ambiguous candidates |
| One unique event | Unique extremum |
| Alternating positive/negative correlation | Cancellation |
| Long zero-weight intervals | Positive-count semantics |
| Positive `norm2` near half underflow | Packing floor |
| Large dynamic range | Wide-bound fallback |
| `min_ses` = 1, 2, 3, 5 | Event-count boundary cases |
| Values of `P` around integral samples | Q40 exactness |
| Values of `P` around half-sample boundaries | Rounding-half-up exactness |
| Last event exactly at `last` | Terminal inclusion |
| Last event one Q40 unit before/after `last` | Terminal exclusion |
| `m` near 4,096 | Maximum supported screening depth |
| Invalid/skipped periods | Sentinel semantics |
| Fractional phase steps | Original general fallback path |

For integer-phase tests, explicitly generate small perturbations in fixed-point units rather than using only decimal approximations:

```cpp
kf_q P = 317 * KF_ONE + KF_HALF;

test(P - 1);
test(P);
test(P + 1);
```

The all-zero test alone is not a dense-path test because `largest_x == 0` bypasses the GPU entirely.

For the dense-path test, make the correlations nonzero and sufficiently repetitive that many phases are equal or nearly equal.

Finally, verify that a benchmark intended to exercise the GPU did not silently take the CPU reference fallback. Your existing log message makes this easy to detect.

---

# 10. An autotune sweep that fits into 20 minutes

I would not run the complete `kr_search` process for every point in a large Cartesian product.

The best use of the rental is to build a small replay benchmark using real fold inputs captured from `kr_search`.

## 10.1. Capture the actual fold input

The Kepler-7 stitch dump is upstream of the fold. Capture the arrays immediately before the call to `kfg_fold_periods_screen`:

```text
n
n_periods
step
min_ses
corr[n]
norm2[n]
periods[n_periods]
```

Capture all 14 durations of one pass, with at least one later-pass capture if masking substantially changes the input distribution.

An approximate first-pass capture requires:

```text
corr and norm2: 14 × 1.712 MB ≈ 24 MB
period grids: 3.84M × 8       ≈ 31 MB
total                          ≈ 55 MB
```

This is trivial relative to a rental pod's storage and memory.

With a replay driver, CUDA initialization, data preparation, CPU gold generation, and allocations can be amortized across all variants.

I would prepare this driver and the test data **before renting the GPU**, if possible.

## 10.2. Choose representative period windows

First produce a histogram containing, for each duration:

```text
step
min_ses
number of periods
phase-count distribution
m distribution
total exact screened contributions
```

For the short sweep, take contiguous windows from real sorted grids, preserving the actual period spacings:

| Bucket | Representative work |
|---|---:|
| Very short | 16,384 periods if available |
| Short | 16,384 |
| Medium-short | 16,384 |
| Medium | 16,384 |
| Long | 16,384 |
| Very long | 16,384 |

This gives up to 98,304 periods, or about 2.56% of the full pass.

At 3.4 seconds/pass, ideal proportional time would be approximately 87 ms. Real subset runs will have additional overhead, especially during sparse refinement, so budget approximately 100–250 ms per sweep evaluation.

Do not randomly sample individual periods for the timing benchmark. That destroys the locality and event-count coherence you want to measure.

For correctness, compute CPU gold for those selected inputs once, using the available cores, and reuse it for every variant.

For example, use approximately 20–24 OpenMP threads for CPU gold generation, leaving enough CPU capacity for GPU submission and monitoring.

## 10.3. Sweep stages

### Stage A — baseline and instrumentation

**Budget: 2–3 minutes.**

Run:

```text
CF_MODE=0
CF_T=0
CF_BATCH=65536
CF_CARVE=-1
```

- One or two warmups.
- Three timed full Kepler-7 passes.
- Separate stage timings.
- Record clocks and temperature.
- Run the strict checker.
- Capture one short and one long Nsight profile if available.

Establish whether screening is sufficiently dominant to justify the following work.

### Stage B — block size, counted loop, shared offsets, unrolling

**Budget: 2–3 minutes.**

For each main period group:

```text
CF_T = 64, 128, 256

CF_MODE:
  0     original
  1     direct U2
  2     direct U4
  3     direct U8
  4     table U2
  5     table U4
  6     table U8
```

That's 21 combinations.

Use:

```text
CF_BATCH=65536
CF_CARVE=-1
```

One warmup, three timed repetitions. Run the strict CPU comparison on the replay outputs before a variant is eligible.

If using the combined approximately 98k-period dataset, 21 variants × 4 executions × 0.25 s is about 21 seconds of GPU time, leaving substantial room for driver overhead and correctness checks.

Record both screen-only and combined times.

Eliminate:

- Any mismatch.
- Any failure to exercise the correct kernel.
- Any major register spilling.
- Variants consistently slower than the baseline in all relevant classes.

### Stage C — cache policy

**Budget: 1–2 minutes.**

For the best T of each relevant group, compare U=4 variants:

| Mode | Offset method | Cache policy |
|---:|---|---|
| 2 | Direct | Default |
| 7 | Direct | LDG |
| 8 | Direct | CG |
| 9 | Direct | CS |
| 5 | Table | Default |
| 10 | Table | LDG |
| 11 | Table | CG |
| 12 | Table | CS |

If U=8 was the clear Stage B winner, add the corresponding U=8 instantiations before the rental rather than recompiling on the pod, but there is no need to instantiate every possible variant initially.

Use three to five repetitions and randomized order.

### Stage D — carveout

**Budget: 1–2 minutes.**

For the best one or two modes per class:

```text
CF_CARVE = -1, 0, 25, 50, 100
```

When switching preferences within a long-lived process, explicitly restore the default kernel attribute for the default test rather than merely skipping `cudaFuncSetAttribute` after having set a previous preference. The experimental wrapper above is simplest when one configuration is used per process; the replay driver should manage attributes explicitly between configurations.

Prioritize this stage for the shared-offset kernel.

### Stage E — batching

**Budget: 1–2 minutes.**

Use actual complete duration grids, rather than the smaller replay windows.

Test:

```text
CF_BATCH = 16384, 32768, 65536
```

Measure:

- Screen time.
- Sparse refine time.
- Dense refine time.
- Full GPU time.
- Wall time.

Also test the improvement from keeping the period-class boundaries within batches instead of using the existing midpoint dispatch.

### Stage F — full-workload finalists

**Budget: 3–5 minutes.**

Test:

1. Unmodified baseline.
2. Best single general configuration.
3. Best short/medium/long dispatch.
4. Optionally the best configuration with workspace reuse.

Run at least three complete passes for each, in interleaved order:

```text
baseline → A → B → baseline → B → A → ...
```

Then run the complete three-pass Kepler-7 search using the winning configuration.

Check all relevant `fold`, `tce`, `best`, and `peak` outputs against the certified baseline, excluding timings. This is an integration check in addition to the per-period CPU comparisons, not a replacement for them.

### Stage G — reserve

**Budget: 2 minutes.**

Use this for a slow compile, unavailable counters, rerunning a suspicious result, or a thermally unstable pod.

A realistic session allocation:

| Activity | Time |
|---|---:|
| Build, warmup, baseline | 3 min |
| Profiling | 2 min |
| Block/unroll/table sweep | 3 min |
| Cache and carveout sweep | 2 min |
| Batching | 2 min |
| Full-workload finalists | 4 min |
| Correctness/integration and contingency | 4 min |
| **Total** | **20 min** |

This requires the benchmark harness and test logic to be prepared beforehand. I would not count developing a new cooperative multi-period kernel or mathematical certificate as part of the 20-minute rental session.

At $0.15/hour, 20 minutes is about **$0.05 of GPU rental**.

## 10.4. Ranking the variants

Have the driver emit CSV rows like:

```text
gpu,clock,temperature,duration,class,step,
np,events,T,U,table,cache,carveout,batch,
registers,spill_bytes,
screen_ms,sparse_ms,dense_ms,total_ms,
g_events_per_s,dense_periods,ambiguous_stripes,
max_mismatch,min_mismatch,maxlag_mismatch,minlag_mismatch
```

For each period class:

1. Reject any incorrect result.
2. Rank by median total GPU time.
3. Use the median absolute deviation or spread to judge run-to-run noise.
4. Prefer a simpler kernel if it is within about 2% of the fastest result.
5. Weight the class results by the measured production workload, not by the number of classes.

The correct speedup calculation is:

\[
S_{\rm total}
=\frac{\sum_c t_{\rm baseline,c}}
       {\sum_c t_{\rm selected,c}}.
\]

A 30% improvement in a period range consuming only 5% of the baseline time is not worth much production complexity.

---

# 11. Expected speedup and rental economics

Suppose the baseline 3090 measurement is 3.4 seconds/pass, and the stage breakdown is:

```text
Screen:           2.90 s
Sparse refine:    0.35 s
Dense + overhead: 0.15 s
```

If the optimized screen runs 1.30× faster, with unchanged refinement:

\[
T_{\rm new}
=\frac{2.90}{1.30}+0.35+0.15
=2.73\ {\rm s}.
\]

That is a **1.25× overall speedup**, rather than 1.30×.

Some illustrative complete-fold outcomes:

| Result | Seconds/pass | Speedup | Three-pass fold time/star |
|---|---:|---:|---:|
| Baseline estimate | 3.40 | 1.00× | 10.20 s |
| Modest improvement | 3.05 | 1.11× | 9.15 s |
| Good result | 2.72 | 1.25× | 8.16 s |
| Very good result | 2.52 | 1.35× | 7.56 s |
| Excellent result | 2.27 | 1.50× | 6.81 s |

At $0.15/h, for every 100,000 stars with Kepler-7-like three-pass fold cost, ignoring non-fold work:

| Three-pass fold time | GPU hours | Rental cost |
|---:|---:|---:|
| 10.20 s | 283.3 | $42.50 |
| 8.16 s | 226.7 | $34.00 |
| 6.81 s | 189.2 | $28.38 |

The economics suggest pursuing the low-risk counted-loop, shared-offset, cache-policy, and dispatch optimizations first. They are also reusable for future searches.

A complicated cooperative multi-period implementation becomes much more attractive if you expect repeated large production runs, rather than a single run.

---

# 12. What I would actually ship first

Assuming the profiler does not reveal something unexpected, my provisional production design would be:

```text
One CUDA-owning process.

One search screen active at a time.

Reusable device allocations and pinned host staging.

Sorted period grids.

Short-period screen:
    T=128
    U=4 or 8
    Exact shared event-offset table if benchmarks support it.

Medium-period screen:
    T=128 or 256
    U=4
    Direct counted unit-step loop.

Long-period screen:
    T=256
    U=2 or 4
    Original certified bounds initially.
    Specialize frequent small event counts later.

Non-unit steps:
    Existing generic Q40 implementation.

Loads:
    Default policy unless measured otherwise.

Refinement:
    Existing sequential FP64 arithmetic, untouched.

Batch:
    32,768 or 65,536, respecting major period-class boundaries.

Correctness:
    Zero differing CPU maxima, minima, maximum lags,
    or minimum lags, with no tolerance-based acceptance.
```

The key change in perspective is that **the input samples have very little within-period reuse, but the event-position calculations have enormous within-period reuse**. That is the first thing I would exploit on GA102, before trying to make an already cache-resident array behave like a manually tiled streaming workload.
