You are a senior CUDA performance engineer. Optimize this project's GPU fold specifically for the
NVIDIA RTX 3090 (GA102, sm_86, 82 SMs, 6 MB L2, 128 KB L1/shared per SM, 936 GB/s GDDR6X), the GPU we
will rent for the full run (~$0.15/h on Vast.ai, 24+ CPU cores). Be concrete and quantitative.

## Context
The fold (your earlier design, now in src/kfold_cuda_screen.cu and on by default) searches each star:
14 trial durations, one at a time; per duration a float2 (corr, norm2) array of n ~ 214,000 samples
(1.7 MB; packed FP16 copy 0.85 MB) and 130k-540k trial periods (3.84 million per star and pass);
per period, every phase lag sums samples k = round(lag + j*P) (Q40 fixed point) and the output is
the max and min MES with their lags. Each sample is read once per period; reuse is across periods.
Measured on Kepler-7 (14 durations, 3 passes): RTX 4090 1.3 s per pass (old Kahan fold 1.7 s); RTX A4000
6.3 s per pass (Kahan 6.1 s); two concurrent searches on one A4000 ran 3.8x slower each (now one at a
time). No 3090 measurement yet. Exactness constraint unchanged: reported maxima/lags must equal the
CPU reference's (the certified screen + FP64 refinement guarantees this; keep it).

## A suggestion we received (from another assistant), to evaluate
1. Register tiling: load sub-tiles from shared memory into registers, compute many times.
2. Bypass L1 for streaming data with __ldcs (evict-first) or route through __ldg.
3. Stage data in shared memory with double buffering (cp.async, two 48 KB buffers); set the shared
   carveout to ~100 KB.
4. Block-to-array affinity: SMs working on the same array run concurrently.
Our own first assessment: (1) and (3) give little because there is no reuse within a period and
tiling across many periods needs per-phase accumulators for every period; (2) worth testing; the
carveout should rather favour L1 since the search kernel needs little shared memory; (4) already true.
Tell us where we are wrong.

## What I want
1. For the 3090 specifically: where the time goes in the screening kernel (L2 bandwidth, L1 hit rate,
   instruction issue, latency, occupancy, refinement share), and the expected effect of each option:
   block size per period class, L1/shared carveout, load cache hints (ld.global.cg/cs/nc, __ldcs,
   __ldg), FP16 vs 16-bit fixed point packing, unrolling and independent accumulators, period
   batching/sorting, short vs long period kernels, any shared-memory scheme that genuinely reuses
   data across periods (e.g. a block taking many nearby periods of the short-period range where P is
   a few hundred samples, keeping per-phase partial sums in shared memory), and multi-stream overlap of
   the 14 durations or of several stars in one process.
2. Concrete code changes to src/kfold_cuda_screen.cu (diffs or full functions), keeping exactness.
3. An autotune sweep we can run on one rented 3090 in under 20 minutes: the parameters, ranges,
   the benchmark input (we have a real Kepler-7 dump and synthetic data), and the correctness check
   each variant must pass. Give the expected best-case speedup over the current 3090 build.
