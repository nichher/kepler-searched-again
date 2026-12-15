You are a senior CUDA performance engineer helping a scientific project. Be concrete and quantitative.

## Problem
`src/kfold_cuda.cu` folds single-event statistics for NASA Kepler's transit search (TPS, DR25). Per star
and search pass: 14 trial durations; for each, a float2 array (corr, norm2) of n = ~214,000
super-resolution samples (1.7 MB, fits in L2) and ~130k-540k trial periods (3.84 million in total),
each period P (fixed-point, 40 fractional bits) with ceil(P/step) phases (step = 1 sample or less);
for every phase lag: MES = sum(corr[k]) / sqrt(sum(norm2[k])) over k = round(lag + j*P), j = 0.. while
<= n-1, valid when >= 3 samples have norm2 > 0. Outputs per period: max MES and its lag (also min).
Every period therefore reads the whole array once: ~8e11 element visits per star-pass.
Measured: 6.6 s per star-pass on an RTX A4000 (~1 TB/s effective, near its L2 bandwidth), similar
on an RTX 3090; the GPU is the bottleneck of the whole pipeline (CPU part ~60 CPU-s per star).
Stars need ~1.45 passes on average (after a detection with MES >= 7.1 its transits are zeroed in
every duration's arrays and everything is folded again). We rent RTX A4000 / 3090 / 4090 class GPUs.

## Hard constraint
Results must stay equivalent to the CPU reference `kf_fold_periods` (double sums) and NASA's code: the
reported per-period max MES may differ only by float32 rounding (now: Kahan float sums, max relative
difference ~2e-7) and the winning lag only on genuine near-ties. A faster approximate first stage is
fine if a provably sufficient exact second stage guarantees identical reported maxima/lags (give the
rigorous error bound and the refinement rule). Fixed-point index rounding must stay bit-identical.

## What I want
1. Rank the realistic options by expected speedup on these GPUs and by risk, with the reasoning
   (memory traffic per element visit, occupancy, latency hiding, short periods with few phases and
   thousands of events vs long periods with ~3 events per phase, the Kahan dependency chain).
   Consider at least: half/bfloat16 or 16-bit fixed-point screening + exact recheck; processing several
   periods per block with shared-memory tiles; warp-specialised layouts for short vs long periods;
   reducing the Kahan cost; sorting/batching periods; reusing partial sums across nearby periods
   (exactly, given the rounding); making later passes incremental (only phases touching zeroed samples
   change; a period whose previous best phase is untouched needs only the touched phases).
2. For the best one or two, write complete drop-in CUDA code (a kernel + host function with the same
   signature as kfg_fold_periods, or a clearly specified new one for the incremental pass), with the
   exactness argument and the test that would prove equivalence on real inputs.
3. Estimate the speedup and the cost per 200,000 stars (now ~$170 at ~$0.25/h GPU pods; CPU side
   ~60 CPU-s/star).
