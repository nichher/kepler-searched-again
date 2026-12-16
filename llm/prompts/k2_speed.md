You are a senior CUDA and HPC performance engineer helping a scientific project. Be concrete and quantitative.

## Context
This repository reruns NASA Kepler's transit search (TPS, DR25 settings). We now want to run the same
search on all K2 data: about 445,000 light curves of 390,000 stars (20 campaigns, each ~80 days or less,
~3,900 long-cadence samples per light curve, ~400 KB FITS each, 245 GB in total, public on S3).
The K2 path is new: `tools/k2/k2_dump.py` turns one K2 FITS file into the same "dump" directory that the
Kepler path makes, and the unchanged `tools/kr_search.cu` searches it (whitening in `src/whiten.c`, then
for each of 14 durations and up to 6 search passes a GPU fold in `src/kfold_cuda_screen.cu`).
We will rent one or a few machines on Vast.ai (RTX 3090 / 4090 / A4000 class, 16-64 CPU cores,
~$0.2-0.5/h) and want the most stars per hour per dollar, run as: per star, download -> dump -> search.

## Measurements (this session, 4-core Xeon VM, no GPU)
- k2_dump.py: 0.08 s of work per star, plus 0.4 s of Python start-up (numpy + astropy import).
- kr_search CPU build (FOLD_CPU), K2-3 (EPIC 201367065, C1, 3,894 cadences): whitening 0.16 s,
  fold 6.8 s for 6 passes with 4 OpenMP threads (~20 CPU-s per star).
- K2 period grid (DR25 rules, n = 3,894): 153,254 trial periods per pass over 14 durations
  (29,558 for 1.5 h down to 5,272 for 15 h), each reading ~11,700 super-resolution samples: ~1.8e9
  element visits per pass, ~450x less than a Kepler star (3.8e6 periods x 214,000 samples), whose pass
  takes 1.3 s on an RTX 4090. So a K2 pass should need only milliseconds of kernel time, and per-star
  costs will be dominated by overheads: process start, CUDA context creation, 14 x 6 = 84 fold calls
  each with host<->device copies, launches and syncs, the GPU slot lock (`gpu_slot_acquire`, polls every
  200 ms, held for the whole pass loop), whitening, and Python start-up.
- In 24 random K2 light curves, 16 reach MES >= 7.1, so most stars run all 6 passes.
A first GPU benchmark (scripts/k2/k2_gpu_bench.sh) is running now; you do not have its numbers.

## Constraints
- The Kepler path must behave exactly as now when the new K2 options are not used (frozen, validated
  configuration). Put K2-specific behavior behind environment variables or a separate entry point.
- Search results for a star must not change beyond float32 rounding (same maxima and lags as the CPU
  reference `kf_fold_periods`; the screening fold's certification guarantees that today; keep it).
- Plain C/C++/CUDA 12.6, FFTW3, Python 3 with numpy and astropy only. No new dependencies.

## What I want
1. Where the per-star time will go on a 3090 + 32-core machine for K2, with rough numbers, and the
   expected stars/hour per GPU for the current code if we run N parallel processes with KR_GPU_SLOTS=s.
2. The changes, ranked by expected gain per hour of work, with concrete code. In particular evaluate:
   (a) a batch mode in kr_search (one process searches a list of dump directories, so the CUDA context,
   device buffers and FFTW plans are reused; several such processes per GPU);
   (b) folding all 14 durations of a pass in one launch / one copy instead of 14, and keeping the
   arrays on the device between passes (only masked samples change);
   (c) replacing the 200 ms polling lock (blocking flock on one slot, or CUDA MPS, or no lock);
   (d) a long-lived Python dump worker (reads many FITS files per process) or porting the dump to C;
   (e) anything in k2_dump.py that is slow or numerically fragile at scale (lstsq per window, etc.);
   (f) skipping work that cannot matter for K2 (e.g. durations whose grid is tiny, periods > half the span).
3. For the top 3 changes give complete, compilable code as unified diffs against the files below
   (keep diffs minimal and self-contained), plus how to check that results are unchanged.
4. Pitfalls: GPU memory per process, CUDA context count limits, oversubscription, page cache, S3 rate.

Answer in Markdown. Put the diffs in fenced ```diff blocks.
