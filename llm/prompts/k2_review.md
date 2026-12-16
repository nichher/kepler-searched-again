You are a senior CUDA/C reviewer. Review a small performance change for correctness bugs only.

## Context
`tools/kr_search.cu` searches one star's "dump" directory for transits (whitening, then for each trial
duration and up to 6 passes a GPU fold in `src/kfold_cuda_screen.cu`). For K2 (~4k cadences per star,
431k stars) per-process overheads dominate, so this change adds:
1. `kr_search --k2-batch THRESHOLD dir1 dir2 ...`: the old `main` is now `search_one(argc, argv)`; the
   new `main` calls it once per directory in one process, prints `k2done <i> <rc>` after each, sets
   KR_GPU_LOCK_DIR=none (the driver limits concurrent processes instead), refuses KR_DUMP_FOLD and
   KR_INJ_FILE. In batch mode (`g_batch`) the whitening context is cached per padded length F
   (`k2_ctx`), and the per-star arrays are freed at the end of `search_one`.
2. `kfg_screen_reuse(1)` (called by batch mode unless KR_K2_REUSE=0): `run()` in kfold_cuda_screen.cu
   takes its six device buffers and its two timing events from a grow-only static workspace instead of
   cudaMalloc/cudaFree/cudaEventCreate on every fold.
Without `--k2-batch` the program must behave exactly as before (frozen Kepler configuration).
Locally (CPU build) the batch output on 20 K2 stars is byte-identical to one process per star.

## What to check
- Any way batch mode gives a star different results than a single run: state carried between stars
  (statics, environment, the cached whitening context being mutated, workspace buffers read before
  written, scratch sizes that depend on an earlier larger star), double frees or use-after-free in the
  new frees, early `return` paths.
- Any way the Kepler single-star path changed.
- The reuse workspace: grow logic, error paths, events, destruction order, CUDA errors after a failed
  allocation.
Answer as a short list: each finding with file, function, why it is a bug (or "no bug found" for an
area),
and the smallest fix. Do not suggest further optimizations. Keep it under 600 words.
