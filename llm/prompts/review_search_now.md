{{COMMON}}

## This review: tools/kr_search.cu (the C/CUDA search driver), as of 2026-12-16
It reads the Octave stitch dump (float64 files + meta.txt), whitens per trial duration (src/whiten.c), applies the
dropout/flare checks and de-emphasis, folds on the GPU (src/kfold*), and runs up to KR_PASSES multiple-planet search
passes (mask the detected events, re-search). It is run ~90 times in parallel per machine with a GPU slot lock
(KR_GPU_LOCK_DIR, KR_GPU_SLOTS, KR_NGPUS) and writes the star's result lines (fold/peak/tce/best/star). It changed 20
times since its last review. Look for: wrong results (masking or epoch/period bookkeeping across passes, threshold
comparisons, NaN/Inf propagation, durations skipped silently, off-by-one in cadence indices), error paths that print a
normal-looking result instead of failing, lock/slot bugs (leaked locks, deadlock, two processes on one slot, the
KR_NGPUS device binding), environment parsing, buffer sizes, integer overflow at 70k cadences x 14 durations, and
anything that differs between the CPU (-DFOLD_CPU) and GPU builds.
