{{COMMON}}

## This review: one small change (commit bc23e47 on branch nasa-gpu)
The screening fold kfg_fold_periods_screen (src/kfold_cuda_screen.cu) returns rc == 1 from
certified_fold::run when a trial period has more than MAX_EVENTS = 4096 transits per phase (periods
under about 0.35 d over 4 years of 3x-oversampled Kepler data) or an over-long phase index. Before the
change, every such call went to the CPU reference kf_fold_periods, which took over 30 minutes per star in
the ultra-short-period search (KR_MIN_PERIOD=0.2, durations from 0.5 h). After the change, rc == 1 calls
the exact GPU fold kfg_fold_periods (src/kfold_cuda.cu) with the same max/min MES and lag outputs and no
diagnostics, falling back to the CPU only if that fails. tools/fold_gpu_check.cu adds a short-period case.

Questions, answer each:
1. Is kfg_fold_periods a drop-in replacement for the CPU reference for exactly the outputs kr_search uses
   (max_mes, max_lag, min_mes, min_lag), including skipped periods, lags of -1, tie-breaking, and
   min_ses handling? Name any period or input where the two differ beyond float rounding.
2. Can rc == 1 be returned after certified_fold::run has partly written the caller's outputs or left
   GPU memory allocated or a CUDA error pending, so that the following kfg_fold_periods call misbehaves?
3. kernel_ms: is it set sensibly on the new path?
4. Does anything else in kr_search.cu assume the screening path is bitwise equal to the CPU (for example
   the per-pass winner, kf_find_ses re-checks, or MES thresholds) in a way that the new path could break?
5. Is the new short-period case in fold_gpu_check.cu a meaningful test (does it actually reach the
   rc == 1 path with n = 60000 and periods of 8-20 samples)? Does its tolerance check have a bug?
Be brief. No style comments.
