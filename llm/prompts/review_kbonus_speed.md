{{COMMON}}

## What changed (KBonus stretch goal: searching background stars from the KBonus PSF light curves)
Speed work on the Octave stitch, all claimed bit-identical to NASA's code under Octave 8.4, except item 5:
1. `piecewise_robustfit_timeseries.mex` (file piecewise_robustfit_timeseries.c): drop-in for NASA's m-file,
   calling the existing bit-exact port gf_piecewise_robustfit; falls back to a renamed copy of the m-file
   for anything it does not cover. Check mode reported 41/41 calls identical on one star.
2. octnum.c on_median: k-th order statistic by a Hoare quickselect (new on_select) instead of copy+qsort;
   when the selected value is 0 it redoes the old full sort (because qsort's handling of ties could make
   +0 vs -0 matter). The even-length formula m += (hi - m)/2 is unchanged.
3. gapfill.c madsigma: was "work = |r|; sort(work); on_median(work+s0, n-s0)"; now order statistics by
   on_select on |r| with NaN handling (see the patch and gapfill_head.c).
4. octnum.c on_burg: swaps the error buffers instead of memcpy each order.
5. kbonus_to_llc.py: quarters with header PSFFRAC < 0.5 are written as all-NaN (gaps); a source with fewer
   than 2 such good quarters exits 3 and is skipped. This deliberately changes the input, not NASA's code.
Also: a no-op pause.m shadowing Octave's pause via OCTAVE_PATH (NASA sleeps 1 s per star in a progress
report), and an opt-in KR_EXTRA_PATH in stitch_dump.m.

## Questions
A. Is each of items 1-4 really bit-identical to the old code for every input (NaN, Inf, -0/+0, duplicates,
   n=1/2, even/odd lengths, s0 near n)? Check on_select's partition for termination and correctness on
   duplicates and on arrays with Inf; check madsigma's L==1, L even, and NaN paths against the old ones;
   check the Burg swap (aliasing, frees). Give a concrete counterexample for any claimed difference.
B. The mex wrapper: argument checks vs how NASA calls it (fill_gaps_in_time_series passes
   false(size(x)) gaps), error paths, memory, the check mode.
C. kbonus_to_llc.py: logic errors (quarter counting, Q0, all-NaN quarters, exit codes), and whether a
   PSFFRAC gate of 0.5 is a sensible default for transit searching of background stars.
D. Anything in the shell changes (star_common.sh hook, pilot_pod_run.sh kbonus branch) that could break
   the main run, which uses the same scripts without these environment variables.
