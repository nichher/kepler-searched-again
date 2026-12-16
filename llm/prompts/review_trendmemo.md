# Adversarial review: is this C memoization of NASA's fit_trend bit-identical?

src/gapfill.c is a C port of NASA Kepler TPS gap filling. The patch llm/facts/stitch/trendmemo.patch (already applied to
the attached src/gapfill.c; the pre-patch file is attached as llm/facts/stitch/gapfill_pre_memo.c) replaces
gf_fit_trend's refits with a per-order cache (trend_cache / trend_append / fit_trend_cached) and shares that cache
across the up-to-three fit_trend calls for one cadence inside gf_fill_short_gaps, clearing it before the cadence is
written.

Requirement: for every input, the new code must produce bit-identical outputs (trend, order_out, pcoef, mu, return
code), the same gf_condest_upper calls in the same order with the same arguments (they draw from an RNG), and the same
RNG state afterwards, as the pre-patch code. Results go into a check mode that compares against NASA's m-code bitwise.

Find any input or control path where the two differ. In particular check: (1) every exit of the order loop (df == 0
rollback, mse <= 0 break, condest > 1e6 rollback, maxOrder, CI increase) and which order's trend/coefs/mu end up returned;
(2) whether any value cached in a row could differ from what the old code recomputed at the same point (delta buffer
reuse, mci timing, nearest extrapolation, ncom); (3) whether the cache can be reused across calls whose inputs (steps,
len, cw, ncw, ts) differ inside gf_fill_short_gaps (cite the lines that could change them between the calls); (4) error
paths, memory leaks, double frees, out-of-bounds (rows capacity vs. orders visited, TREND_ORDERS); (5) behaviour when
navail, nsteps or maxOrder are 0 or 1.

Answer: a list of concrete findings, each with file:line, a minimal triggering scenario, and severity (breaks
bit-identity / crash / leak / cosmetic). If you find none in a category, say "none found" for it. Be concise.
