# One change only: memoize the repeated deterministic work in gf_fit_trend (bit-identical)

You (in an earlier answer) ranked this first: "Cache deterministic trend rows across repeated fits; eliminate final
refactorization", est. 0.20-0.45 s/star, with these findings:
- gapfill.c (gf_fill_short_gaps): an end cadence gets a trend fit when constructing the correlation window, then
  another fit on the same inputs for extrapolation or fallback; no write to ts in between. The deterministic polynomial
  computations are reusable; the condest calls are not (RNG draw order must be unchanged: condest runs afresh for every
  original visit).
- gf_fit_trend: every successful final selection refits an order already visited; the df==0 and bad-condition branches
  can refit the previous order right before refitting the selected one. Intersection size / nearest extrapolation are
  invariant across orders, and in the gap filler steps = lo:hi with lo = cw[0], hi = cw[ncw-1] so ncom == ncw.
Your diff was cut off by the token limit before this part.

The attached src/gapfill.c, src/octnum.c, src/octnum.h are the CURRENT code (the rest of your earlier patch is either
applied in my own form or not applied; do not assume any of it). Measured now: gf_fit_trend ~11 % of all stitch
instructions (906 calls -> on_polyfit 5,936, on_polyconf 5,936, gf_condest_upper 4,950). on_polyconf now asks for R only.

Constraints: output bit-identical (dump files compared bytewise; a check mode compares against NASA's fit_trend.m /
fill_short_gaps.m bitwise); same BLAS/LAPACK calls and shapes for every value that is used; same RNG draws in the same
order; no FMA/reassociation. Single-threaded. C99/gnu11.

Deliver: (1) a short explanation of exactly which computations are reused and why each reused value is provably equal to
the recomputation (cite file:line in the attached files); (2) ONE complete, compiling unified diff against the attached
src/gapfill.c (and octnum.c/.h only if needed). Keep prose short so the diff fits. If you find the saving is not real
after reading the current code, say so plainly instead of writing a diff.
