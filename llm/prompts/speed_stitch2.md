# Next round: bit-identical speedups of the Kepler TPS stitch (C gap-filler + Octave)

We rerun NASA's Kepler TPS (an Octave port) on ~170k KBonus background-star light curves. Per star, the Octave
"stitch" takes ~12 s on one core. It is CPU-bound and limits throughput: ~90 stars run in parallel per machine, and the
GPU fold waits on it. Our C port of NASA's gap filling (src/gapfill.c, src/octnum.c, mex wrappers in src/mex/) is the
largest single cost.

Facts measured on one representative star (17 quarters, 71k cadences; Octave 8.4, OpenBLAS 0.3.26 single thread):
- callgrind before my changes (llm/facts/stitch/callgrind_ours_before.txt, % of 83.8 G instructions, inclusive):
  identify_astrophysical_events mex 39 %, gf_fill_short_gaps 34 % (gf_fit_trend 10 %, on_burg 9 %,
  on_xcorr_biased_pos 7 %, on_polyconf 5 %), gf_piecewise_robustfit 11 %, gf_robustfit 9 %, on_qr_econ 8 %.
  Whole run: memset 8.5 % self, malloc/free ~8 % self (callers unresolved, PLT), dgemm_kernel 3 %.
- Call counts: gf_fill_short_gaps 31 calls -> on_burg 3,072 and on_xcorr_biased_pos 3,072 (one per gap filled);
  on_burg -> on_dot_same 156,672; gf_robustfit 10,281 (from robust_poly_fit_chunk) -> qr_solve_rank 145,604 ->
  on_qr_econ (156,490 calls total) and on_mldivide 167,964; gf_fit_trend 906 -> on_polyfit/on_polyconf 5,936,
  gf_condest_upper 4,950.
- Octave profiler self time, total 12.9 s (llm/facts/stitch/octave_profile.txt): fill_short_gaps mex 3.9 s, load 0.8 s,
  repmat 0.62 s (7,004 calls), median_filter 0.53 s, circshift 0.39 s (2,723), identify_astrophysical_events 0.37 s,
  mldivide 0.33 s, ifft 0.32 s.

Already done (llm/facts/stitch/applied_changes.patch; verified bit-identical): FFTW plans cached per size in
on_xcorr_biased_pos; LAPACK workspace size cached per (routine, m, n) with one grow-only work buffer in on_qr_econ;
the input table read as binary instead of Octave's ASCII load (KR_TABLE_BIN). Built -O2 -ffp-contract=off.

## Hard constraints
- Bit-identical output: dump files are compared bytewise, and a check mode compares the C bitwise against NASA's
  m-code. So: no change to floating-point operation order, no FMA, no different BLAS/LAPACK routine or argument shapes
  for any computed value (on_dot_same must keep its dsyrk call: OpenBLAS's kernel sets the summation order), and no
  FFT in place of a direct sum. The RNG draw order in gf_condest_upper must stay the same.
- Allowed: removing repeated work on identical inputs (caching or reusing results that provably equal a recomputation),
  hoisting allocations, reusing workspaces, skipping zero-fills of buffers that are fully written before any read,
  early exits that cannot change results, and data-layout changes.
- Single-threaded per star (one star per core). C99/gnu11.

## What I want (concise; working diffs, not essays)
1. Inside gf_fill_short_gaps: for each of the ~3,000 gaps it runs xcorr + Burg on a window, and gf_fit_trend polyfits.
   Read the code (and NASA's fill_short_gaps.m) and find any repeated work on identical inputs across gaps or loop
   iterations (same window, same series, same trend fit), or work whose result is then discarded. Cite file:line.
2. The memset and malloc/free churn: name the specific allocations (file:line) that run per gap or per robustfit
   iteration, and the zero-fills that are fully overwritten.
3. gf_robustfit / qr_solve_rank: 145k QR solves. Anything bit-identical to cut, e.g. reusing the QR when the weighted
   matrix is unchanged, or avoiding a second factorisation that equals the first?
4. Give the 3-6 best changes ranked by expected saving of total stitch time. For each: why it is bit-identical, the
   estimated saving, and a unified diff against the files given (apply-able, self-contained, compiles).
5. Octave side (NASA m-code, e.g. repmat/circshift): which NASA function calls these 7,000 / 2,700 times, and is a
   bit-identical shim worth it? One paragraph.
