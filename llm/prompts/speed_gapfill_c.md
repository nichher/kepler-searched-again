# Make the C gap-filler faster, bit-identically

Context: we rerun NASA's Kepler TPS (Octave port) on ~170k KBonus background-star light curves. Per star, the Octave
"stitch" step takes ~12 s on one core and is now the throughput limit (≈90 stars run in parallel per machine; GPU idle
waiting on CPU). Earlier we replaced NASA's gap-filling m-code with our own C (src/gapfill.c + src/octnum.c, called from
mex wrappers src/mex/fill_short_gaps.c, src/mex/identify_astrophysical_events.c, src/mex/piecewise_robustfit_timeseries.c).
That C is now the single biggest cost.

## Measured profile (one representative star, 17 quarters, ~65k cadences, Octave 8.4, OpenBLAS 0.3.26, one thread)

Octave profiler, self time, total 12.9 s: fill_short_gaps (the mex) 3.92 s (31 calls); load 0.82 s; repmat 0.62 s (7004
calls); median_filter 0.53 s; circshift 0.39 s; identify_astrophysical_events (mex) 0.37 s; mldivide 0.33 s; ifft 0.32 s.

callgrind, 83.8 G instructions total, INCLUSIVE, our code (percent of whole run):
```
 32,983,268,086 (39.35%)  ???:mexFunction [build/mex_gapfill/identify_astrophysical_events.mex]
 32,981,802,467 (39.35%)  ???:run_c [build/mex_gapfill/identify_astrophysical_events.mex]
 28,275,450,723 (33.74%)  ???:gf_fill_short_gaps [build/mex_gapfill/fill_short_gaps.mex]
  9,507,854,336 (11.34%)  ???:gf_piecewise_robustfit [build/mex_gapfill/identify_astrophysical_events.mex]
  8,864,890,583 (10.58%)  ???:fit_chunks [build/mex_gapfill/identify_astrophysical_events.mex]
  8,854,673,339 (10.56%)  ???:robust_poly_fit_chunk [build/mex_gapfill/identify_astrophysical_events.mex]
  8,662,058,961 (10.33%)  ???:gf_fit_trend [build/mex_gapfill/fill_short_gaps.mex]
  7,744,874,326 ( 9.24%)  ???:on_burg [build/mex_gapfill/fill_short_gaps.mex]
  7,436,873,309 ( 8.87%)  ???:gf_robustfit [build/mex_gapfill/identify_astrophysical_events.mex]
  6,983,117,781 ( 8.33%)  ???:on_qr_econ [build/mex_gapfill/identify_astrophysical_events.mex]
  5,805,838,986 ( 6.93%)  ???:gf_identify_astrophysical_events [build/mex_gapfill/identify_astrophysical_events.mex]
  5,801,391,498 ( 6.92%)  ???:gf_identify_giant_transits [build/mex_gapfill/identify_astrophysical_events.mex]
  5,731,778,415 ( 6.84%)  ???:isolate_giant_transits [build/mex_gapfill/identify_astrophysical_events.mex]
  5,568,696,703 ( 6.64%)  ???:on_xcorr_biased_pos [build/mex_gapfill/fill_short_gaps.mex]
  4,515,461,655 ( 5.39%)  ???:on_polyconf [build/mex_gapfill/fill_short_gaps.mex]
  4,198,458,569 ( 5.01%)  ???:qr_solve_rank [build/mex_gapfill/identify_astrophysical_events.mex]
  3,791,198,280 ( 4.52%)  ???:on_dot_same [build/mex_gapfill/fill_short_gaps.mex]
  3,204,873,967 ( 3.82%)  src/mex/median_filter_fast.c:mexFunction [/home/claude/kepler-rewrite/build/mex_fast/median_filter.mex]
  3,083,604,050 ( 3.68%)  ???:on_polyfit [build/mex_gapfill/fill_short_gaps.mex]
  2,316,463,393 ( 2.76%)  ???:on_mrdivide [build/mex_gapfill/identify_astrophysical_events.mex]
    928,079,146 ( 1.11%)  ???:gf_condest_upper [build/mex_gapfill/fill_short_gaps.mex]
```
callgrind SELF, top of whole run:
```
83,812,872,478 (100.0%)  PROGRAM TOTALS
7,158,014,546 ( 8.54%)  ./string/../sysdeps/x86_64/multiarch/memset-vec-unaligned-erms.S:__memset_avx2_unaligned_erms [/usr/lib/x86_64-linux-gnu/libc.so.6]
3,689,531,052 ( 4.40%)  ???:on_burg [build/mex_gapfill/fill_short_gaps.mex]
2,943,973,651 ( 3.51%)  ./string/../sysdeps/x86_64/multiarch/memmove-vec-unaligned-erms.S:__memcpy_avx_unaligned_erms [/usr/lib/x86_64-linux-gnu/libc.so.6]
2,584,934,031 ( 3.08%)  ???:dgemm_kernel_HASWELL [/usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so]
2,493,447,441 ( 2.98%)  ./malloc/./malloc/malloc.c:_int_free [/usr/lib/x86_64-linux-gnu/libc.so.6]
1,970,257,031 ( 2.35%)  ???:mexFunction [build/mex_gapfill/identify_astrophysical_events.mex]
1,801,774,520 ( 2.15%)  ./malloc/./malloc/malloc.c:malloc [/usr/lib/x86_64-linux-gnu/libc.so.6]
1,702,453,580 ( 2.03%)  ???:gf_robustfit [build/mex_gapfill/identify_astrophysical_events.mex]
1,494,723,216 ( 1.78%)  ./malloc/./malloc/malloc.c:_int_malloc [/usr/lib/x86_64-linux-gnu/libc.so.6]
1,380,097,188 ( 1.65%)  ./math/../sysdeps/ieee754/dbl-64/e_pow.c:__ieee754_pow_fma [/usr/lib/x86_64-linux-gnu/libm.so.6]
1,225,034,358 ( 1.46%)  ???:0x000000000162a9d0 [/usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so]
1,220,935,884 ( 1.46%)  ./string/../sysdeps/x86_64/multiarch/memmove-vec-unaligned-erms.S:__memcpy_chk_avx_unaligned_erms [/usr/lib/x86_64-linux-gnu/libc.so.6]
1,196,612,084 ( 1.43%)  ???:dnrm2_k_HASWELL [/usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so]
1,151,505,188 ( 1.37%)  ???:dtrsm_kernel_LT_HASWELL [/usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so]
1,122,595,668 ( 1.34%)  ./malloc/./malloc/malloc.c:free [/usr/lib/x86_64-linux-gnu/libc.so.6]
  939,353,484 ( 1.12%)  ???:__divdc3 [/usr/lib/x86_64-linux-gnu/libgcc_s.so.1]
  937,251,690 ( 1.12%)  ???:std::istream::sentry::sentry(std::istream&, bool) [/usr/lib/x86_64-linux-gnu/libstdc++.so.6.0.33]
  933,831,568 ( 1.11%)  ./math/../sysdeps/ieee754/dbl-64/s_sin.c:__cos_fma [/usr/lib/x86_64-linux-gnu/libm.so.6]
  926,027,129 ( 1.10%)  ???:std::istream::get(char&) [/usr/lib/x86_64-linux-gnu/libstdc++.so.6.0.33]
  874,421,285 ( 1.04%)  ./string/../sysdeps/x86_64/multiarch/memcmp-avx2-movbe.S:__memcmp_avx2_movbe [/usr/lib/x86_64-linux-gnu/libc.so.6]
  837,203,370 ( 1.00%)  ./math/../sysdeps/ieee754/dbl-64/s_sin.c:__sin_fma [/usr/lib/x86_64-linux-gnu/libm.so.6]
  773,812,325 ( 0.92%)  ./math/../sysdeps/ieee754/dbl-64/s_sin.c:__sincos_fma
  753,291,410 ( 0.90%)  ???:on_polyconf [build/mex_gapfill/fill_short_gaps.mex]
  714,083,638 ( 0.85%)  ???:0x000000000162d130 [/usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so]
  707,587,507 ( 0.84%)  ???:on_mrdivide [build/mex_gapfill/identify_astrophysical_events.mex]
  688,329,372 ( 0.82%)  ./string/../sysdeps/x86_64/multiarch/memset-vec-unaligned-erms.S:__memset_chk_avx2_unaligned_erms [/usr/lib/x86_64-linux-gnu/libc.so.6]
  684,578,455 ( 0.82%)  ???:0x0000000000dfde40 [/usr/lib/x86_64-linux-gnu/octave/8.4.0/liboctinterp.so.11.0.2]
  655,354,767 ( 0.78%)  ???:0x000000000002b150 [/usr/lib/x86_64-linux-gnu/libfftw3.so.3.6.10]
  648,862,299 ( 0.77%)  ???:std::num_get<char, std::istreambuf_iterator<char, std::char_traits<char> > >::_M_extract_float(std::istreambuf_iterator<char, std::char_traits<char> >, std::istreambuf_iterator<char, std::char_traits<char> >, std::ios_base&, std::_Ios_Iostate&, std::string&) const [/usr/lib/x86_64-linux-gnu/libstdc++.so.6.0.33]
```
Notes: memset 8.5 % self and malloc/free ~8 % self overall (callers unresolved: PLT); OpenBLAS dgeqp3/dlarf/dgemm under
on_qr_econ (via gf_robustfit -> qr_solve_rank) ~8 %; on_xcorr_biased_pos is a direct O(n*maxlag) autocorrelation.

## Hard constraints
- Output must stay BIT-IDENTICAL to the current C (we compare the dump files bytewise, and a check mode compares the C
  against NASA's m-code bitwise). So: no reassociation of floating-point sums/products, no FMA (we build with
  -ffp-contract=off), no change in which BLAS/LAPACK routine computes a number or in its argument shapes, no FFT in place of
  a direct sum unless you can show it gives identical doubles (it cannot, so don't). Same RNG draw order (gf_condest_upper).
- Pure speed work is fine: removing redundant work, hoisting allocations out of loops, reusing workspaces instead of
  calloc/free per call, avoiding zero-fill of buffers that are fully overwritten, avoiding recomputation of the same
  autocorrelation / QR / Burg / polyfit for identical inputs, caching, cheaper data layout, early exits that cannot change
  results, compiler flags that cannot change results (-O3 is fine; say if -march=native is safe here without FMA).
- C99/gnu11, single-threaded per star (we run one star per core).

## What I want (be concise; diffs, not essays)
1. Read the code and name the specific causes of the hot spots above (which loops/calls in gf_fill_short_gaps,
   gf_fit_trend/on_polyconf, on_burg, on_xcorr_biased_pos, on_dot_same, gf_robustfit/qr_solve_rank, and where the
   memset/malloc churn comes from). Cite file:line.
2. Give the top 3-6 changes ranked by expected saving of total stitch time, each with: why it is bit-identical, estimated
   saving, and a unified diff against the given files (apply-able; keep each diff self-contained).
3. One paragraph: what remains after that, and whether anything outside the C (Octave load of the ASCII input = 0.82 s,
   repmat/circshift in NASA m-code) is worth a shim that keeps results identical.
