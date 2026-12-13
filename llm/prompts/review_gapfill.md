{{COMMON}}

## Under review: the C port of NASA's short-gap filling (files below)
`src/gapfill.c` ports `fill_short_gaps.m` and everything it calls; `src/octnum.c` reproduces Octave
8.4 numerics operation by operation (statistics-package median/mad/var/std, BLAS/LAPACK dispatch of
`*`, `\`, `/`, `qr`, `polyfit`/`polyval`/`polyconf`, `interp1`, `sgolayfilt`, `xcorr`, Burg AR,
`tinv`); the mex wrappers (`src/mex/*.c`) draw random numbers through Octave and fall back to the
m-file for cases the port does not cover. Stand-ins for MATLAB functions Octave lacks:
`tests/octave/shims/robustfit.m`, `tests/octave/gate3b/shims/polyconf.m`, `interp1.m`, `statset.m`,
`dfswitchyard.m`. DR25 parameters: madXFactor 10, maxGiantTransitDurationInHours 72,
maxDetrendPolyOrder 25, maxArOrderLimit 25, maxCorrelationWindowXFactor 5,
gapFillModeIsAddBackPredictionError true, arAutoCorrelationThreshold 0.05,
giantTransitPolyFitChunkLengthInHours 72, cadenceDurationInMinutes 29.4244.

## What to check
1. Any input for which the C port's output (or its sequence of rand/randn draws) differs from the
   m-files under Octave: index arithmetic (1-based, colon ranges, empty ranges, `end`), vector
   orientation, NaN/Inf handling, edge cases (gaps at the ends, adjacent gaps, very short or very
   long series, all-gap chunks, giant transits at the edges), integer conversions, loop bounds.
2. Numerical faithfulness: summation order, BLAS/LAPACK calls and their arguments, pivoting,
   rank-deficient fits, `condest`/`normest1`, `polyfit` scaling, `tinv`.
3. The fallback conditions in the mex wrappers: can a case reach the C code that it does not handle?
4. Memory safety (bounds, allocation failure, aliasing) in the C code.
5. Separately: where the Octave stand-ins (robustfit, polyconf, interp1 extrapolation) or Octave's
   own functions behave differently from MATLAB's, so that our results would differ from DR25's.
End with the three issues you would fix first.
