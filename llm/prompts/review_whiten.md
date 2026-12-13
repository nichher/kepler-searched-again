{{COMMON}}

## Under review: the C port of NASA's wavelet noise whitening and single-event statistics (files below)
`src/whiten.c` ports the TPS whitening path for the DR25 configuration (noiseEstimationByQuarterEnabled
true, Daubechies 12-tap filters, varianceWindowLengthMultiplier 7, superResolutionFactor 3, polyfit
transit pulse model): quarter extension by reflection, the overcomplete wavelet transform, moving
circular MAD noise estimates (with NASA's compiled `median_filter.c` window behaviour, including its
`windowSize = windowSize--` statement), whitening coefficients, correlation/normalization time
series at super resolution, whitened flux, and the positive-outlier ("haircut") search of
`compute_cdpp_time_series`. `src/mex/median_filter_fast.c` is a drop-in O(n log n) replacement for
NASA's median_filter mex. Measured on Kepler-7: coefficients within 7e-14 relative, single-event
statistics within 4e-13 sigma.

## What to check
1. Any input for which the port differs from the m-files and NASA's mex under Octave: quarter
   boundaries and lengths, reflection at the edges, power-of-two extension, band count, the moving
   MAD windows (even/odd, circular wrap, ties), bad-band rule, pulse construction at each width,
   shift lengths, interleaving of the super-resolution series, outlier handling, NaN/Inf.
2. Whether `median_filter_fast` can ever differ from NASA's `median_filter` mex (window parity,
   edges, ties, signed zeros, NaN).
3. Numerical issues that could make results differ beyond 1e-12 on other stars than Kepler-7
   (cancellation, FFT sizes, accumulated error over long series).
4. Memory safety and allocation failure handling in the C code.
5. Separately: anything in NASA's code itself that looks like a bug (the project keeps a list).
End with the three issues you would fix first.
