The error occurs because `fill_outliers` is declared with 5 input parameters but called with 6 arguments in `augment_outlier_vectors` (line 123-125). The function body already expects an optional `fittedTrend` input (checked via `exist('fittedTrend','var')` at line 73), so the fix is to add it to the formal parameter list.

Here's the minimal fix as a unified diff:

```diff
--- a/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m
+++ b/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m
@@ -1,4 +1,4 @@
-function [outlierFillValues, outlierIndicators, fittedTrend] = fill_outliers( ...
-   flux, outlierIndicators, gapFillParametersStruct, quarterIdVector, ...
-   noiseEstimationByQuarterEnabled)
+function [outlierFillValues, outlierIndicators, fittedTrend] = fill_outliers( ...
+   flux, outlierIndicators, gapFillParametersStruct, quarterIdVector, ...
+   noiseEstimationByQuarterEnabled, fittedTrend)
 %~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 % fill_outliers -- private method of waveletClass that fills outliers
 % specified by outlierIndicators in the flux
```

This change:
1. Adds `fittedTrend` as a 6th formal input parameter
2. Preserves existing behavior since the function already checks `exist('fittedTrend','var')`
3. Maintains compatibility with Octave 8.4 (where extra arguments were tolerated)
4. Fixes Octave 11.1's stricter argument counting
5. Keeps identical behavior - when called with 5 args, `fittedTrend` is undefined and the `exist` check fails; when called with 6 args, it's passed through to `fill_short_gaps`
