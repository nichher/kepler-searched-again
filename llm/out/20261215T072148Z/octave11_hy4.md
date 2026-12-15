The supplied `fill_outliers.m` is **not** declared with 6 inputs. It is declared with 5 inputs and no `varargin`:

```matlab
     1	function [outlierFillValues, outlierIndicators, fittedTrend] = fill_outliers( ...
     2	    flux, outlierIndicators, gapFillParametersStruct, quarterIdVector, ...
     3	    noiseEstimationByQuarterEnabled)
```

But `augment_outlier_vectors.m` calls it with 6 inputs:

```matlab
   123	    [outlierFillValuesFull, outlierIndicatorsFull, fittedTrend] = fill_outliers( ...
   124	        flux, outlierIndicatorsFull, gapFillParametersStruct, quarterIdVector, ...
   125	        noiseEstimationByQuarterEnabled, fittedTrend );
```

That is the most likely cause. Octave 8.4 evidently tolerated/ignored the extra trailing fixed argument; Octave 11.1 enforces the declared arity and raises the exact error at function entry. The stack shape also fits: `fill_outliers` has no source line in the first frame because the failure happens before its body executes; the next frame is the caller at line 123.

Also note that the extra `fittedTrend` could not have affected `fill_outliers` under Octave 8. Inside `fill_outliers`, `fittedTrend` is only a local variable:

```matlab
    56	    fittedTrend = zeros(length(quarterIdVector),1);
```

and the later test:

```matlab
    73	    if exist( 'fittedTrend', 'var' ) && ~isempty( fittedTrend )
```

can only see that local variable, not the ignored 6th caller argument. So the behavior-preserving fix is to **ignore/drop** the extra argument, not to start using it.

Other hypotheses do not fit:

- Private-function resolution is working; the call reaches `fill_outliers`. A resolution failure would not produce this arity error.
- There are no subfunctions in `fill_outliers.m`; it ends at:

  ```matlab
    84	return
  ```

  A bad inner call would name `get_quarter_lengths` or `fill_short_gaps`, not `fill_outliers`.
- `fill_short_gaps` is declared with 7 inputs:

  ```matlab
   124	function  [timeSeriesWithGapsFilled, indexOfAstroEvents, longDataGapIndicators, ...
   125	    uncertaintiesWithGapsFilled, fittedTrend] = fill_short_gaps(timeSeriesWithGaps, ...
   126	    dataGapIndicators, indexOfAstroEvents, debugFlag, gapFillParametersStruct, ...
   127	    uncertaintiesWithGaps, fittedTrend )
  ```

  The calls in `fill_outliers.m` pass 7 or 6 inputs, both valid.
- There is no `narginchk`, `inputParser`, or `validateattributes` in these files. The only related check shown is output-count logic:

  ```matlab
   173	    if( isequal(nargout,5) && ( ~exist('fittedTrend', 'var') || isempty(fittedTrend) ) )
  ```

  That does not explain an input-count error.
- No relevant `varargin`/`varargout` usage is present, and this is `fill_outliers`, not a similarly named builtin.

Smallest behavior-preserving patch: drop the ignored 6th argument at the call site.

```diff
diff --git a/common/mfiles/wavelet/@waveletClass/augment_outlier_vectors.m b/common/mfiles/wavelet/@waveletClass/augment_outlier_vectors.m
--- a/common/mfiles/wavelet/@waveletClass/augment_outlier_vectors.m
+++ b/common/mfiles/wavelet/@waveletClass/augment_outlier_vectors.m
@@ -120,6 +120,5 @@
     % chunks longer than a short gap then leave them unfilled.  Re-fill the old
     % outliers as well since their values may have been perturbed by the
     % presence of the transits
     [outlierFillValuesFull, outlierIndicatorsFull, fittedTrend] = fill_outliers( ...
         flux, outlierIndicatorsFull, gapFillParametersStruct, quarterIdVector, ...
-        noiseEstimationByQuarterEnabled, fittedTrend );
+        noiseEstimationByQuarterEnabled );
```

If there are other unseen callers that still pass 6 inputs, the equivalent callee-side workaround is to accept-and-ignore the extra value:

```diff
diff --git a/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m b/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m
--- a/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m
+++ b/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m
@@ -1,5 +1,5 @@
 function [outlierFillValues, outlierIndicators, fittedTrend] = fill_outliers( ...
     flux, outlierIndicators, gapFillParametersStruct, quarterIdVector, ...
-    noiseEstimationByQuarterEnabled)
+    noiseEstimationByQuarterEnabled, varargin)
```

Do not turn `varargin` into a used `fittedTrend` input if the goal is identical Octave 8 behavior; that would change results.
