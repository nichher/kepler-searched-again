## Most likely cause: a 5-parameter declaration called with 6 arguments

Contrary to the premise, the supplied `fill_outliers.m` declares **five** inputs, not six:

```matlab
% common/mfiles/wavelet/@waveletClass/private/fill_outliers.m:1-3
function [outlierFillValues, outlierIndicators, fittedTrend] = fill_outliers( ...
    flux, outlierIndicators, gapFillParametersStruct, quarterIdVector, ...
    noiseEstimationByQuarterEnabled)
```

The only supplied call passes six, the sixth being `fittedTrend`:

```matlab
% common/mfiles/wavelet/@waveletClass/augment_outlier_vectors.m:123-125
    [outlierFillValuesFull, outlierIndicatorsFull, fittedTrend] = fill_outliers( ...
        flux, outlierIndicatorsFull, gapFillParametersStruct, quarterIdVector, ...
        noiseEstimationByQuarterEnabled, fittedTrend );
```

That sixth argument is clearly intentional. The caller normalises it to `[]` when absent:

```matlab
% augment_outlier_vectors.m:103-105
if ~exist('fittedTrend', 'var')
    fittedTrend = [];
end
```

and the callee body already uses a variable of exactly that name as though it were an input:

```matlab
% fill_outliers.m:73-75
    if exist( 'fittedTrend', 'var' ) && ~isempty( fittedTrend )
        filledFlux = fill_short_gaps(flux, outlierIndicators, [], 0, ...
            gapFillParametersStruct,[], fittedTrend ) ;
```

So the author evidently intended an optional sixth input, `fittedTrend`, but omitted it from the function declaration. Octave 11 now rejects the call at entry; Octave 8.4 evidently tolerated/bypassed the excess-argument check on this private-function path — whether through its general m-file handling or its old `@class` private-function lookup cannot be distinguished from these files, and does not matter: the 6>5 mismatch is sufficient to produce the error.

## Ruling out the alternatives

**A nested/subfunction call inside `fill_outliers.m`.** There is none: `fill_outliers.m` contains a single function. Its calls are `get_quarter_lengths` at line 59 and `fill_short_gaps` at lines 67, 74 and 77. The stack trace names `fill_outliers` itself, with `augment_outlier_vectors at line 123` as its immediate caller and no intervening `fill_outliers` frame at line 59/67/74/77 — i.e. failure is at entry to `fill_outliers`, before its body executes. The `fill_short_gaps` calls are also correctly counted against its seven-input declaration (`fill_short_gaps.m:124-127`): the calls at `fill_outliers.m:67-69` and `:74-75` pass 7 arguments, and `:77-78` passes 6.

**Subfunctions in `fill_short_gaps.m`.** Their declarations and calls match: `compute_autocorrelation_window_size(timeSeries, threshold, indexUnavailable)` at lines 520-521, called with 3 at lines 213-214/216-217; `assess_giant_transit_association` with 4 at lines 540-542, called with 4 at lines 266-268; `compute_lags(sampleIndex, indexOfAvailable, nTimeSteps)` at line 618, called with 3 at lines 284 and 392. In any case, such a failure would show those names and a `fill_short_gaps` frame in the stack.

**In-source argument-count checks.** None of the three files contains `nargin`, `narginchk`, `inputParser` or `validateattributes`. The nearest item is `nargout` in `fill_short_gaps.m:173`, downstream of a successful `fill_outliers` entry. The `exist(...,'var')` tests (e.g. `fill_outliers.m:73`, `augment_outlier_vectors.m:90,103,111`) do not validate counts — line 73 is precisely how the omitted optional argument was meant to be detected.

**`varargin`/`varargout`.** None appears in any file, so nothing made the function variadic-tolerant.

**@class/private dispatch or a new builtin shadowing the name.** The call passes no `waveletObject`; it is an ordinary call to a private function from a method of its class. A dispatch change in Octave 11 may be *why* validation now reaches this call, but it is not needed to explain the failure: whichever correct private file is resolved, it declares five inputs and is called with six. `fill_outliers`, `fill_short_gaps` and `get_quarter_lengths` are project-specific names, the user confirms a single `fill_outliers.m` exists, and a shadowed builtin would not explain the body's expectation of a sixth `fittedTrend` argument.

## Smallest workaround

Add the already-referenced optional sixth parameter to the declaration:

```diff
--- a/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m
+++ b/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m
@@ -1,3 +1,3 @@
 function [outlierFillValues, outlierIndicators, fittedTrend] = fill_outliers( ...
     flux, outlierIndicators, gapFillParametersStruct, quarterIdVector, ...
-    noiseEstimationByQuarterEnabled)
+    noiseEstimationByQuarterEnabled, fittedTrend)
```

This preserves Octave 8 behaviour: a five-argument call leaves `fittedTrend` undefined, so the `exist(...,'var')` test at line 73 still takes the recompute branch at lines 77-78; the `augment_outlier_vectors` call with `fittedTrend = []` likewise takes that branch; a non-empty trend now binds to the variable the body at lines 73-75 was already written to consume. The per-quarter branch is unaffected, since line 56 overwrites `fittedTrend` with zeros before use.
