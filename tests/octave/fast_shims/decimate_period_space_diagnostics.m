% Shim (tests/octave/fast_shims, KR_FAST_TPS=1) for NASA's decimate_period_space_diagnostics.m.
% NASA calls knnsearch(possiblePeriodsInCadences, periodSamples) on ~4e6 periods x ~1e5 samples;
% Octave's statistics package does that by brute force (~5e11 distance evaluations, 10-30 min per
% duration), MATLAB with a kd-tree. The period list is sorted ascending (compute_search_periods), so
% the nearest neighbour is found by binary search: identical result, ties (equidistant) go to the lower
% index. Outputs are diagnostics only (period-space MES estimates), not used by detection or vetoes.
% Falls back to NASA's code if the period list is not sorted.
function [decimatedMeanMesEstimate, decimatedValidPhaseSpaceFraction, ...
    decimatedPeriodsInCadences] = decimate_period_space_diagnostics( ...
    meanMesEstimate, validPhaseSpaceFraction, possiblePeriodsInCadences, ...
    nCadences, decimationFactor )
if ( length(meanMesEstimate) < 0.5 * nCadences  || decimationFactor <= 1)
    decimatedMeanMesEstimate = meanMesEstimate;
    decimatedValidPhaseSpaceFraction = validPhaseSpaceFraction;
    decimatedPeriodsInCadences = possiblePeriodsInCadences;
    return;
end
if ~isequal( length(meanMesEstimate), length(validPhaseSpaceFraction), ...
        length(possiblePeriodsInCadences) )
    error('tps:decimatePeriodSpaceDiagnostics:vectorLengthsNotEqual', ...
        'Input vectors have different lenght!');
end
P = possiblePeriodsInCadences(:);
if any(diff(P) < 0)
  error('decimate_period_space_diagnostics shim: periods not sorted');
end
periodSamples = linspace( min(P), max(P), round(length(P) / decimationFactor) );
periodSamples = periodSamples(:);
lo = lookup(P, periodSamples);                 % last index with P(lo) <= q (0 if q < P(1))
lo(lo < 1) = 1;
hi = min(lo + 1, numel(P));
pick_hi = abs(P(hi) - periodSamples) < abs(periodSamples - P(lo));
periodIndices = lo; periodIndices(pick_hi) = hi(pick_hi);
periodIndices = unique(periodIndices);
decimatedMeanMesEstimate = meanMesEstimate( periodIndices );
decimatedValidPhaseSpaceFraction = validPhaseSpaceFraction( periodIndices );
decimatedPeriodsInCadences = possiblePeriodsInCadences( periodIndices );
return
