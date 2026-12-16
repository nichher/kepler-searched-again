function whitenedTimeSeries = apply_whitening_to_time_series( waveletObject, timeSeries, doZeroPadding )
% Shim (tests/octave/fast_shims, KR_FAST_TPS=1) for NASA's @waveletClass/apply_whitening_to_time_series.m:
% NASA's code unchanged, memoized. compute_robust_statistic re-whitens the same flux with the same
% coefficients for every candidate; the last 4 distinct inputs (time series after extend_flux, whitening
% coefficients, filter banks H and G, h0, quarter ids, noise-by-quarter flag) are compared with isequal and
% the whitened series reused. Identical output by construction.
persistent cKey cOut cNext
quarterIdVector = waveletObject.quarterIdVector;
noiseEstimationByQuarterEnabled = waveletObject.noiseEstimationByQuarterEnabled;
if ~exist( 'timeSeries', 'var' ) || isempty( timeSeries )
    timeSeries = waveletObject.extendedFluxTimeSeries ;
    doZeroPadding = false;
end
if ~exist( 'doZeroPadding', 'var' ) || isempty( doZeroPadding )
    doZeroPadding = false;
end
timeSeries = extend_flux( timeSeries, false(size(quarterIdVector)), [], ...
    noiseEstimationByQuarterEnabled, quarterIdVector, doZeroPadding ) ;
if isempty( waveletObject.whiteningCoefficients )
    error( 'waveletClass:apply_whitening_to_time_series:whiteningCoeffsUndefined', ...
        'apply_whitening_to_time_series: whitening coefficients undefined' ) ;
end
if isempty( waveletObject.H )
    waveletObject = set_filter_banks( waveletObject ) ;
end
key = {timeSeries, waveletObject.whiteningCoefficients, waveletObject.H, waveletObject.G, ...
       waveletObject.h0, quarterIdVector, noiseEstimationByQuarterEnabled};
if isempty(cNext), cKey = cell(1,4); cOut = cell(1,4); cNext = 1; end
for k = 1:4
  if ~isempty(cKey{k}) && isequal(cKey{k}, key)
    whitenedTimeSeries = cOut{k};
    return
  end
end
waveletCoefficients = overcomplete_wavelet_transform( waveletObject, timeSeries ) ;
waveletCoefficients = waveletCoefficients .* sqrt( waveletObject.whiteningCoefficients ) ;
whitenedTimeSeries = reconstruct_time_series_from_wavelets( waveletObject, ...
    waveletCoefficients ) ;
whitenedTimeSeries = extract_flux( whitenedTimeSeries, quarterIdVector, noiseEstimationByQuarterEnabled );
cKey{cNext} = key; cOut{cNext} = whitenedTimeSeries; cNext = mod(cNext, 4) + 1;
return
