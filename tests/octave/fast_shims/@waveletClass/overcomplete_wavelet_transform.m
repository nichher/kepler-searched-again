function waveletCoefficients = overcomplete_wavelet_transform( waveletObject, timeSeries, doZeroPadding )
% Shim (tests/octave/fast_shims, KR_FAST_TPS=1) for NASA's @waveletClass/overcomplete_wavelet_transform.m.
% Same arithmetic, bit-identical output (local test: tests/octave/test_owt_shim.m):
%  - fft(x) .* H by broadcasting instead of repmat(fft(x), 1, nBands) .* H (same products);
%  - the per-band circular shift by indexing instead of circshift (same values);
%  - memoized: NASA's veto loop re-transforms the same flux and pulse hundreds of times per candidate
%    (compute_single_pulse_statistics); the last 6 distinct inputs (time series after extend_flux,
%    filter bank H) are compared with isequal and their coefficients reused.
% Octave profile of NASA's candidate analysis (Kepler-7, 12 h): circshift 46 s, ifft 41 s, repmat 30 s of 234 s.
persistent cacheIn cacheH cacheOut cacheNext
if ~exist( 'timeSeries', 'var' ) || isempty( timeSeries )
    timeSeries = waveletObject.extendedFluxTimeSeries ;
    doZeroPadding = false;
end
if ~exist( 'doZeroPadding', 'var' ) || isempty( doZeroPadding )
    doZeroPadding = false;
end
if isempty( waveletObject.H )
  waveletObject = set_filter_banks( waveletObject ) ;
end
quarterIdVector = waveletObject.quarterIdVector;
noiseEstimationByQuarterEnabled = waveletObject.noiseEstimationByQuarterEnabled;
H = waveletObject.H ;
nBands = size(H,2) ;
filterLength = length(waveletObject.h0) ;
timeSeries = extend_flux( timeSeries, false(size(quarterIdVector)), [], ...
    noiseEstimationByQuarterEnabled, quarterIdVector, doZeroPadding ) ;
if isempty(cacheNext), cacheIn = cell(1,6); cacheH = cell(1,6); cacheOut = cell(1,6); cacheNext = 1; end
for k = 1:6
  if ~isempty(cacheIn{k}) && isequal(size(cacheIn{k}), size(timeSeries)) && isequal(cacheIn{k}, timeSeries) ...
      && isequal(cacheH{k}, {H, filterLength}) && isequal(class(cacheIn{k}), class(timeSeries))
    waveletCoefficients = cacheOut{k};
    return
  end
end
nQuarters = size(timeSeries,2);
n = size(timeSeries,1);
waveletCoefficients = -1 * ones(n,nBands,nQuarters);
for iQuarter = 1:nQuarters
    W = real( ifft( fft(timeSeries(:,iQuarter)) .* H ) ) ;
    for iBand = 1:nBands
        shiftIndex = min( iBand, nBands-1 ) ;
        nShift = filterLength*2.^(shiftIndex-1)- 2.^(shiftIndex-1);
        s = mod(nShift, n);                                  % circshift(v, -nShift) == v([s+1:n, 1:s])
        waveletCoefficients(:,iBand,iQuarter) = W([s+1:n, 1:s], iBand) ;
    end
end
cacheIn{cacheNext} = timeSeries; cacheH{cacheNext} = {H, filterLength}; cacheOut{cacheNext} = waveletCoefficients;
cacheNext = mod(cacheNext, 6) + 1;
return
