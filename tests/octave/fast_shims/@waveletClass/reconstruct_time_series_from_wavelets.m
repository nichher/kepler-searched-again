function reconstructedTimeSeries = reconstruct_time_series_from_wavelets( waveletObject, ...
    waveletCoefficients )
% Shim (tests/octave/fast_shims, KR_FAST_TPS=1) for NASA's @waveletClass/reconstruct_time_series_from_wavelets.m.
% Same arithmetic in the same order (per-band fft/ifft, accumulation band by band); the two circshift
% copies per band are replaced by indexing (same values). Bit-identical (tests/octave/test_owt_shim_object.m).
  if isempty( waveletObject.G )
      waveletObject = set_filter_banks( waveletObject ) ;
  end
  if ~isequal( size(waveletObject.G), size(waveletCoefficients(:,:,1)) )
      error('waveletClass:reconstruct_time_series_from_wavelets:waveletSizeInvalid', ...
          'reconstruct_time_series_from_wavelets: size of waveletCoefficients invalid') ;
  end
  if waveletObject.noiseEstimationByQuarterEnabled
      [~,~,nQuarters] = get_quarter_lengths( waveletObject.quarterIdVector );
  else
      nQuarters = 1;
  end
  n = size(waveletCoefficients,1);
  reconstructedTimeSeries = zeros( n, nQuarters ) ;
  nBands                  = size( waveletCoefficients, 2 ) ;
  filterLength            = length( waveletObject.h0 ) ;
  G = waveletObject.G;
  b = mod(filterLength-1, n); back = [n-b+1:n, 1:n-b];      % circshift(y, filterLength-1) == y(back)
for iQuarter = 1:nQuarters
    for iBand = 1:nBands
        iFactor = min(iBand,nBands-1) ;
        iShift = filterLength*2^(iFactor-1) - 2^(iFactor-1) ;
        s = mod(iShift, n);                                     % circshift(v, -iShift) == v([s+1:n, 1:s])
        x = waveletCoefficients([s+1:n, 1:s],iBand,iQuarter) ;
        X = fft( x ) ;
        y = real( ifft( X.* G(:,iBand) ) ) ;
        reconstructedTimeSeries(:,iQuarter) = reconstructedTimeSeries(:,iQuarter) + ...
            y(back) *2^-iFactor ;
    end
end
return
