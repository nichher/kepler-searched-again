% Bit-identity of the OWT shim's arithmetic against NASA's (repmat + circshift) on random data.
rand('seed', 7); randn('seed', 7);
for trial = 1:3
  n = 2^14 + 37*trial; nBands = 11; filterLength = 12;
  H = complex(randn(n, nBands), randn(n, nBands)); ts = randn(n, 3);
  for iQuarter = 1:3
    X = repmat( fft(ts(:,iQuarter)), 1, nBands ) ;
    A = real( ifft( X .* H ) ) ;
    W = real( ifft( fft(ts(:,iQuarter)) .* H ) ) ;
    for iBand = 1:nBands
      shiftIndex = min( iBand, nBands-1 ) ;
      nShift = filterLength*2.^(shiftIndex-1)- 2.^(shiftIndex-1);
      a = circshift( A(:,iBand), -nShift ) ;
      s = mod(nShift, n); b = W([s+1:n, 1:s], iBand) ;
      if ~isequal(a, b), error('OWT shim differs: trial %d quarter %d band %d', trial, iQuarter, iBand); end
    end
  end
end
disp('OWT shim arithmetic: bit-identical on 3 x 3 x 11 cases');
