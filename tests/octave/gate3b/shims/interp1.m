function varargout = interp1(varargin)
% Octave stand-in giving interp1 MATLAB's default extrapolation: for 'spline', 'pchip', 'cubic' and
% 'makima' MATLAB extrapolates when no extrapolation argument is given, Octave returns NA. NASA's
% piecewise_robustfit_timeseries relies on it (interp1(..., 'spline') over gaps): under plain Octave a
% light curve that ends in a gap gets an NA trend, NA gap fills, and then an all-NA stitched flux
% (Kepler-16 failed this way in set_extended_flux). 'cubic' extrapolates as in the MATLAB NASA used (then
% the same as pchip); since R2020b MATLAB's 'cubic' is cubic convolution with no default extrapolation.
% NASA's only 'cubic' call is spacecraft pointing code outside TPS. Everything else goes to Octave's interp1, bound
% when this file is first called with its own folder taken off the path.
  % The handle is kept in a global: rmpath/addpath of this folder clear this file's persistent
  % variables in Octave, so a persistent cache was rebuilt on every call (207 path changes per
  % duration in a profile, ~12 s).
  global KR_INTERP1_ORIG
  if isempty(KR_INTERP1_ORIG)
    d = fileparts(mfilename('fullpath'));
    rmpath(d); KR_INTERP1_ORIG = @interp1; addpath(d, '-begin');
  end
  orig = KR_INTERP1_ORIG;
  args = varargin;
  nnum = find(cellfun(@ischar, args), 1);
  if ~isempty(nnum)
    method = lower(args{nnum});
    if any(strcmp(method, {'spline', 'pchip', 'cubic', '*spline', '*pchip', '*cubic', 'makima'})) && numel(args) == nnum
      args{end + 1} = 'extrap';
    end
  end
  [varargout{1:max(1, nargout)}] = orig(args{:});
end
