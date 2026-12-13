function f = fcnchk(f, varargin)
% Octave stand-in for MATLAB's (deprecated) fcnchk: accept a handle or a function name.
  if ischar(f), f = str2func(f); end
end
