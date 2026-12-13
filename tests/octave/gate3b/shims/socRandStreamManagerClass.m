function s = socRandStreamManagerClass(csciName, keplerIds, paramStruct)
% Octave stand-in for NASA's socRandStreamManagerClass (MATLAB RandStream does not exist in
% Octave). A struct of function handles rather than a classdef: Octave cannot dot-call
% classdef methods from inside old-style @class methods (quarterStitchingClass does this).
% Same interface: socRandStreamManagerClass.get_default_param_struct(), obj.set_default(id),
% obj.restore_default(), obj.get_stream(id). Per-target seeding is reproducible, but the
% sequences differ from MATLAB's, so gap-fill noise is not bit-identical to SOC runs.
  s.get_default_param_struct = @() struct('seedOffset', 0);
  s.set_default     = @(keplerId) kr_seed(double(keplerId));
  s.restore_default = @() kr_seed(5489);
  s.get_stream      = @(keplerId) keplerId;
  s.reset_streams   = @(varargin) [];
  if nargin >= 2, s.keplerIds = keplerIds(:); else, s.keplerIds = []; end
end
