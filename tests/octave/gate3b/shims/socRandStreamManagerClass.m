function s = socRandStreamManagerClass(csciName, keplerIds, paramStruct)
% Octave stand-in for NASA's socRandStreamManagerClass (MATLAB RandStream does not exist in
% Octave). A struct of function handles: Octave cannot dot-call classdef methods from inside
% old-style @class methods (quarterStitchingClass does this). As NASA's contract: each target
% has its own stream that resumes where it left off; the caller's state is saved on the first
% switch and restored by restore_default. Sequences differ from MATLAB's (not bit-identical).
  kr_streams('reset');
  s.get_default_param_struct = @() struct('seedOffset', 0);
  s.set_default     = @(keplerId) kr_streams('set', double(keplerId));
  s.restore_default = @() kr_streams('restore');
  s.get_stream      = @(keplerId) keplerId;
  s.reset_streams   = @(varargin) kr_streams('reset');
  if nargin >= 2, s.keplerIds = keplerIds(:); else, s.keplerIds = []; end
end
