function s = socRandStreamManagerClass(csciName, keplerIds, paramStruct)
% Octave stand-in for NASA's socRandStreamManagerClass (MATLAB RandStream does not exist in
% Octave). A struct of function handles: Octave cannot dot-call classdef methods from inside
% old-style @class methods (quarterStitchingClass does this). As NASA's contract: each target
% has its own stream that resumes where it left off; the caller's state is saved on the first
% switch and restored by restore_default. Sequences differ from MATLAB's (not bit-identical).
  csci = {'PDQ';'CAL';'PA';'PDC';'TPS';'DV';'PPA';'FC';'GAR';'TAD'};
  if nargin < 1, csciName = 'TPS'; end
  idx = find(strcmpi(csciName, csci), 1); if isempty(idx), error('unknown CSCI %s', csciName); end
  off = 0; if nargin >= 3 && isfield(paramStruct, 'seedOffset'), off = paramStruct.seedOffset; end
  if nargin >= 2, kr_streams('reset', [idx, off]); end   % NASA seed: mod(csciIndex + 10*keplerId + seedOffset, 2^32)
  s.get_default_param_struct = @() struct('seedOffset', 0);
  s.set_default     = @(keplerId) kr_streams('set', double(keplerId));
  s.restore_default = @() kr_streams('restore');
  s.get_stream      = @(keplerId) keplerId;
  s.reset_streams   = @(varargin) kr_streams('reset');
  if nargin >= 2, s.keplerIds = keplerIds(:); else, s.keplerIds = []; end
end
