function kr_paths(which_code)
% Put NASA's TPS code (original) or the fixed copies first on the path.
% which_code: 'original' | 'fixed'
  here = fileparts(mfilename('fullpath'));
  root = fileparts(fileparts(here));
  nasa = getenv('KEPLER_PIPELINE');
  if isempty(nasa), nasa = fullfile(root, 'third_party', 'kepler-pipeline'); end
  m = fullfile(nasa, 'source-code', 'matlab');
  warning('off', 'all');
  addpath(genpath(fullfile(m, 'common', 'mfiles')));
  addpath(fullfile(m, 'tps', 'search', 'mfiles'));
  addpath(fullfile(root, 'build', 'mex'));
  if strcmp(getenv('KR_FAST_MEX'), '1')                  % identical O(n log n) median_filter
    addpath(fullfile(root, 'build', 'mex_fast'), '-begin');
  end
  if strcmp(getenv('KR_GAPFILL_MEX'), '1')               % C port of fill_short_gaps (src/gapfill.c)
    addpath(fullfile(root, 'build', 'mex_gapfill'), '-begin');
  end
  if strcmp(getenv('KR_FAST_TPS'), '1')                  % C versions of NASA's slowest Octave loops (same arithmetic)
    % NASA's @waveletClass/private helpers are visible only to files in a folder named @waveletClass that
    % has them as its private/: link them into the shim's class folder (Octave follows the link).
    pv = fullfile(here, 'fast_shims', '@waveletClass', 'private');
    if ~exist(pv, 'dir')
      % made under a unique name and renamed into place (rename is atomic: parallel runs never see a half link;
      % pilot_pod_run.sh makes it before starting stars, this is for local runs)
      tmp = sprintf('%s.tmp%d', pv, getpid());
      system(sprintf('ln -sfn "%s" "%s" && mv -T "%s" "%s"', ...
        fullfile(m, 'common', 'mfiles', 'wavelet', '@waveletClass', 'private'), tmp, tmp, pv));
    end
    if ~exist(fullfile(pv, 'extend_flux.m'), 'file') && isempty(dir(fullfile(pv, '*.m')))
      error('kr_paths: %s does not point at NASA''s @waveletClass/private helpers', pv);
    end
    addpath(fullfile(here, 'fast_shims'), '-begin');
    addpath(fullfile(root, 'build', 'mex_gpu'), '-begin');
  end
  if strcmp(getenv('KR_GPU_FOLD'), '1')                  % fold_periods on the GPU (src/mex/fold_periods_gpu.c)
    addpath(fullfile(root, 'build', 'mex_gpu'), '-begin');
  end
  addpath(fullfile(here, 'shims'), '-begin');            % Octave stand-ins (robustfit)
  if strcmp(which_code, 'fixed')
    addpath(fullfile(root, 'build', 'fixed', 'matlab'), '-begin');
  else
    rmpath_quiet(fullfile(root, 'build', 'fixed', 'matlab'));
  end
end
function rmpath_quiet(p)
  if any(strcmp(p, strsplit(path, pathsep))), rmpath(p); end
end
