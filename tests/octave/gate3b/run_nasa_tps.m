function out = run_nasa_tps(input_mat, which_code)
% The science calls of NASA's tps_matlab_controller, without its Java/metrics plumbing:
% validate -> tpsClass -> perform_quarter_stitching -> compute_cdpp_time_series ->
% compute_multiple_event_statistic. NASA logic is not modified; Octave gaps are shimmed.
  if nargin < 2, which_code = 'original'; end
  here = fileparts(mfilename('fullpath'));
  addpath(fileparts(here)); kr_paths(which_code);
  nasa = getenv('KEPLER_PIPELINE');
  if isempty(nasa), nasa = fullfile(fileparts(fileparts(fileparts(here))), 'third_party', 'kepler-pipeline'); end
  m = fullfile(nasa, 'source-code', 'matlab');
  for extra = {'pdc', 'dv'}                         % helpers TPS borrows from other modules (appended: TPS/common win)
    d = fullfile(m, extra{1}); if ~exist(d, 'dir'), continue, end
    ps = strsplit(genpath(d), pathsep);
    ps = ps(~cellfun(@isempty, regexp(ps, '[/\\]mfiles')) & cellfun(@isempty, regexp(ps, '[/\\](test|@)')));
    addpath(strjoin(ps, pathsep), '-end');
  end
  addpath(fullfile(here, 'shims'), '-begin');
  pkg load statistics
  pkg load signal
  L = load(input_mat); tpsInputStruct = L.s;
  t = tic;
  if ~isempty(getenv('KR_TPS_DURATIONS'))                  % test runs: a subset of trial durations (hours)
    tpsInputStruct.tpsModuleParameters.minTrialTransitPulseInHours = -1;   % then NASA uses exactly this list
    tpsInputStruct.tpsModuleParameters.maxTrialTransitPulseInHours = -1;
    tpsInputStruct.tpsModuleParameters.requiredTrialTransitPulseInHours = str2num(getenv('KR_TPS_DURATIONS'))(:);
  end
  fprintf('TPS: validating input\n');
  tpsInputStruct = validate_tps_input_structure(tpsInputStruct);
  fprintf('TPS: tpsClass\n');
  obj = tpsClass(tpsInputStruct);
  fprintf('TPS: quarter stitching\n');
  [obj, harmonicTimeSeriesAll, fittedTrendAll] = perform_quarter_stitching(obj);
  fprintf('TPS: CDPP / whitening (%.0f s so far)\n', toc(t));
  [tpsResults, alerts, whitenedFlux] = compute_cdpp_time_series(obj, harmonicTimeSeriesAll, fittedTrendAll);
  out.tpsResults_cdpp = tpsResults; out.whitenedFlux = whitenedFlux;
  fprintf('TPS: search (%.0f s so far)\n', toc(t));
  prof = strcmp(getenv('KR_OCT_PROFILE'), '1');
  if prof, profile clear; profile on; end
  [tpsResults, alerts] = compute_multiple_event_statistic(obj, tpsResults, alerts);
  if prof
    profile off; P = profile('info');
    fprintf('PROFILE (search)\n');
    txt = evalc('profshow(P, 45)');
    lines = strsplit(txt, "\n");
    for i = 1:numel(lines), fprintf('PROFILE %s\n', lines{i}); end
    T = P.FunctionTable; [~, o] = sort([T.TotalTime], 'descend');
    for i = o(1:min(45, numel(o))), fprintf('PROFILE-TOTAL %-60s %9.2f %10d\n', T(i).FunctionName, T(i).TotalTime, T(i).NumCalls); end
    for nm = {'circshift', 'repmat', 'ifft', 'fft', 'fill_short_gaps', 'sum'}
      i = find(strcmp({T.FunctionName}, nm{1}), 1);
      if ~isempty(i) && isfield(T, 'Parents') && ~isempty(T(i).Parents)
        fprintf('PROFILE-CALLERS %s: %s\n', nm{1}, strjoin({T(T(i).Parents).FunctionName}, ', '));
      end
    end
  end
  out.tpsResults = tpsResults; out.alerts = alerts;
  fprintf('TPS: done in %.0f s\n', toc(t));
end
