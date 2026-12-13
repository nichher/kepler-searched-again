function profile_tps(input_mat, durations_hours)
% NASA's TPS (unmodified, Octave) on one star, restricted to the given trial durations, with the
% inclusive-time profile of each phase (stitching, whitening, search) printed separately.
  here = fileparts(mfilename('fullpath'));
  addpath(fullfile(fileparts(here), 'gate3b')); addpath(fileparts(here));
  kr_paths('original');
  m = fullfile(getenv('KEPLER_PIPELINE'), 'source-code', 'matlab');
  for extra = {'pdc', 'dv'}
    ps = strsplit(genpath(fullfile(m, extra{1})), pathsep);
    ps = ps(~cellfun(@isempty, regexp(ps, '[/\\]mfiles')) & cellfun(@isempty, regexp(ps, '[/\\](test|@)')));
    addpath(strjoin(ps, pathsep), '-end');
  end
  addpath(fullfile(fileparts(here), 'gate3b', 'shims'), '-begin');
  pkg load statistics; pkg load signal;
  L = load(input_mat); s = L.s;
  d = durations_hours(:)';
  % validation wants max > min; a min just below the duration rounds (to 0.5 h) onto it
  s.tpsModuleParameters.minTrialTransitPulseInHours = min(d) - 0.1 * (numel(d) == 1);
  s.tpsModuleParameters.maxTrialTransitPulseInHours = max(d);
  s.tpsModuleParameters.requiredTrialTransitPulseInHours = d;
  s = validate_tps_input_structure(s);
  obj = tpsClass(s);
  profile on; t = tic;
  [obj, h, f] = perform_quarter_stitching(obj);
  report('quarter stitching', toc(t)); profile clear; profile on; t = tic;
  [r, alerts] = compute_cdpp_time_series(obj, h, f);
  report('whitening (compute_cdpp_time_series)', toc(t)); profile clear; profile on; t = tic;
  [r, alerts] = compute_multiple_event_statistic(obj, r, alerts);
  report('search (compute_multiple_event_statistic)', toc(t)); profile off;
  for i = 1:numel(r)
    printf('result: dur %5.2f h  maxMES %8.2f  period %10.5f d  epoch %12.5f  candidate %d\n', r(i).trialTransitPulseInHours, ...
      r(i).maxMultipleEventStatistic, r(i).detectedOrbitalPeriodInDays, r(i).timeOfFirstTransitInMjd, r(i).isPlanetACandidate);
  end
end

function report(label, seconds)
  P = profile('info'); names = {P.FunctionTable.FunctionName};
  incl = walk(P.Hierarchical, zeros(1, numel(names)), []);
  self = [P.FunctionTable.TotalTime]; calls = [P.FunctionTable.NumCalls];
  printf('\n==== %s: %.1f s wall\n', label, seconds);
  [~, o] = sort(incl, 'descend');
  printf('  inclusive:\n');
  for i = o(1:min(30, end)), printf('  %8.2f s  %8d calls  %s\n', incl(i), calls(i), names{i}); end
  [~, o] = sort(self, 'descend');
  printf('  self:\n');
  for i = o(1:min(20, end)), printf('  %8.2f s  %8d calls  %s\n', self(i), calls(i), names{i}); end
end

function acc = walk(node, acc, stack)
  for i = 1:numel(node)
    id = node(i).Index;
    if ~any(stack == id), acc(id) = acc(id) + node(i).TotalTime; end
    acc = walk(node(i).Children, acc, [stack id]);
  end
end
