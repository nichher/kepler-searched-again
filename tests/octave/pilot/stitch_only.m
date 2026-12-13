function T = stitch_only(table_txt, kic)
% NASA TPS through perform_quarter_stitching only (for checking the gap-filling port).
  here = fileparts(mfilename('fullpath'));
  octdir = fileparts(here);
  addpath(fullfile(octdir, 'gate3b')); addpath(octdir); kr_paths('original');
  nasa = getenv('KEPLER_PIPELINE');
  if isempty(nasa), nasa = fullfile(fileparts(fileparts(octdir)), 'third_party', 'kepler-pipeline'); end
  m = fullfile(nasa, 'source-code', 'matlab');
  for extra = {'pdc', 'dv'}
    d = fullfile(m, extra{1}); if ~exist(d, 'dir'), continue, end
    ps = strsplit(genpath(d), pathsep);
    ps = ps(~cellfun(@isempty, regexp(ps, '[/\\]mfiles')) & cellfun(@isempty, regexp(ps, '[/\\](test|@)')));
    addpath(strjoin(ps, pathsep), '-end');
  end
  addpath(fullfile(octdir, 'gate3b', 'shims'), '-begin');
  pkg load statistics
  pkg load signal
  params = fullfile(nasa, 'parameters', 'tps_dv', 'Q01-to-Q17_TPS_PID_12605_pipeline_report.txt');
  s = make_tps_input(table_txt, params, kic);
  s = validate_tps_input_structure(s);
  obj = tpsClass(s);
  t0 = tic;
  obj = perform_quarter_stitching(obj);
  fprintf('stitching %.1f s, fill_short_gaps resolves to %s\n', toc(t0), which('fill_short_gaps'));
  o = struct(obj); T = o.tpsTargets(1);
end
