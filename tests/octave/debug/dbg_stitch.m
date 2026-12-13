function dbg_stitch(input_mat)
% Run NASA's quarter stitching on one star with a non-finite-value check after every step.
% NASA's code is not modified: a copy of @quarterStitchingClass with check calls inserted into
% perform_quarter_stitching.m is put first on the path.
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
  src = fullfile(m, 'tps', 'search', 'mfiles', '@quarterStitchingClass');
  dbg = fullfile(tempdir, 'kr_dbg_stitch'); cls = fullfile(dbg, '@quarterStitchingClass');
  if exist(dbg, 'dir'), confirm_recursive_rmdir(false); rmdir(dbg, 's'); end
  mkdir(cls); copyfile(fullfile(src, '*'), cls);
  f = fullfile(cls, 'perform_quarter_stitching.m'); t = fileread(f);
  steps = {'median_correct_time_series', 'correct_attitude_tweak_discontinuities', 'remove_phase_shifting_harmonics', ...
           'detrend_edges_of_data_blocks', 'undo_median_normalization', 'fill_gaps_in_time_series'};
  for k = 1:numel(steps)   % after each "quarterStitchingObject = step( quarterStitchingObject ) ;" insert a check
    t = regexprep(t, ['(quarterStitchingObject\s*=\s*' steps{k} '\(\s*quarterStitchingObject\s*\)\s*;)'], ...
                  ['$1 kr_check_finite(quarterStitchingObject, ''' steps{k} ''');']);
  end
  fid = fopen(f, 'w'); fputs(fid, t); fclose(fid);
  % finer checks inside fill_gaps_in_time_series: after each of its three stages, and per data segment
  g = fullfile(cls, 'fill_gaps_in_time_series.m'); t = fileread(g);
  for stage = {'fill_intra_quarter_gaps', 'fill_long_quarter_gaps', 'fill_inter_quarter_gaps'}
    t = regexprep(t, ['(\n\s*target = ' stage{1} '\([^\n]*\) ;)'], ['$1 kr_chk(target.values, ''' stage{1} ''', iTarget);']);
  end
  t = regexprep(t, '(\n\s*)(gapIndicators = gapIndicators \| longDataGapIndicators ;)', ...
      ['$1kr_chk(timeSeriesWithGapsFilled, sprintf(''  segment %d gaps filled'', iSegment), segmentStart);', ...
       '$1kr_chk(timeSeriesWithOutliersFilled, sprintf(''  segment %d outliers filled'', iSegment), segmentStart);$1$2']);
  fid = fopen(g, 'w'); fputs(fid, t); fclose(fid);
  fid = fopen(fullfile(dbg, 'kr_chk.m'), 'w');
  fputs(fid, sprintf(['function kr_chk(v, label, offset)\n', ...
    '  bad = find(~isfinite(v));\n', ...
    '  if isempty(bad), return, end\n', ...
    '  printf(''  [chk] %%-34s %%d non-finite of %%d (first at %%s, offset %%d)\\n'', label, numel(bad), numel(v), ...\n', ...
    '         mat2str(bad(1:min(6, end))''), offset);\n', 'end\n']));
  fclose(fid);
  fid = fopen(fullfile(cls, 'kr_check_finite.m'), 'w');
  fputs(fid, sprintf(['function kr_check_finite(obj, label)\n', ...
    '  ts = get_time_series_struct(obj);\n', ...
    '  for i = 1:numel(ts)\n', ...
    '    v = ts(i).values; bad = find(~isfinite(v));\n', ...
    '    printf(''  [check] after %%-40s target %%d: %%d non-finite of %%d'', label, i, numel(bad), numel(v));\n', ...
    '    if ~isempty(bad), printf('' (first %%s)'', mat2str(bad(1:min(8, end))'')); end\n', ...
    '    if isfield(ts, ''outlierFillValues'') && ~isempty(ts(i).outlierFillValues)\n', ...
    '      printf(''; outlier fills non-finite: %%d'', sum(~isfinite(ts(i).outlierFillValues))); end\n', ...
    '    printf(''\\n'');\n', ...
    '  end\n', 'end\n']));
  fclose(fid);
  addpath(dbg, '-begin');
  L = load(input_mat); s = validate_tps_input_structure(L.s);
  printf('input: %d cadences, non-finite flux at %d cadences (gaps %d)\n', numel(s.tpsTargets(1).fluxValue), ...
         sum(~isfinite(s.tpsTargets(1).fluxValue)), numel(s.tpsTargets(1).gapIndices));
  obj = tpsClass(s);
  [obj, harmonicAll, trendAll] = perform_quarter_stitching(obj);
  o = struct(obj); T = o.tpsTargets(1);
  printf('stitched: non-finite flux %d, harmonics %d, fitted trend %d, outlier fills %d\n', sum(~isfinite(T.fluxValue)), ...
         sum(~isfinite(harmonicAll(:))), sum(~isfinite(trendAll(:))), sum(~isfinite(T.outlierFillValues)));
end
