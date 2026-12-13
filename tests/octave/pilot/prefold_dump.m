function prefold_dump(table_txt, kic, out_dir)
% Pilot / production front end: NASA's TPS (unmodified, under Octave) for one star up to the
% folding inputs, i.e. exactly what compute_multiple_event_statistic hands to the first
% fold_statistics_at_trial_periods call for each trial duration:
%   validate -> tpsClass -> perform_quarter_stitching -> compute_cdpp_time_series ->
%   detect_pixel_sensitivity_dropouts -> initialize_deemphasis_weights -> populate_deemphasis_weight
%   -> apply_deemphasis_weights(corrHiRes, normHiRes, weightSuperResolution)
% Writes <out_dir>/dNN_corr.f32 and dNN_norm.f32 (float32, super-resolution; norm is squared, as
% NASA's fold_periods.c does before folding) and meta.txt.
% The GPU fold (tools/fold_star.cu) replaces NASA's fold; vetoes are not run.
  t0 = tic;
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
  if ~exist(out_dir, 'dir'), mkdir(out_dir); end
  params = fullfile(nasa, 'parameters', 'tps_dv', 'Q01-to-Q17_TPS_PID_12605_pipeline_report.txt');
  s = make_tps_input(table_txt, params, kic);
  s = validate_tps_input_structure(s);
  obj = tpsClass(s);
  [obj, harmonicAll, trendAll] = perform_quarter_stitching(obj);
  t_stitch = toc(t0);
  [r, alerts] = compute_cdpp_time_series(obj, harmonicAll, trendAll); %#ok<ASGLU>
  t_cdpp = toc(t0);
  o = struct(obj);
  P = o.tpsModuleParameters; T = o.tpsTargets(1); ct = o.cadenceTimes; gfp = o.gapFillParameters;
  zc = [];
  if P.deweightReactionWheelZeroCrossingCadences
    zcc = load_zero_crossing_cadence_list();
    zc = find(ismember(ct.cadenceNumbers, zcc));
  end
  dropout = detect_pixel_sensitivity_dropouts(obj, r);
  t_drop = toc(t0);
  SR = P.superResolutionFactor;
  fid = fopen(fullfile(out_dir, 'meta.txt'), 'w');
  fprintf(fid, 'kic %d\nncad %d\nsr %d\ncph %.17g\ncpd %.17g\nt0mjd %.10f\nminses %d\nrho %.17g\n', ...
    kic, numel(r(1).correlationTimeSeries), SR, P.cadencesPerHour, P.cadencesPerDay, ...
    ct.midTimestamps(1), P.minSesInMesCount, P.searchPeriodStepControlFactor);
  for k = 1:numel(r)
    [wSR, w, dp] = initialize_deemphasis_weights(T, ct.deemphasisParameter, P, gfp, ...
      r(k).positiveOutlierIndices, find(dropout(:, 1)), zc(:)); %#ok<ASGLU>
    tr = r(k); tr.deemphasisParameter = dp;
    tr = populate_deemphasis_weight(tr, SR);
    [c, n] = apply_deemphasis_weights(tr.correlationTimeSeriesHiRes, tr.normalizationTimeSeriesHiRes, ...
      tr.deemphasisWeightSuperResolution);
    tag = sprintf('d%02d', k);
    write_f32(fullfile(out_dir, [tag '_corr.f32']), c);
    write_f32(fullfile(out_dir, [tag '_norm.f32']), n .^ 2);   % NASA's fold_periods mex squares it
    [nValid, span] = compute_duty_cycle(tr.deemphasisWeight);
    fprintf(fid, 'dur %s %.17g rmscdpp %.10g nvalid %d span %d\n', tag, r(k).trialTransitPulseInHours, ...
      r(k).rmsCdpp, nValid, span);
  end
  fprintf(fid, 'seconds stitch %.1f cdpp %.1f dropouts %.1f total %.1f\n', t_stitch, t_cdpp - t_stitch, ...
    t_drop - t_cdpp, toc(t0));
  fclose(fid);
end

function write_f32(f, x)
  fid = fopen(f, 'w'); fwrite(fid, single(x(:)), 'single', 0, 'ieee-le'); fclose(fid);
end
