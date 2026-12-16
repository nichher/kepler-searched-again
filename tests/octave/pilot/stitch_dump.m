function stitch_dump(table_txt, kic, out_dir)
% Front end for the C search (tools/kr_search.cu): NASA's TPS (unmodified, under Octave, with the
% C gap-filling mex when KR_GAPFILL_MEX=1) through quarter stitching and the positive-outlier
% haircut of the first trial duration, i.e. everything compute_cdpp_time_series does before the
% per-duration whitening; dumps the whitening and de-emphasis inputs as float64 files + meta.txt.
  t0 = tic;
  here = fileparts(mfilename('fullpath'));
  octdir = fileparts(here); root = fileparts(fileparts(octdir));
  addpath(fullfile(octdir, 'gate3b')); addpath(octdir); kr_paths('original');
  nasa = getenv('KEPLER_PIPELINE');
  if isempty(nasa), nasa = fullfile(root, 'third_party', 'kepler-pipeline'); end
  m = fullfile(nasa, 'source-code', 'matlab');
  for extra = {'pdc', 'dv'}
    d = fullfile(m, extra{1}); if ~exist(d, 'dir'), continue, end
    ps = strsplit(genpath(d), pathsep);
    ps = ps(~cellfun(@isempty, regexp(ps, '[/\\]mfiles')) & cellfun(@isempty, regexp(ps, '[/\\](test|@)')));
    addpath(strjoin(ps, pathsep), '-end');
  end
  addpath(fullfile(octdir, 'gate3b', 'shims'), '-begin');
  addpath(fullfile(root, 'build', 'prefold_shims'), '-begin');   % compute_trial_transit_durations_orig
  addpath(fullfile(here, 'shims'), '-begin');                      % compute_trial_transit_durations
  kx = getenv('KR_EXTRA_PATH');   % opt-in speed shims ahead of everything (KBonus: build/mex_kbonus, tests/octave/kbonus_shims)
  if ~isempty(kx), addpath(kx, '-begin'); end
  pkg load statistics
  pkg load signal
  if ~exist(out_dir, 'dir'), mkdir(out_dir); end
  params = fullfile(nasa, 'parameters', 'tps_dv', 'Q01-to-Q17_TPS_PID_12605_pipeline_report.txt');
  s = make_tps_input(table_txt, params, kic);
  s = validate_tps_input_structure(s);
  obj = tpsClass(s);
  [obj, harmonicAll, trendAll] = perform_quarter_stitching(obj);
  t_stitch = toc(t0);
  setenv('KR_FIRST_DURATION_ONLY', '1');
  unwind_protect
    [r, alerts] = compute_cdpp_time_series(obj, harmonicAll, trendAll); %#ok<ASGLU>
  unwind_protect_cleanup
    setenv('KR_FIRST_DURATION_ONLY', '0');
  end_unwind_protect
  t_cdpp1 = toc(t0);
  o = struct(obj);
  P = o.tpsModuleParameters; T = o.tpsTargets(1); ct = o.cadenceTimes; gfp = o.gapFillParameters;
  durs = compute_trial_transit_durations(P);
  lab = get_intra_quarter_cadence_labels(ct.quarters, T.fillIndices);
  w = @(name, x) write_f64(fullfile(out_dir, name), x);
  w('flux.f64', r(1).detrendedFluxTimeSeries); w('qlabel.f64', lab);
  w('outind.f64', double(T.outlierIndicators)); w('outfill.f64', T.outlierFillValues);
  w('posout.f64', r(1).positiveOutlierIndices); w('gapidx.f64', T.gapIndices); w('fillidx.f64', T.fillIndices);
  w('outidx.f64', T.outlierIndices); w('discidx.f64', T.discontinuityIndices);
  w('deemph0.f64', ct.deemphasisParameter); w('durations.f64', durs);
  fid = fopen(fullfile(out_dir, 'meta.txt'), 'w');
  fprintf(fid, 'kic %d\nncad %d\nsr %d\ncph %.17g\ncpd %.17g\nt0mjd %.10f\nminses %d\nrho %.17g\n', ...
    kic, numel(r(1).detrendedFluxTimeSeries), P.superResolutionFactor, P.cadencesPerHour, P.cadencesPerDay, ...
    ct.midTimestamps(1), P.minSesInMesCount, P.searchPeriodStepControlFactor);
  % lag 0 of an even pulse width is at the first cadence's start (initialize_search_start_cadence_timestamp)
  fprintf(fid, 't0start_mjd %.10f\n', ct.startTimestamps(1));
  fprintf(fid, 'tweak_cad %.17g\nsafemode_days %.17g\nmax_ar_order %.17g\nmax_corr_win_x %.17g\n', ...
    P.deemphasizePeriodAfterTweakInCadences, P.deemphasizePeriodAfterSafeModeInDays, gfp.maxArOrderLimit, ...
    gfp.maxCorrelationWindowXFactor);
  fprintf(fid, 'dropout_thr %.17g\ntransit_thr %.17g\nvar_win_x %.17g\nzero_cross %d\n', ...
    P.pixelSensitivityDropoutThreshold, P.searchTransitThreshold, P.varianceWindowLengthMultiplier, ...
    P.deweightReactionWheelZeroCrossingCadences);
  fprintf(fid, 'disc_shape %d %d\nrmscdpp1 %.10g\n', size(T.discontinuityIndices, 1), size(T.discontinuityIndices, 2), r(1).rmsCdpp);
  fprintf(fid, 'seconds stitch %.1f cdpp1 %.1f total %.1f\n', t_stitch, t_cdpp1 - t_stitch, toc(t0));
  fclose(fid);
end

function write_f64(f, x)
  fid = fopen(f, 'w'); fwrite(fid, double(x(:)), 'double', 0, 'ieee-le'); fclose(fid);
end
