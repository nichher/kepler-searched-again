function dump_golden(input_mat, out_dir)
% Golden data for the C whitening port (src/whiten.c, checked by tools/whiten_golden.c).
% Runs NASA's TPS unmodified under Octave on one star through compute_cdpp_time_series and writes
% raw little-endian float64 files to out_dir:
%   in_qlabel, in_outind, in_outfill  quarter labels and outlier vectors after quarter stitching
%   flux_stitched, flux_final         flux before / after the positive-outlier haircut
%   whitened_flux, pos_outliers       apply_whitening_to_time_series at 1.5 h; haircut cadences
%   dNN_{extflux,wcoef,corrhr,normhr} per trial duration, and manifest.txt
% NASA's median_filter mex is used unless KR_FAST_MEX=1 (build/mex_fast, proven identical).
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
  if ~exist(out_dir, 'dir'), mkdir(out_dir); end
  w = @(name, x) write_f64(fullfile(out_dir, name), x);
  L = load(input_mat); s = validate_tps_input_structure(L.s);
  obj = tpsClass(s);
  t = tic;
  [obj, harmonicAll, trendAll] = perform_quarter_stitching(obj);
  fprintf('quarter stitching: %.0f s\n', toc(t));
  o = struct(obj); T = o.tpsTargets(1);
  lab = get_intra_quarter_cadence_labels(o.cadenceTimes.quarters, T.fillIndices);
  w('in_qlabel.f64', lab); w('in_outind.f64', double(T.outlierIndicators));
  w('in_outfill.f64', T.outlierFillValues); w('flux_stitched.f64', T.fluxValue);
  t = tic;
  [r, alerts, whitenedFlux] = compute_cdpp_time_series(obj, harmonicAll, trendAll);
  fprintf('compute_cdpp_time_series: %.0f s\n', toc(t));
  w('whitened_flux.f64', whitenedFlux); w('flux_final.f64', r(1).detrendedFluxTimeSeries);
  w('pos_outliers.f64', r(1).positiveOutlierIndices);
  fid = fopen(fullfile(out_dir, 'manifest.txt'), 'w');
  for k = 1:numel(r)
    wo = struct(r(k).waveletObject); tag = sprintf('d%02d', k);
    w([tag '_extflux.f64'], wo.extendedFluxTimeSeries); w([tag '_wcoef.f64'], wo.whiteningCoefficients);
    w([tag '_corrhr.f64'], r(k).correlationTimeSeriesHiRes); w([tag '_normhr.f64'], r(k).normalizationTimeSeriesHiRes);
    fprintf(fid, '%s dur_h %.6f L %d nQ %d nB %d nCad %d vwin %g nOut %d nFill %d\n', tag, ...
      r(k).trialTransitPulseInHours, size(wo.extendedFluxTimeSeries, 1), size(wo.extendedFluxTimeSeries, 2), ...
      size(wo.whiteningCoefficients, 2), numel(wo.quarterIdVector), wo.varianceWindowCadences, ...
      sum(wo.outlierIndicators), numel(wo.outlierFillValues));
  end
  fclose(fid);
  fprintf('golden written to %s (%d trial durations)\n', out_dir, numel(r));
end

function write_f64(f, x)
  fid = fopen(f, 'w'); fwrite(fid, double(x(:)), 'double', 0, 'ieee-le'); fclose(fid);
end
