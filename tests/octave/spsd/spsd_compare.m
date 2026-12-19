function spsd_compare(dump_dir)
% Reference test for src/spsd.h: runs the cadence-identification half of NASA's
% detect_pixel_sensitivity_dropouts.m, taken verbatim from NASA's file at run time (everything after the
% statistics loops, and its subfunctions), on the statistics kr_search wrote with KR_SPSD_DUMP=<dump_dir>,
% and compares the SPSD cadences with kr_search's (cadences_c.u8). Prints "spsd_compare <dir> nasa <k>
% c <k> diff <k>". Needs KEPLER_PIPELINE (or third_party/kepler-pipeline), signal and statistics.
  pkg load statistics; pkg load signal;
  here = fileparts(mfilename('fullpath'));
  addpath(fullfile(fileparts(here), 'shims'));                 % robustfit stand-in
  nasa = getenv('KEPLER_PIPELINE');
  if isempty(nasa), nasa = fullfile(fileparts(fileparts(fileparts(here))), 'third_party', 'kepler-pipeline'); end
  m = fullfile(nasa, 'source-code', 'matlab');
  addpath(genpath(fullfile(m, 'common', 'mfiles')));
  src = fileread(fullfile(m, 'tps', 'search', 'mfiles', '@tpsClass', 'detect_pixel_sensitivity_dropouts.m'));
  L = strsplit(src, "\n");
  i0 = find(~cellfun(@isempty, strfind(L, 'dropoutStatistic(isnan(dropoutStatistic)) = 0;')), 1);
  i1 = find(~cellfun(@isempty, strfind(L, 'dropoutCadences(:,jStar) = flareCadences(:,jStar) | dropoutCadences(:,jStar);')), 1);
  i2 = find(~cellfun(@isempty, regexp(L, '^function dropoutCadences = remove_false_detections')), 1);
  assert(~isempty(i0) && ~isempty(i1) && ~isempty(i2), 'NASA file layout changed');
  tmpd = tempname(); mkdir(tmpd);
  f = fopen(fullfile(tmpd, 'spsd_nasa_ref.m'), 'w');
  fprintf(f, 'function dropoutCadences = spsd_nasa_ref(dropoutStatistic, flareStatistic, transitStatistic, flux, dropoutThreshold, transitThreshold, clusterProximity, medfiltWindowLengthCadences, medfiltStandoffCadences)\n');
  fprintf(f, 'nCadences = length(flux); jStar = 1; dropoutCadences = false(nCadences, 1); flareCadences = false(nCadences, 1);\n');
  fprintf(f, 'tpsResults(1,1).detrendedFluxTimeSeries = flux(:);\n');
  fprintf(f, '%s\n', L{i0:i1});
  fprintf(f, '%s\n', L{i2:end});
  fclose(f);
  addpath(tmpd);
  p = load(fullfile(dump_dir, 'params.txt'));
  dthr = p(1); tthr = p(2); cpd = p(3); mf = p(4); so = p(5); cp = p(6); K = p(7);
  rd = @(nm) fread(fopen(fullfile(dump_dir, nm)), Inf, 'double');
  flux = rd('dflux.f64'); n = numel(flux);
  D = reshape(rd('drop.f64'), n, K); F = reshape(rd('flare.f64'), n, K); T = reshape(rd('trans.f64'), n, K);
  fc = fopen(fullfile(dump_dir, 'cadences_c.u8')); c = logical(fread(fc, Inf, 'uint8')); fclose(fc);
  warning('off', 'all');
  ref = spsd_nasa_ref(D, F, T, flux, dthr, tthr, cp, round(mf * cpd), round(so * cpd));
  printf('spsd_compare %s nasa %d c %d diff %d\n', dump_dir, sum(ref), sum(c), sum(ref(:) ~= c(:)));
  fid = fopen(fullfile(dump_dir, 'cadences_nasa.u8'), 'w'); fwrite(fid, uint8(ref), 'uint8'); fclose(fid);
  rmpath(tmpd); confirm_recursive_rmdir(false); rmdir(tmpd, 's');
end
