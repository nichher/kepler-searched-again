function spsd_units(ncase, seed)
% Randomised unit test of src/spsd.h against NASA's own subfunctions (taken verbatim from
% detect_pixel_sensitivity_dropouts.m at run time) and locate_center_of_asymmetric_peak:
% identify_cadences_contaminated_by_dropout, remove_false_detections, veto_transit_leading_trailing_clusters,
% the peak locator, and the whole decision (spsd_driver full). Light curves: white noise, slow trends,
% sudden drops with exponential recovery (SPSD-like), flares, transits. Prints one line per mode and
% "spsd_units fail <k>" at the end (0 = all equal). Needs build/spsd_driver.
  if nargin < 1, ncase = 200; end
  if nargin < 2, seed = 1; end
  pkg load statistics; pkg load signal; warning('off', 'all');
  here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(fileparts(here)));
  addpath(fullfile(fileparts(here), 'shims'));
  nasa = getenv('KEPLER_PIPELINE');
  if isempty(nasa), nasa = fullfile(root, 'third_party', 'kepler-pipeline'); end
  m = fullfile(nasa, 'source-code', 'matlab');
  addpath(genpath(fullfile(m, 'common', 'mfiles')));
  src = fileread(fullfile(m, 'tps', 'search', 'mfiles', '@tpsClass', 'detect_pixel_sensitivity_dropouts.m'));
  L = strsplit(src, "\n");
  i0 = find(~cellfun(@isempty, strfind(L, 'dropoutStatistic(isnan(dropoutStatistic)) = 0;')), 1);
  i1 = find(~cellfun(@isempty, strfind(L, 'dropoutCadences(:,jStar) = flareCadences(:,jStar) | dropoutCadences(:,jStar);')), 1);
  i2 = find(~cellfun(@isempty, regexp(L, '^function dropoutCadences = remove_false_detections')), 1);
  tmpd = tempname(); mkdir(tmpd);
  f = fopen(fullfile(tmpd, 'spsd_nasa_sub.m'), 'w');
  fprintf(f, 'function out = spsd_nasa_sub(name, varargin)\n');
  fprintf(f, 'switch name\n case ''contaminated'', out = identify_cadences_contaminated_by_dropout(varargin{:});\n');
  fprintf(f, ' case ''remove'', out = remove_false_detections(varargin{:});\n case ''veto'', out = veto_transit_leading_trailing_clusters(varargin{:});\n');
  fprintf(f, ' case ''full'', out = full_decision(varargin{:});\nend\nreturn\n');
  fprintf(f, 'function dropoutCadences = full_decision(dropoutStatistic, flareStatistic, transitStatistic, flux, dropoutThreshold, transitThreshold, clusterProximity, medfiltWindowLengthCadences, medfiltStandoffCadences)\n');
  fprintf(f, 'nCadences = length(flux); jStar = 1; dropoutCadences = false(nCadences, 1); flareCadences = false(nCadences, 1);\n');
  fprintf(f, 'tpsResults(1,1).detrendedFluxTimeSeries = flux(:);\n');
  fprintf(f, '%s\n', L{i0:i1}); fprintf(f, 'return\n');
  fprintf(f, '%s\n', L{i2:end});
  fclose(f); addpath(tmpd);
  drv = fullfile(root, 'build', 'spsd_driver');
  d = fullfile(tmpd, 'case'); mkdir(d);
  rand('seed', seed); randn('seed', seed);
  cpd = 48.939002421544778; medw = round(1.5 * cpd); so = round(3 * cpd);
  fails = 0; modes = {'peak', 'veto', 'contaminated', 'remove', 'full'};
  for im = 1:numel(modes)
    mode = modes{im}; nf = 0; nnz_ref = 0;
    for c = 1:ncase
      n = 400 + floor(rand * 1600);
      [flux, steps] = make_lc(n);
      switch mode
        case 'peak'
          k = 1 + floor(rand * 40); v = abs(randn(k, 1)) * 10 .^ (rand * 6); v(1 + floor(rand * k)) = max(v) * (1 + rand);
          if rand < 0.2, v(v < median(v)) = 0; end
          wf(d, 'stat.f64', v);
          [~, o] = system(sprintf('%s peak %s', drv, d)); cres = str2double(o);
          ref = locate_center_of_asymmetric_peak(v);
          nnz_ref += ref; ok = cres == ref;
        case 'veto'
          det = false(n, 1); td = false(n, 1);
          for s = steps(:)', a = max(1, s - floor(rand * 5)); det(a:min(n, s + floor(rand * 6))) = true; end
          for q = 1:3, a = 1 + floor(rand * (n - 20)); td(a:a + floor(rand * 15)) = true; end
          for s = steps(:)', if rand < 0.5, e = find(det(s:end) == 0, 1) + s - 1; if ~isempty(e), td(e:min(n, e + 5)) = true; end, end, end
          td(det) = false;
          wb(d, 'det.u8', det); wb(d, 'tdet.u8', td); wt(d, '1');
          system(sprintf('%s veto %s', drv, d)); cres = rb(d, n);
          ref = det; if any(det) && any(td), ref = spsd_nasa_sub('veto', det, td, 1); end
          nnz_ref += sum(ref); ok = isequal(cres(:), logical(ref(:)));
        case 'contaminated'
          det = false(n, 1);
          for s = steps(:)', det(max(1, s - 2):min(n, s + 3)) = true; end
          if ~any(det), det(1 + floor(rand * n)) = true; end
          wb(d, 'det.u8', det); wf(d, 'flux.f64', flux); wt(d, sprintf('%d %d', medw, so));
          system(sprintf('%s contaminated %s', drv, d)); cres = rb(d, n);
          ref = spsd_nasa_sub('contaminated', det, flux, medw, so);
          nnz_ref += sum(ref); ok = isequal(cres(:), logical(ref(:)));
        case 'remove'
          cad = false(n, 1); st = abs(randn(n, 1));
          for s = steps(:)', a = max(1, s - floor(rand * 30)); b = min(n, s + floor(rand * 60)); cad(a:b) = true; st(a:b) = st(a:b) + 1e6 * exp(-abs((a:b)' - s) / 3); end
          for q = 1:2, a = 1 + floor(rand * (n - 40)); cad(a:a + 10 + floor(rand * 20)) = true; end    % no step there
          wb(d, 'cad.u8', cad); wf(d, 'flux.f64', flux); wf(d, 'stat.f64', st);
          system(sprintf('%s remove %s', drv, d)); cres = rb(d, n);
          ref = spsd_nasa_sub('remove', cad, flux, st);
          nnz_ref += sum(ref); ok = isequal(cres(:), logical(ref(:)));
        case 'full'
          K = 3 + floor(rand * 12);
          T = abs(randn(n, K)) * 3; D = abs(randn(n, K)) * 3; F = abs(randn(n, K)) * 3;
          for s = steps(:)'
            w = max(1, s - 3):min(n, s + 3);
            if rand < 0.7, D(w, :) = D(w, :) + 2e6 * rand; else, F(w, :) = F(w, :) + 2e6 * rand; end
            if rand < 0.3, D(w(1), 1) = NaN; end
          end
          for q = 1:2, a = 1 + floor(rand * (n - 12)); T(a:a + 8, :) = T(a:a + 8, :) + 20; end   % transits
          if rand < 0.3, a = 1 + floor(rand * (n - 12)); D(a:a + 5, 1) = 1e16; end              % degenerate norm
          D(isnan(D)) = 0;   % kr_search hands over NaN -> 0 already
          wf(d, 'drop.f64', D); wf(d, 'flare.f64', F); wf(d, 'trans.f64', T); wf(d, 'dflux.f64', flux);
          wt(d, sprintf('%.17g %.17g %.17g %.17g %.17g %.17g %d', 1e6, 7.1, cpd, 1.5, 3, 1, K), 'params.txt');
          system(sprintf('%s full %s', drv, d)); cres = rb(d, n);
          ref = spsd_nasa_sub('full', D, F, T, flux, 1e6, 7.1, 1, medw, so);
          nnz_ref += sum(ref); ok = isequal(cres(:), logical(ref(:)));
      end
      if ~ok
        nf++; keep = getenv('SPSD_KEEP');
        if ~isempty(keep), kd = fullfile(keep, sprintf('%s_%d', mode, c)); mkdir(kd); copyfile(fullfile(d, '*'), kd);
          f2 = fopen(fullfile(kd, 'ref.u8'), 'w'); fwrite(f2, uint8(ref(:)), 'uint8'); fclose(f2); end
      end
    end
    printf('spsd_units %s cases %d differ %d (reference total %g)\n', mode, ncase, nf, nnz_ref);
    fails += nf;
  end
  printf('spsd_units fail %d\n', fails);
  rmpath(tmpd); confirm_recursive_rmdir(false); rmdir(tmpd, 's');
end
function [flux, steps] = make_lc(n)
  t = (1:n)'; sig = 1e-4 * (0.5 + rand);
  flux = sig * randn(n, 1) + 3e-4 * rand * sin(2 * pi * t / (200 + rand * 2000)) + 1e-7 * rand * (t - n / 2);
  ns = floor(rand * 4); steps = sort(50 + floor(rand(ns, 1) * (n - 100)));
  for s = steps(:)'
    depth = sig * (2 + 30 * rand) * sign(rand - 0.3);
    tau = 5 + rand * 200; flux(s:end) = flux(s:end) - depth * exp(-(t(s:end) - s) / tau);
  end
  if rand < 0.5, a = 1 + floor(rand * (n - 10)); flux(a:a + 6) -= sig * 8; end   % a transit-like dip
end
function wf(d, nm, x), f = fopen(fullfile(d, nm), 'w'); fwrite(f, x(:), 'double'); fclose(f); end
function wb(d, nm, x), f = fopen(fullfile(d, nm), 'w'); fwrite(f, uint8(x(:)), 'uint8'); fclose(f); end
function wt(d, s, nm), if nargin < 3, nm = 'p.txt'; end, f = fopen(fullfile(d, nm), 'w'); fprintf(f, '%s\n', s); fclose(f); end
function x = rb(d, n), f = fopen(fullfile(d, 'out.u8')); x = logical(fread(f, Inf, 'uint8')); fclose(f); if numel(x) ~= n, x = false(0, 1); end, end
