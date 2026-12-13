1;
function fw(f, x)
  fid = fopen(f, 'w'); fwrite(fid, double(x(:)), 'double', 0, 'ieee-le'); fclose(fid);
end
% Unit goldens for the C whitening port: NASA's moving_circular_mad (with the median_filter mex),
% fill_missing_quarters_via_reflection and set_trial_transit_pulse on small inputs.
% usage: octave-cli whiten_units.m OUTDIR   (KEPLER_PIPELINE set; mex built in build/mex)
args = argv(); out = args{1}; if ~exist(out, 'dir'), mkdir(out); end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here)); kr_paths('original');
m = fullfile(getenv('KEPLER_PIPELINE'), 'source-code', 'matlab');
addpath(fullfile(m, 'tps', 'search', 'mfiles'));
for extra = {'pdc', 'dv'}            % helpers TPS borrows (as tests/octave/gate3b/run_nasa_tps.m)
  ps = strsplit(genpath(fullfile(m, extra{1})), pathsep);
  ps = ps(~cellfun(@isempty, regexp(ps, '[/\\]mfiles')) & cellfun(@isempty, regexp(ps, '[/\\](test|@)')));
  addpath(strjoin(ps, pathsep), '-end');
end
rand('twister', 12345); randn('state', 12345);
man = fopen(fullfile(out, 'manifest.txt'), 'w');
k = 0;
for n = [64 256 1024]
  x = randn(n, 1);
  x(1:7:end) = round(x(1:7:end) * 4) / 4;          % ties
  for W = unique([3 4 5 6 7 8 9 21 42 63 n-1 n n+5 2*n])
    for sub = [0 1]
      if W < n && W >= n - 1 && sub, continue, end
      k = k + 1;
      y = moving_circular_mad(x, W, 1, logical(sub), true);
      fw(fullfile(out, sprintf('mm%03d_x.f64', k)), x); fw(fullfile(out, sprintf('mm%03d_y.f64', k)), y);
      fprintf(man, 'movmad %d %d %d %d\n', k, n, W, sub);
    end
  end
end
k = 0;
for F = [32 64 256 1024]
  for len = unique([1 2 3 5 12 13 17 F-25 F-19 F-18 F-2 F-1 round(F/2) round(F/3)])
    if len < 1 || len >= F, continue, end
    k = k + 1;
    col = zeros(F, 1); col(1:len) = randn(len, 1);
    gap = [false(len, 1); true(F - len, 1)];
    y = fill_missing_quarters_via_reflection(col, gap);
    fw(fullfile(out, sprintf('rf%03d_x.f64', k)), col); fw(fullfile(out, sprintf('rf%03d_y.f64', k)), y);
    fprintf(man, 'reflect %d %d %d\n', k, F, len);
  end
end
h0 = daubechies_low_pass_scaling_filter(12);
srs = struct('superResolutionFactor', 3, 'pulseDurationInCadences', [], 'usePolyFitTransitModel', true, ...
             'useCustomTransitModel', false);
obj = superResolutionClass(srs, h0);
for w = [1:40 61 62 100]
  obj = set_pulse_duration(obj, w); obj = set_trial_transit_pulse(obj, []);
  so = struct(obj); P = so.trialTransitPulse;   % get() only serves three members
  fw(fullfile(out, sprintf('pu%03d.f64', w)), P);
  fprintf(man, 'pulse %d %d %d\n', w, size(P, 1), size(P, 2));
end
k = 0;                                               % overcomplete wavelet transform, small lengths too
for F = [16 32 64 256 1024]
  k = k + 1;
  x = randn(F, 1);
  wo = waveletClass(h0);
  wo = set_outlier_vectors(wo, false(F, 1), [], struct('unused', 1));
  wo = set_extended_flux(wo, x);                   % no per-quarter noise estimation: no extension
  c = overcomplete_wavelet_transform(wo);
  fw(fullfile(out, sprintf('ow%03d_x.f64', k)), x); fw(fullfile(out, sprintf('ow%03d_y.f64', k)), c);
  fprintf(man, 'owt %d %d %d\n', k, F, size(c, 2));
end
fclose(man);
disp('UNITS WRITTEN');
