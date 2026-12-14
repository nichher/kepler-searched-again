% Local check: the @waveletClass OWT shim against NASA's method on a real waveletClass object (flux, memoized repeat, pulse).
% Run from a folder without stray .m files: octave-cli -q tests/octave/test_owt_shim_object.m
root = '/home/claude/kepler-rewrite'; m = fullfile(root, 'third_party/kepler-pipeline/source-code/matlab');
addpath(genpath(fullfile(m, 'common', 'mfiles'))); addpath(fullfile(m, 'tps', 'search', 'mfiles'));
warning('off','all');
h0 = daubechies_low_pass_scaling_filter(12);
n = 8192; q = ones(8192,1);
s = struct(waveletClass(h0)); s.quarterIdVector = q; s.noiseEstimationByQuarterEnabled = false;
randn('seed', 4); x = randn(n,1); s.extendedFluxTimeSeries = x;
w = waveletClass(s); w = set_filter_banks(w);
a1 = overcomplete_wavelet_transform(w); p1 = overcomplete_wavelet_transform(w, [ones(9,1); zeros(n-9,1)], true);
sh = fullfile(root, 'tests/octave/fast_shims'); pv = fullfile(sh, '@waveletClass', 'private');
if ~exist(pv,'dir'), system(sprintf('ln -sfn "%s" "%s"', fullfile(m,'common','mfiles','wavelet','@waveletClass','private'), pv)); end
addpath(sh, '-begin');
w2 = waveletClass(s); w2 = set_filter_banks(w2);
a2 = overcomplete_wavelet_transform(w2); a3 = overcomplete_wavelet_transform(w2);
p2 = overcomplete_wavelet_transform(w2, [ones(9,1); zeros(n-9,1)], true);
printf('which: %s\nflux identical %d, memo identical %d, pulse identical %d, size %s\n', which('overcomplete_wavelet_transform'), isequal(a1,a2), isequal(a1,a3), isequal(p1,p2), mat2str(size(a2)));
rmpath(sh); r1 = reconstruct_time_series_from_wavelets(w, a1); addpath(sh, '-begin');
r2 = reconstruct_time_series_from_wavelets(w2, a2);
printf('reconstruct identical %d\n', isequal(r1, r2));
sw = struct(w); sw.whiteningCoefficients = 0.5 + rand(size(a1)); 
wa = waveletClass(sw); rmpath(sh); f1 = apply_whitening_to_time_series(wa); addpath(sh, '-begin');
wb = waveletClass(sw); f2 = apply_whitening_to_time_series(wb); f3 = apply_whitening_to_time_series(wb);
printf('whitening identical %d, memo identical %d\n', isequal(f1, f2), isequal(f1, f3));
