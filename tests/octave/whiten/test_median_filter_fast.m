% The fast median_filter (src/mex/median_filter_fast.c) must equal NASA's mex on every input.
% usage: octave-cli test_median_filter_fast.m   (build/mex holds both mex files)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(fileparts(here)), '..', 'build', 'mex'));
rand('twister', 7); randn('state', 7);
nbad = 0; ncase = 0; tn = 0; tf = 0;
for n = [5 6 7 64 255 1024 5000]
  for kind = 1:4
    switch kind
      case 1, x = randn(n, 1);
      case 2, x = round(randn(n, 1) * 3);                 % many ties
      case 3, x = abs(randn(n, 1)); x(1:3:end) = 0;       % zeros, as in |coefficients|
      case 4, x = [randn(n - 2, 1); -0; 0] * 1e-300;      % tiny values and signed zeros
    end
    for W = unique([3 4 5 6 7 8 21 42 n-2 n-1])
      if W < 3 || W >= n, continue, end
      ncase = ncase + 1;
      t = tic; a = median_filter(x, W); tn = tn + toc(t);
      t = tic; b = median_filter_fast(x, W); tf = tf + toc(t);
      if ~isequal(a, b)
        nbad = nbad + 1;
        printf('MISMATCH n=%d kind=%d W=%d: %d differing samples\n', n, kind, W, sum(a ~= b));
      end
    end
  end
end
x = randn(30000, 1); W = 9000;                            % the largest window TPS uses
t = tic; a = median_filter(x, W); t1 = toc(t); t = tic; b = median_filter_fast(x, W); t2 = toc(t);
ncase = ncase + 1; if ~isequal(a, b), nbad = nbad + 1; printf('MISMATCH big case\n'); end
printf('%d cases, %d mismatches; n=30000 W=9000: NASA %.2f s, fast %.4f s (%.0fx)\n', ncase, nbad, t1, t2, t1 / t2);
if nbad, exit(1); end
disp('median_filter_fast: identical to NASA median_filter');
