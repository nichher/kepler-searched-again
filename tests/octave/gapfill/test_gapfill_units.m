function nbad = test_gapfill_units(which_tests)
% Bitwise comparison of the C port (build/mex_gapfill/gapfill_unit.mex) with the Octave/NASA code it
% replaces, on random inputs. Prints one line per test and returns the number of failing tests.
  if nargin < 1, which_tests = 'all'; end
  here = fileparts(mfilename('fullpath')); octdir = fileparts(here);
  root = fileparts(fileparts(octdir));
  addpath(fullfile(octdir, 'gate3b')); addpath(octdir); kr_paths('original');
  m = fullfile(root, 'third_party', 'kepler-pipeline', 'source-code', 'matlab');
  for extra = {'pdc', 'dv'}
    ps = strsplit(genpath(fullfile(m, extra{1})), pathsep);
    ps = ps(~cellfun(@isempty, regexp(ps, '[/\\]mfiles')) & cellfun(@isempty, regexp(ps, '[/\\](test|@)')));
    addpath(strjoin(ps, pathsep), '-end');
  end
  addpath(fullfile(octdir, 'gate3b', 'shims'), '-begin');
  addpath(fullfile(root, 'build', 'mex_gapfill'));
  pkg load statistics; pkg load signal;
  warning('off', 'all');
  nbad = 0;
  R = @(name) any(strcmp(which_tests, {'all', name}));
  rand('state', 1); randn('state', 1);
  % ---------------------------------------------------------------- statistics
  if R('stats')
    bad = 0; worst = 0;
    for n = [1:12 50 51 1000 1001]
      for rep = 1:20
        x = randn(n, 1) .* 10 .^ (3 * randn);
        if rep > 10, x = round(x * 4) / 4; end            % ties
        [b1, w1] = cmpb(gapfill_unit('median', x), median(x));
        [b2, w2] = cmpb(gapfill_unit('mad1', x), mad(x, 1));
        [b3, w3] = cmpb(gapfill_unit('var', x), var(x));
        [b4, w4] = cmpb(gapfill_unit('std', x), std(x));
        [b5, w5] = cmpb(gapfill_unit('mean', x), mean(x));
        [b6, w6] = cmpb(gapfill_unit('norm', x), norm(x));
        bad = bad + b1 + b2 + b3 + b4 + b5 + b6; worst = max([worst w1 w2 w3 w4 w5 w6]);
      end
    end
    nbad = nbad + report('statistics', bad, worst);
  end
  % ---------------------------------------------------------------- linear algebra
  if R('linalg')
    bad = 0; worst = 0;
    for n = [1 2 3 4 5 8 13 26]
      for rep = 1:20
        A = randn(n); B = randn(n, 1 + mod(rep, 3));
        switch mod(rep, 5)
          case 0, A = A' * A + eye(n);                    % SPD -> Cholesky
          case 1, A = triu(A);                            % upper
          case 2, A = tril(A);                            % lower
          case 3, A = A + A'; A(1:n+1:end) = abs(diag(A)) + 0.1;  % symmetric, maybe not PD
        end
        [b1, w1] = cmpb(gapfill_unit('mldivide', A, B), A \ B);
        U = triu(randn(n)) + 3 * eye(n); X = randn(7, n);
        [b2, w2] = cmpb(gapfill_unit('mrdivide', X, U), X / U);
        bad = bad + b1 + b2; worst = max([worst w1 w2]);
      end
    end
    nbad = nbad + report('mldivide / mrdivide', bad, worst);
  end
  % ---------------------------------------------------------------- polyfit / polyconf
  if R('poly')
    bad = 0; worst = 0;
    for rep = 1:200
      nx = 3 + floor(rand * 300); x = sort(randperm(5000, nx))'; y = cumsum(randn(nx, 1)) * 1e-3 + 1;
      ord = min(nx - 1, floor(rand * 12));
      [p, S, mu] = polyfit(x, y, ord);
      [cp, cdf, cnr, cmu, cR] = gapfill_unit('polyfit', x, y, ord, 1);
      [b1, w1] = cmpb(cp, p(:)); [b2, w2] = cmpb([cdf; cnr; cmu], [S.df; S.normr; mu(:)]); [b3, w3] = cmpb(cR, S.R(:));
      p2 = polyfit(x, y, min(ord, 0));
      cp2 = gapfill_unit('polyfit', x, y, min(ord, 0), 0);
      [b4, w4] = cmpb(cp2, p2(:));
      xi = (x(1) - 5:x(end) + 5)';
      [yy, dd] = polyconf(p, xi, S, 'mu', mu, 'alpha', .05);
      [cy, cd] = gapfill_unit('polyconf', x, y, ord, xi);
      [b5, w5] = cmpb(cy, yy); [b6, w6] = cmpb(cd, dd);
      bad = bad + b1 + b2 + b3 + b4 + b5 + b6; worst = max([worst w1 w2 w3 w4 w5 w6]);
    end
    nbad = nbad + report('polyfit / polyconf', bad, worst);
  end
  % ---------------------------------------------------------------- interpolation
  if R('interp')
    bad = 0; worst = 0;
    for n = [2 3 4 5 6 7 10 50 400]
      for rep = 1:20
        x = sort(randperm(3 * n + 10, n))'; y = randn(n, 1);
        if rep == 1 && n >= 4, x = (1:n)'; end            % uniform spacing
        xi = (min(x) - 3:max(x) + 3)';
        [b1, w1] = cmpb(gapfill_unit('spline', x, y, xi), interp1(x, y, xi, 'spline'));
        [b2, w2] = cmpb(gapfill_unit('linear', x, y, xi), interp1(x, y, xi, 'linear'));
        [b3, w3] = cmpb(gapfill_unit('linear', x, y, xi, 7.5), interp1(x, y, xi, 'linear', 7.5));
        [b4, w4] = cmpb(gapfill_unit('nearest', x, y, xi), interp1(x, y, xi, 'nearest', 'extrap'));
        bad = bad + b1 + b2 + b3 + b4; worst = max([worst w1 w2 w3 w4]);
      end
    end
    nbad = nbad + report('interp1 spline / linear / nearest', bad, worst);
  end
  % ---------------------------------------------------------------- sgolayfilt, xcorr, burg
  if R('dsp')
    bad = 0; worst = 0;
    for rep = 1:100
      nw = 2 * floor(rand * 40) + 3; p = floor(rand * min(nw - 1, 8));
      x = cumsum(randn(nw + floor(rand * 500), 1));
      [b1, w1] = cmpb(gapfill_unit('sgolayfilt', x, p, nw), sgolayfilt(x, p, nw));
      bad = bad + b1; worst = max(worst, w1);
    end
    nbad = nbad + report('sgolayfilt', bad, worst);
    bad = 0; worst = 0;
    for n = [2 3 5 8 63 64 65 100 127 1000 3125 4097]
      x = randn(n, 1); x(rand(n, 1) < 0.1) = 0;
      r = xcorr(x, 'biased'); r = r(n:end);
      [b1, w1] = cmpb(gapfill_unit('xcorr', x), r);
      bad = bad + b1; worst = max(worst, w1);
    end
    nbad = nbad + report('xcorr biased', bad, worst);
    bad = 0; worst = 0;
    for rep = 1:60
      n = 3 + floor(rand * 300); p = max(1, min(floor(n / 2), 25));
      x = randn(n, 1); x = x - mean(x);
      [a, E, k] = autoregressburg_modified(x, p);
      [ca, cE, ck] = gapfill_unit('burg', x, p);
      [b1, w1] = cmpb(ca, a(:)); [b2, w2] = cmpb(cE, E(:)); [b3, w3] = cmpb(ck, k(:));
      bad = bad + b1 + b2 + b3; worst = max([worst w1 w2 w3]);
    end
    nbad = nbad + report('autoregressburg_modified', bad, worst);
  end
  % ---------------------------------------------------------------- robustfit, piecewise
  if R('robust')
    bad = 0; worst = 0;
    for rep = 1:150
      L = 20 + floor(rand * 150); j = floor(rand * 8); x = (1:L)' / L;
      D = x .^ (0:j); y = D * randn(j + 1, 1) + 0.1 * randn(L, 1); y(rand(L, 1) < 0.05) = 5;
      idx = sort(randperm(L, L - floor(rand * 5)))';
      [bb, st] = robustfit(D(idx, 2:j + 1), y(idx));
      [cb, cs] = gapfill_unit('robustfit', D(idx, 2:j + 1), y(idx));
      [b1, w1] = cmpb(cb, bb); [b2, w2] = cmpb(cs, st.s);
      bad = bad + b1 + b2; worst = max([worst w1 w2]);
    end
    nbad = nbad + report('robustfit (bisquare)', bad, worst);
    bad = 0; worst = 0;
    for rep = 1:12
      n = 200 + floor(rand * 3000); t = (1:n)';
      ts = 1e-3 * sin(t / 300) + 1e-4 * randn(n, 1);
      g = false(n, 1); for k = 1:5, s0 = floor(rand * n) + 1; g(s0:min(n, s0 + floor(rand * 40))) = true; end
      if rep == 2, g(1:30) = true; end
      if rep == 3, g(end-20:end) = true; end
      ts(g) = 0;
      f = piecewise_robustfit_timeseries(ts, 146, 10, 25, g);
      cf = gapfill_unit('piecewise', ts, 146, 10, 25, g);
      [b1, w1] = cmpb(cf, f);
      bad = bad + b1; worst = max(worst, w1);
    end
    nbad = nbad + report('piecewise_robustfit_timeseries', bad, worst);
  end
  % ---------------------------------------------------------------- condest, fit_trend
  if R('trend')
    bad = 0; worst = 0; badrng = 0;
    for rep = 1:150
      nx = 30 + floor(rand * 300); x = sort(randperm(nx + 200, nx))'; y = cumsum(randn(nx, 1)) * 1e-4;
      ord = floor(rand * 15);
      [~, S] = polyfit(x, y, ord);
      s0 = rand('state');
      e1 = condest(S.R); s1 = rand('state');
      rand('state', s0);
      e2 = gapfill_unit('condest', S.R); s2 = rand('state');
      [b1, w1] = cmpb(e2, e1); bad = bad + b1; worst = max(worst, w1); badrng = badrng + ~isequal(s1, s2);
    end
    nbad = nbad + report(sprintf('condest (rand state differs in %d)', badrng), bad + badrng, worst);
    bad = 0; worst = 0; badrng = 0;
    for rep = 1:120
      n = 400; ts = cumsum(randn(n, 1)) * 1e-4 + 1e-3 * sin((1:n)' / 50);
      lo = 1 + floor(rand * 100); hi = lo + 20 + floor(rand * 250);
      steps = (lo:hi)';
      av = steps(rand(numel(steps), 1) > 0.2);
      if rep < 30, av = av(av > lo + 10); end             % ends without data -> nearest extrapolation
      s0 = rand('state');
      [f1, o1, p1, ~, mu1] = fit_trend(steps, av, ts, 25); s1 = rand('state');
      rand('state', s0);
      [f2, o2, p2, mu2] = gapfill_unit('fit_trend', steps, av, ts, 25); s2 = rand('state');
      [b1, w1] = cmpb(f2, f1); [b2, w2] = cmpb([o2; p2; mu2], [o1; p1(:); mu1(:)]);
      bad = bad + b1 + b2; worst = max([worst w1 w2]); badrng = badrng + ~isequal(s1, s2);
    end
    nbad = nbad + report(sprintf('fit_trend (rand state differs in %d)', badrng), bad + badrng, worst);
  end
  % ---------------------------------------------------------------- giant transits, astro events
  if R('giant')
    p = struct('madXFactor', 10, 'maxGiantTransitDurationInHours', 72, 'maxDetrendPolyOrder', 25, ...
      'giantTransitPolyFitChunkLengthInHours', 72, 'cadenceDurationInMinutes', 29.4244, 'maxArOrderLimit', 25, ...
      'maxCorrelationWindowXFactor', 5, 'gapFillModeIsAddBackPredictionError', true, 'arAutoCorrelationThreshold', 0.05);
    bad = 0; worst = 0;
    for rep = 1:10
      n = 1000 + floor(rand * 3500); t = (1:n)';
      ts = 1e-3 * sin(t / 400) + 1e-4 * randn(n, 1);
      for k = 1:3, c = floor(rand * (n - 20)) + 1; ts(c:c + 8) = ts(c:c + 8) - 5e-3; end
      g = false(n, 1); for k = 1:4, s0 = floor(rand * n) + 1; g(s0:min(n, s0 + floor(rand * 30))) = true; end
      ts(g) = 0;
      [gt, nm, tr] = identify_giant_transits(ts, g, p, 0.2);
      [cg, cn, ctr] = gapfill_unit('giant', ts, g, p, 0.2, []);
      [b1, w1] = cmpb(cg, gt(:)); [b2, w2] = cmpb(cn, nm(:)); [b3, w3] = cmpb(ctr, tr(:));
      [ae, atr] = identify_astrophysical_events(ts, g, p);
      [ca, ~, catr] = gapfill_unit('astro', ts, g, p);
      [b4, w4] = cmpb(ca, ae(:)); [b5, w5] = cmpb(catr, atr(:));
      bad = bad + b1 + b2 + b3 + b4 + b5; worst = max([worst w1 w2 w3 w4 w5]);
    end
    nbad = nbad + report('identify_giant_transits / identify_astrophysical_events', bad, worst);
  end
end

function [bad, worst] = cmpb(a, b)
  a = double(a(:)); b = double(b(:)); worst = 0;
  if numel(a) ~= numel(b), bad = 1; worst = Inf; return; end
  d = typecast(a, 'uint64') ~= typecast(b, 'uint64') & ~(isnan(a) & isnan(b));
  bad = any(d);
  if bad, worst = max(abs(a(d) - b(d)) ./ max(abs(b(d)), realmin)); end
end

function b = report(name, bad, worst)
  fprintf('%-58s %s', name, ifelse(bad == 0, 'bit-identical', sprintf('%d MISMATCHES (worst rel %.2g)', bad, worst)));
  fprintf('\n'); b = bad > 0;
end

function r = ifelse(c, a, b)
  if c, r = a; else, r = b; end
end
