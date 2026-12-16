function [b, stats] = robustfit(X, y, wfun, tune, const)
% Octave stand-in for MATLAB's robustfit (Statistics Toolbox), written from MATLAB's documented
% algorithm: iteratively reweighted least squares (Holland & Welsch 1977) with residuals adjusted by
% leverage, r = resid / (tune * s * sqrt(1 - h)); s from the median absolute residual; final sigma
% the larger of robust_s (Street, Carroll & Ruppert 1988) and a weighted average of ols_s and
% robust_s (DuMouchel & O'Brien 1989); covb = inv(X'*X) * s^2.
%   [b, stats] = robustfit(X, y, wfun, tune, const)
% wfun: weight-function name (default 'bisquare') or handle (then tune is required); tune: tuning
% constant (default per wfun); const: 'on' (default) adds a column of ones, 'off' does not.
% Rows with NaN in X or y are ignored. stats has ols_s, robust_s, mad_s, s, resid, rstud, se,
% covb, coeffcorr, t, p, w, R, dfe, h. NASA's TPS uses b, stats.s (piecewise_robustfit_timeseries),
% stats.w and stats.covb (robust-statistic veto: compute_robust_statistic.m,
% fold_detection_statistics_time_series.m).
  if nargin < 3 || isempty(wfun), wfun = 'bisquare'; end
  if nargin < 4, tune = []; end
  if nargin < 5 || isempty(const), const = 'on'; end
  if ~(strcmpi(const, 'on') || strcmpi(const, 'off'))
    error('stats:robustfit:BadConst', 'robustfit: CONST must be ''on'' or ''off''.');
  end
  y = y(:);
  if isvector(X) && numel(X) == numel(y), X = X(:); end
  if size(X, 1) ~= numel(y)
    error('stats:robustfit:InputSizeMismatch', 'robustfit: X and Y must have the same number of rows.');
  end
  ok = ~(isnan(y) | any(isnan(X), 2));
  X = X(ok, :); y = y(ok);
  if strcmpi(const, 'on'), X = [ones(size(X, 1), 1) X]; end
  [n, p] = size(X);
  if n <= p
    error('stats:robustfit:NotEnoughData', 'robustfit: not enough points for the fit.');
  end
  [wfun, tune] = weight_function(wfun, tune);

  % ordinary least squares, with rank and leverage from the pivoted QR
  [Q, R, perm] = qr(X, 0);
  tol = abs(R(1)) * max(n, p) * eps(class(R));
  xrank = sum(abs(diag(R)) > tol);
  if xrank == 0
    error('stats:robustfit:RankZero', 'robustfit: X has rank zero.');
  end
  b = zeros(p, 1);
  b(perm(1:xrank)) = R(1:xrank, 1:xrank) \ (Q(:, 1:xrank)' * y);
  E = X(:, perm(1:xrank)) / R(1:xrank, 1:xrank);
  h = min(0.9999, sum(E .* E, 2));
  adjfactor = 1 ./ sqrt(1 - h);
  dfe = n - xrank;
  ols_s = norm(y - X * b) / sqrt(dfe);

  % iteratively reweighted least squares
  D = sqrt(eps(class(X)));
  iterlim = 50; iter = 0; wxrank = xrank; b0 = zeros(size(b));
  w = ones(n, 1);
  while (iter == 0 || any(abs(b - b0) > D * max(abs(b), abs(b0)))) && iter < iterlim
    iter = iter + 1;
    r = y - X * b;
    radj = r .* adjfactor;
    s = madsigma(radj, wxrank);
    if s == 0, s = 1; end                      % all residuals zero: any scale gives full weights
    w = wfun(radj / (s * tune));
    b0 = b;
    [b, wxrank] = wfit(y, X, w);
  end
  if iter >= iterlim
    warning('stats:statrobustfit:IterationLimit', 'robustfit: iteration limit reached.');
  end

  if nargout > 1
    r = y - X * b;
    radj = r .* adjfactor;
    mad_s = madsigma(radj, xrank);
    robust_s = robust_sigma(wfun, radj, xrank, max(mad_s, eps(class(X))), tune, h);
    sigma = max(robust_s, sqrt((ols_s^2 * xrank^2 + robust_s^2 * n) / (xrank^2 + n)));
    stats.ols_s = ols_s; stats.robust_s = robust_s; stats.mad_s = mad_s; stats.s = sigma;
    stats.resid = r; stats.rstud = r .* adjfactor / sigma;
    Ri = zeros(p);
    Ri(perm(1:xrank), perm(1:xrank)) = R(1:xrank, 1:xrank) \ eye(xrank);
    covb = sigma^2 * (Ri * Ri');               % inv(X'*X) * s^2 on the estimable columns
    stats.covb = covb;
    se = sqrt(diag(covb));
    stats.se = se;
    stats.coeffcorr = covb ./ (se * se');
    stats.t = b ./ se;
    stats.p = 2 * tcdf(-abs(stats.t), dfe);
    stats.w = w; stats.R = R; stats.dfe = dfe; stats.h = h;
  end
end

function s = madsigma(r, p)
% sigma from the median absolute residual (residuals from 0), skipping the p-1 smallest, which the
% fit forces towards zero
  rs = sort(abs(r));
  s = median(rs(max(1, p):end)) / 0.6745;
end

function [b, r] = wfit(y, x, w)
% weighted least squares with rank detection
  sw = sqrt(w);
  [~, c] = size(x);
  yw = y .* sw; xw = x .* sw(:, ones(1, c));
  [Q, R, perm] = qr(xw, 0);
  tol = abs(R(1)) * max(size(xw)) * eps(class(R));
  r = sum(abs(diag(R)) > tol);
  b = zeros(c, 1);
  if r > 0
    b(perm(1:r)) = R(1:r, 1:r) \ (Q(:, 1:r)' * yw);
  end
end

function s = robust_sigma(wfun, r, p, s, t, h)
% Street, Carroll & Ruppert (1988) robust scale (as tests/octave/gate3b/shims/dfswitchyard.m)
  st = s * t; n = length(r); u = r ./ st;
  phi = u .* wfun(u);
  delta = 0.0001;
  dphi = ((u + delta) .* wfun(u + delta) - (u - delta) .* wfun(u - delta)) ./ (2 * delta);
  m1 = mean(dphi);
  m2 = sum((1 - h) .* phi.^2) / (n - p);
  K = 1 + (p / n) * var(dphi) / m1^2;
  s = K * sqrt(m2) * st / abs(m1);
end

function [wfun, tune] = weight_function(wfun, tune)
  if isa(wfun, 'function_handle')
    if isempty(tune), error('stats:robustfit:MissingTune', 'robustfit: a custom weight function needs TUNE.'); end
    return
  end
  names = {'andrews', 'bisquare', 'cauchy', 'fair', 'huber', 'logistic', 'ols', 'talwar', 'welsch'};
  tunes = [1.339, 4.685, 2.385, 1.400, 1.345, 1.205, 1, 2.795, 2.985];
  k = find(strcmpi(wfun, names), 1);
  if isempty(k), error('stats:robustfit:BadWeight', 'robustfit: unknown weight function %s.', wfun); end
  if isempty(tune), tune = tunes(k); end
  switch names{k}
    case 'andrews',  wfun = @(r) (abs(r) < pi) .* sinc_r(r);
    case 'bisquare', wfun = @(r) (abs(r) < 1) .* (1 - r.^2).^2;
    case 'cauchy',   wfun = @(r) 1 ./ (1 + r.^2);
    case 'fair',     wfun = @(r) 1 ./ (1 + abs(r));
    case 'huber',    wfun = @(r) 1 ./ max(1, abs(r));
    case 'logistic', wfun = @(r) tanh_r(r);
    case 'ols',      wfun = @(r) ones(size(r));
    case 'talwar',   wfun = @(r) 1 * (abs(r) < 1);
    case 'welsch',   wfun = @(r) exp(-(r.^2));
  end
end

function w = sinc_r(r), w = sin(r) ./ r; w(r == 0) = 1; end
function w = tanh_r(r), w = tanh(r) ./ r; w(r == 0) = 1; end
