function [y, delta] = polyconf(p, x, S, varargin)
% Octave stand-in for MATLAB polyconf (Statistics Toolbox): polynomial evaluation with
% confidence/prediction half-widths. Supports 'mu', 'alpha', 'predopt' ('observation' default
% or 'curve'), 'simopt' ('off' default or 'on'), as MATLAB documents.
  mu = []; alpha = 0.05; predopt = 'observation'; simopt = 'off';
  for i = 1:2:numel(varargin)
    switch lower(varargin{i})
      case 'mu', mu = varargin{i+1};
      case 'alpha', alpha = varargin{i+1};
      case 'predopt', predopt = lower(varargin{i+1});
      case 'simopt', simopt = lower(varargin{i+1});
      otherwise, error('polyconf stand-in: unknown option %s', varargin{i});
    end
  end
  xs = x;
  if ~isempty(mu), xs = (x - mu(1)) / mu(2); end
  y = polyval(p, xs);
  if nargout < 2, return, end
  if nargin < 3 || isempty(S), error('polyconf: S from polyfit is needed for delta'); end
  n = numel(p);
  A = ones(numel(xs), n);
  for j = n-1:-1:1, A(:, j) = xs(:) .* A(:, j+1); end
  if ~isfield(S, 'df'), error('polyconf: S from polyfit has no df field'); end
  df = S.df;
  if isfield(S, 'X') && size(S.X, 2) == n
    % Octave's polyfit pivots its QR, so its S.R belongs to permuted columns and A / S.R would be
    % wrong (so is its S.C beyond a single swap: it applies the permutation instead of its inverse).
    % Refactor the fit's design matrix without pivoting, as MATLAB's polyfit does, and use
    % MATLAB's formula on that R.
    [~, R0] = qr(S.X, 0);
  else
    R0 = S.R;
  end
  E = A / R0;
  e = sqrt(sum(E .* E, 2));
  if strcmp(predopt, 'observation'), e = sqrt(1 + e.^2); end
  s = S.normr / sqrt(df);
  if strcmp(simopt, 'on')
    k = n + strcmp(predopt, 'observation');
    crit = sqrt(k * finv(1 - alpha, k, df));
  else
    crit = tinv_cached(1 - alpha/2, df);
  end
  delta = reshape(crit * s * e, size(x));
  if df == 0, delta(:) = Inf; end
end

function t = tinv_cached(p, df)
% tinv is slow under Octave (iterative betainv) and NASA's fit_trend calls polyconf thousands of
% times per star with few distinct (p, df); memoizing returns exactly what tinv returns.
  persistent cache
  if isempty(cache), cache = containers.Map('KeyType', 'char', 'ValueType', 'double'); end
  key = sprintf('%.17g|%.17g', p, df);
  if isKey(cache, key), t = cache(key); else, t = tinv(p, df); cache(key) = t; end
end
