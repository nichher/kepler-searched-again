function varargout = dfswitchyard(action, varargin)
% Octave stand-in for MATLAB's internal dfswitchyard, only the two actions NASA's robust
% nonlinear fitters call: 'statrobustwfun' and 'statrobustsigma' (as in MATLAB's robustfit).
  switch action
    case 'statrobustwfun'
      [varargout{1:4}] = robust_wfun(varargin{:});
    case 'statrobustsigma'
      a = varargin;
      if ischar(a{1}), [eid, emsg, a{1}] = robust_wfun(a{1}, []); if ~isempty(eid), error(eid, emsg); end, end
      varargout{1} = robust_sigma(a{:});
    otherwise
      error('dfswitchyard stand-in: action %s not implemented', action);
  end
end

function [eid, emsg, wfun, tune] = robust_wfun(wfun, tune)
  eid = ''; emsg = '';
  if nargin < 2, tune = []; end
  if ~isempty(tune) && ~(isnumeric(tune) && isscalar(tune) && tune > 0)
    eid = 'stats:robustfit:BadTuningConstant'; emsg = 'Tuning constant must be a positive scalar.'; return
  end
  if isa(wfun, 'function_handle')
    if isempty(tune), eid = 'stats:robustfit:MissingTune'; emsg = 'A custom weight function needs a tuning constant.'; end
    return
  end
  names = {'andrews','bisquare','cauchy','fair','huber','logistic','ols','talwar','welsch'};
  tunes = [1.339, 4.685, 2.385, 1.400, 1.345, 1.205, 1, 2.795, 2.985];
  k = find(strcmpi(wfun, names), 1);
  if isempty(k), eid = 'stats:robustfit:BadWeight'; emsg = 'Bad weight function name.'; return, end
  if isempty(tune), tune = tunes(k); end
  switch lower(wfun)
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

function s = robust_sigma(wfun, r, p, s, t, h)
% Street, Carroll & Ruppert (1988) robust scale, as MATLAB's statrobustsigma.
  st = s * t; n = length(r); u = r ./ st;
  phi = u .* wfun(u);
  delta = 0.0001;
  dphi = ((u + delta) .* wfun(u + delta) - (u - delta) .* wfun(u - delta)) ./ (2 * delta);
  m1 = mean(dphi);
  m2 = sum((1 - h) .* phi.^2) / (n - p);
  K = 1 + (p / n) * var(dphi) / m1^2;        % Street, Carroll & Ruppert correction
  s = K * sqrt(m2) * st / abs(m1);
end
