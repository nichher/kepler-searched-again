function s = statset(varargin)
% Octave stand-in for MATLAB statset (missing from Octave statistics 1.6.x).
%   statset('nlinfit')        -> nlinfit defaults (MATLAB R2015-era values)
%   statset(old, new)         -> old with the non-empty fields of new copied in
%   statset('Name', v, ...)   -> all fields empty except those given
  names = {'Display','MaxIter','TolX','TolFun','DerivStep','FunValCheck','Robust','WgtFun','Tune', ...
           'MaxFunEvals','GradObj','Jacobian','TolBnd','TolTypeFun','TolTypeX','UseParallel'};
  blank = cell2struct(repmat({[]}, numel(names), 1), names, 1);
  if nargin == 1 && ischar(varargin{1})
    s = blank;
    if strcmpi(varargin{1}, 'nlinfit')
      s.Display = 'off'; s.MaxIter = 100; s.TolX = 1e-8; s.TolFun = 1e-8;
      s.DerivStep = eps^(1/3); s.FunValCheck = 'on'; s.Robust = 'off'; s.WgtFun = 'bisquare';
    else
      error('statset stand-in: only statset(''nlinfit'') defaults are implemented, not ''%s''', varargin{1});
    end
    return
  end
  if nargin >= 1 && isstruct(varargin{1})
    s = varargin{1};
    if nargin >= 2 && isstruct(varargin{2})
      f = fieldnames(varargin{2});
      for i = 1:numel(f), if ~isempty(varargin{2}.(f{i})), s.(canon(f{i}, names)) = varargin{2}.(f{i}); end, end
      return
    end
    rest = varargin(2:end);
  else
    s = blank; rest = varargin;
  end
  for i = 1:2:numel(rest), s.(canon(rest{i}, names)) = rest{i+1}; end
end

function c = canon(name, names)
  k = find(strcmpi(name, names));
  if isempty(k), k = find(strncmpi(name, names, numel(name))); end
  if isempty(k), error('statset: unknown option ''%s''', name); end
  if numel(k) > 1, error('statset: ambiguous option ''%s''', name); end
  c = names{k};
end
