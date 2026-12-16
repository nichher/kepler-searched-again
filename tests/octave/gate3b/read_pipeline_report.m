function sets = read_pipeline_report(file)
% Parse a Kepler pipeline report ("Parameter Set: name (type=...)" blocks of "key = value")
% into a struct of structs keyed by a valid field name of the set name. Values: numeric
% (scalar or comma list), logical (true/false), or string.
  txt = strsplit(fileread(file), "\n");
  sets = struct(); cur = '';
  for i = 1:numel(txt)
    L = txt{i};
    tok = regexp(L, '^\s*Parameter Set:\s*(.*?)\s*\(type=', 'tokens', 'once');
    if ~isempty(tok)
      cur = matlab.lang.makeValidName(strtrim(tok{1})); sets.(cur) = struct(); continue
    end
    if isempty(cur), continue, end
    kv = regexp(L, '^\s{4}(\w+)\s*=\s*(.*?)\s*$', 'tokens', 'once');
    if isempty(kv), continue, end
    k = kv{1}; v = kv{2};
    if strcmp(v, 'true'), val = true;
    elseif strcmp(v, 'false'), val = false;
    else
      num = str2double(strsplit(v, ','));
      if ~isempty(v) && all(~isnan(num)), val = num; else, val = v; end
    end
    sets.(cur).(k) = val;
  end
end
