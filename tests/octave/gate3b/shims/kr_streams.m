function kr_streams(action, id)
% Per-target generator states for the socRandStreamManagerClass stand-in.
  persistent states current caller
  if isempty(states), states = containers.Map('KeyType', 'double', 'ValueType', 'any'); end
  switch action
    case 'reset'
      states = containers.Map('KeyType', 'double', 'ValueType', 'any'); current = []; caller = [];
    case 'set'
      if isempty(current) && isempty(caller), caller = {rand('twister'), randn('state')}; end
      if ~isempty(current), states(current) = {rand('twister'), randn('state')}; end
      if isKey(states, id), st = states(id); rand('twister', st{1}); randn('state', st{2});
      else, rand('twister', id); randn('state', id); end
      current = id;
    case 'restore'
      if ~isempty(current), states(current) = {rand('twister'), randn('state')}; end
      if ~isempty(caller), rand('twister', caller{1}); randn('state', caller{2}); end
      current = []; caller = [];
  end
end
