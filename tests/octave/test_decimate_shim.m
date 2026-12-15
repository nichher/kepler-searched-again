% Local check: decimation shim against knnsearch on sorted, duplicate, unsorted and empty period lists.
pkg load statistics
addpath('/home/claude/kepler-rewrite/tests/octave/fast_shims','-begin');
rand('seed',9);
cases = {sort(cumsum(0.01+rand(5000,1))), [1;1;2;3;3;3;4], [2;1;3;5;4], sort([cumsum(rand(3000,1)); 50; 50; 50])};
for c = 1:numel(cases)
  P = cases{c}; n = numel(P); mm = rand(n,1); vf = rand(n,1); dfac = max(1.5, n/40);
  [a,b,p] = decimate_period_space_diagnostics(mm, vf, P, n, dfac);
  q = linspace(min(P), max(P), round(n/dfac))'; ref = knnsearch(P, q); ref = unique(ref);
  printf('case %d: identical %d (%d samples)\n', c, isequal(a, mm(ref)) && isequal(b, vf(ref)) && isequal(p, P(ref)), numel(ref));
end
[a,b,p] = decimate_period_space_diagnostics([], [], [], 0, 5); printf('empty: %d %d %d\n', isempty(a), isempty(b), isempty(p));
