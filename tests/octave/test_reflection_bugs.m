addpath(fileparts(mfilename('fullpath'))); kr_paths();
F = 64; L = 10; x = [ones(L,1); zeros(F-L,1)]; g = [false(L,1); true(F-L,1)];
y = fill_missing_quarters_via_reflection(x, g);
printf('A1: constant-one data, gap-filled values: min %.4f max %.4f, values ~= 1: %d of %d\n', min(y(g)), max(y(g)), sum(abs(y(g)-1) > 1e-12), sum(g));
F = 4096; L = F - 21; x = [ones(L,1); zeros(21,1)]; g = [false(L,1); true(21,1)];
y = fill_missing_quarters_via_reflection(x, g);
printf('A2: constant-one data, 21-sample gap: filled min %.6f max %.6f\n', min(y(g)), max(y(g)));
