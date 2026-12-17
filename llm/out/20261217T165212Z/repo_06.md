**HIGH — `src/whiten.c:806` (also used at lines 819, 823, 830)**
`long ncad1 = na;   /* NASA's nCadences here (1-based comparisons below) */`
This is documented as a NASA shadowing bug, but in an independent rerun it still corrupts spike widening. Concrete case: `na` (number of above-threshold cadences) is 2, while a spike chunk ends at 1-based cadence `ce = 500` (so `n = 1000`). If the forward slope search finds no positive `fluxDiff`, line 830 sets `se = ncad1 = 2 < ce`, so the widening loop marks essentially nothing after the chunk; spikes near the end of a quarter can remain unremoved, feeding bad points into whitening/statistics and producing false triggers. Fix: use the actual cadence count, e.g. `long ncad1 = n;` (or use `n` directly in the comparisons/fallbacks).

**MED — `src/octnum.c:485-495`**
```
double minx = x[0] < x[nx - 1] ? x[0] : x[nx - 1], maxx = ...
...
int i = lookup_count(x, nx, v);
if (i < 1) i = 1;
if (i > nx - 1) i = nx - 1;
i -= 1;
double slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
```
With `nx == 1` and `v == x[0]`, `lookup_count()` returns `1`, then the clamp sets `i = nx-1 = 0`, then `i -= 1` makes `i = -1`, so the code reads `y[-1]` and `x[-1]` out of bounds. This can crash or silently return an arbitrary flux fill when a gap segment has only one valid endpoint. Fix: handle `nx < 2` explicitly before interpolation (return `y[0]` when `v == x[0]`, else `extrap`; return `extrap`/NaN for `nx == 0`).

**MED — `src/octnum.c:505`**
```
for (int k = 0; k < ni; k++) yi[k] = y[lookup_count(mid, nx - 1, xi[k])];
```
If `xi[k]` is NaN, every comparison `t[mid] <= v` in `lookup_count()` is false, so it returns `0` and the output is silently set to `y[0]`. Octave/MATLAB interpolation at a NaN query point should propagate NaN, not take the first endpoint; this can turn missing timestamps into valid-looking first-quarter flux. Fix: `if (isnan(xi[k])) { yi[k] = NAN; continue; }` before calling `lookup_count()` (and apply the same check in the `nx < 2` branch).
