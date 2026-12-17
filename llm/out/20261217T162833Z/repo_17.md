## Findings

### 1. MED — likely/check
**`tools/analysis/vet_periodic_v23.py:75`**
```python
cols['crowd'].append(np.full(len(d), float(h[1].header.get('CROWDSAP', np.nan) or np.nan)))
```
In Kepler LLC FITS products `CROWDSAP` is a **primary-header** keyword (`h[0].header`, same place `QUARTER` is read on the previous line); the table-extension header `h[1].header` does not carry it. Result: `get('CROWDSAP', np.nan)` returns `NaN` for every quarter, so `crowdsap` in `metrics.csv` is silently `NaN` for every candidate (and `float(... or np.nan)` would also turn a legitimate `0.0` into `NaN`). If the same `load_lc` is used by v24, the scorecard's `crowd` (line 128) becomes `1.0`, so the injected SAP depth equals PDC depth and the SAP/PDC test never exercises crowding.

Fix: read the primary header, e.g. `float(h[0].header.get('CROWDSAP', np.nan))`, and drop the `or np.nan` (which only corrupts the zero case).

### 2. MED — check
**`tools/analysis/weird_score.py:113–115`**
```python
cnt = per_bin[idx] - np.array([1 if j in mine.get(i, ()) else 0 for j in idx], int)
used = per_bin[idx] > 0
lam = max(float(cnt[used].mean()) if used.any() else 0.0, 0.05)
```
`used` is defined on the *un-subtracted* count, so bins whose only events belong to the target star `i` are kept and contribute `cnt = 0` to the mean. Those zeros drag `lam` low; then `poisson.sf(near-1, lam)` is smaller, so `sh` is more readily true — inflating `shared[]` and mis-flagging periodic stars as shared spacecraft/glitch events. The background rate should be estimated only from bins that contain *other* stars' events (`used = cnt > 0`).

Fix: `used = cnt > 0`.

### 3. LOW — sure
**`tools/analysis/weird_features.py:92–93`**
```python
nb = np.median(np.vstack([np.r_[f[0], f[:-1]], np.r_[f[1:], f[-1]]]), axis=0)
lone = (np.abs(f - nb) > 6*s) & (np.abs(np.r_[f[0], f[:-1]] - nb) < 3*s) & (np.abs(np.r_[f[1:], f[-1]] - nb) < 3*s)
```
The "neighbour" arrays pad the endpoints with the point itself (`r_[f[0], f[:-1]]` gives `left[0] = f[0]`; `r_[f[1:], f[-1]]` gives `right[-1] = f[-1]`). For index 0 (and n−1) the neighbour-normal test `|left - nb| < 3s` is contradictory to the outlier test `|f - nb| > 6s`, so the first and last cadence can never be flagged as lone outliers (a bare cosmic ray on the first/last cadence survives into the features).

Fix: pad with the opposite neighbour, e.g. use `f.take([1]+list(range(n-1)))` / `f.take(list(range(1,n))+[n-2])`, or simply set `lone[0] = lone[-1] = False` to make the exclusion explicit.

### 4. LOW — check
**`tools/analysis/weird_features.py:302` / `weird_features.events` (line 183)**
```python
if merged and e[0] - merged[-1][0] < 0.5:
    a = merged[-1]
    merged[-1] = ((a[0] + e[0]) / 2, max(a[1], e[1]), a[2] + e[2], max(a[3], e[3]))
```
Merging compares the next event against the *running average* time of the merged group, not against the previous event; a chain of events ~0.4 d apart can either merge or not depending on the average drift, and `a[2]+e[2]` inflates the recorded duration beyond the span. This is not the "merge closer than 0.5 d" behaviour the comment describes; comparing to the last constituent time and using `e_time - first_time + CAD` for duration would be correct. Low impact on the ranking but can distort `dip_dur`/`n_dip`.

### 5. LOW — likely
**`tools/analysis/vet_periodic_v23.py:344–347`
```python
if depth > 0 and np.isfinite(out.get('cen_dx_mpix', np.nan)) and np.isfinite(out.get('cen_dy_mpix', np.nan)):
    out['cen_offset_pix'] = ...
else:
    out['cen_offset_pix'] = np.nan
```
`cen_sig` is computed from whichever axes are available (single axis → `abs(sigs[0])`), but `cen_offset_pix` requires *both* axes; when only one centroid column is present (e.g. a quarter with only `MOM_CENTR1`), a strongly significant one-axis shift produces `cen_offset_pix = NaN`, so the verdict's `cen_sig >= 3 and cen_offset_pix > 3` never fires and even the `centroid-check` warn is skipped. Fold the available axis into the offset instead of forcing both.

### 6. MED — check (statistics)
**`tools/analysis/vet_periodic_v23.py:378–385`
```python
for sn in range(4):
    ds, es = wm(sub & (q_ >= 0) & (q_ % 4 == sn))
    if np.isfinite(ds):
        chi += ((ds - dall) / es) ** 2; k += 1; sd.append(ds)
```
`dall` is the weighted mean of *all transits*, not the weighted mean of the per-season means `ds` with weights `1/es²`. Using the global mean in a chi-square-of-means test biases `chi` low when the seasons' weight distribution differs from the transit weight distribution (and `dall` can be dominated by one season), making the season-consistency p-value slightly optimistic/pessimistic. The proper statistic uses `dbar = Σ w_s d_s / Σ w_s` over the seasons. Impact is second-order for even seasons but real for lop-sided quarter coverage.
