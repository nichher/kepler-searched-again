## fold_views.py

**NONE.** Verified:
- Phase: `ph = ((t-t0)/P+0.5)%1-0.5` puts transits at 0; `ph2 = (t-t0)/P%1-0.5` puts phase 0.5 at 0 (primary at ±0.5, outside the ±LOCAL_SPAN·dur window for any realistic P). Global view transit at 0. Odd/even uses `epoch = round((t-t0)/P)` → correct transit index; negative epochs wrap correctly (`-1 % 2 == 1`).
- Binning: `[lo,hi)` half-open, `min(..., n-1)` clamps last bin, stable argsort + `diff` split yields correct groups, empty bins stay NaN.
- Depth: `41//2 = 20`; central 5 bins span ±0.12 durations, symmetric around 0 (`bin 20 = [-0.049, 0.049]`). `nanmean` guarded for all-NaN.
- Units: `dur = duration_h/24` then `dt/dur`, `ph2*P/dur` — consistent days → durations; `read_known` also divides by 24.

## second_vetter.py

**Bug 1 — key collision silently corrupts labels/views.**
Lines 36-37 (`key`), 54 (`v.drop_duplicates('_k')`), 86-87 (`lab[...].drop_duplicates('_k')` + `merge`).
`key` rounds period to 4 dp. Two distinct TCEs on the same star whose periods differ by <5×10⁻⁵ share a `_k`. `drop_duplicates` keeps one disposition, then `merge` assigns that single label to both metric rows — training labels become wrong. Same for views: one view applied to both candidates.
Fix: key on the exact `period_d` string (no rounding) or on `koi`; don't `drop_duplicates` silently (fail on collision).

**Bug 2 — `pass` dtype breaks v2.4 flag.**
Lines 108, 139: `m['pass'].astype(str) == '1'`.
If `pass` is read as float (any NaN elsewhere in the column ⇒ pandas yields float64), values stringify to `'1.0'`/`'0.0'`, so `v24` is always False — kills the `disagree` column and makes `v2.4 acc=` a constant 0/1.
Fix: `pd.to_numeric(m['pass'], errors='coerce').eq(1)`.

**Bug 3 — negative `depth_local` flips view sign.**
Line 57: `d = np.where(np.abs(d) > 0, d, np.nan)`. The guard only kills the exact-zero case. For non-transit / noise candidates (common in the FP class) `depth_local` can be slightly negative; then every block is divided by a negative number, inverting all shape features and teaching the model that inverted shapes are negative-class. Fix: `d = np.where(d > 0, d, np.nan)` (or normalize by `np.abs(d)`).

Other requested checks (for the record):
- Train/test split is by KIC (`GroupShuffleSplit`) — no same-star leakage; `reindex(columns=b['cols'])` restores training column order at scoring correctly.
- Calibration (`iso` on 5-fold OOF over train) applied to the all-row refit is the usual approximate approach — a mild distribution mismatch, not a bug.
- `disagree` nested `np.where` is correct (conditions mutually exclusive; NaN p → '').
