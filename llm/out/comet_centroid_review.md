## Verdict per part

**Sign of offset (i.e. does the regression return +d or −d?) — CORRECT.**
Physics says `shift = −g·d`, `g = f/(1−f)`, with `d = source − photocentre`. The design matrix column is `−g` (line 147), so `c = poly + coef[3]·(−g)` matches `c = poly − g·d` only when `coef[3] = +d`. `offset_px = coef[3] = +d = source − photocentre`. The docstring's "regressing on *g* gives −d" refers to naive regression on `g`; the code uses `−g` so the coefficient is `+d`. Consistent, correct.

**Coordinate frames — CORRECT.**
`MOM_CENTR1/2` are CCD col/row; TPF cube is `(ncad,nrow,ncol)` with `xx=col` (axis 1) and `yy=row` (axis 0); `wcs.world_to_pixel_values` returns `(col,row)` (FITS axis 1=col). Differences cancel the 0-/1-based offset and orientation; both scales are 1 px. `peak_stamp_xy = [pk[1], pk[0]] = (col,row)` matches. Fine.

**Time system — CORRECT.**
LC `TIME`, TPF `TIME`, and the hard-coded `t_dip` values are all BKJD. Consistent.

**Error calibration via nulls — CORRECT in principle.**
Fifty controls run the identical procedure and their std measures the same statistical error; `mad_err` guards against blown-out controls. No defect *except* degenerate-count issue below.

**Pathological-cadence guard in `difference_image` — BUG (lines 215–218).**
`fmax = f.max()` uses `np.max`, so any `NaN` in `f` (from `np.interp` on a NaN-contaminated `f_template`) gives `fmax=NaN` → `in_dip` all False → `np.nanmean(cube[in_dip])` is a NaN array → `np.nanargmax` raises `ValueError`. Worse, if the `f_by_time` lookup misses (rounding boundary, or template window ≠ TPF window), `fmax=0` → `in_dip = f >= 0` is **all True** → `in_img` becomes the mean of the whole quarter, silently corrupting the difference image. `centroid_measurement` has this guard at line 131; `difference_image` does not.
**Fix:** `fmax = np.nanmax(f)`; guard `if not np.isfinite(fmax) or fmax <= 0: raise`; and `in_dip = (f >= IN_FRAC*fmax) & (f > 0) & np.isfinite(f)`.

**Photocentre-vs-target reference frame — BUG (lines 330–336).**
`offset_px` is `d = source − out-of-dip photocentre`. Neighbour `offset_from_target_px = neighbour − target`, where `target` is the catalogue WCS position `(RA_OBJ,DEC_OBJ)`. These are only equal when the out-of-dip photocentre coincides with the target. The whole point of this test is to detect cases where a neighbour contributes to the aperture — exactly when photocentre ≠ target — so the comparison is wrong by `photocentre − target`. A source at the neighbour will appear offset by that error; a genuine blend will be mis-classified.
**Fix:** compute the out-of-dip photocentre in the same stamp frame (weighted centroid of `out_img`, or the out-of-dip `MOM` mean projected via WCS) and compare `neighbour_stamp − photocentre_stamp` with `offset_px`; equivalently convert `offset_px` to target frame by adding `photocentre − target`.

**`peak_noise` under-estimate (line 225) — BUG (minor).**
`noise = std(cube[out_dip])/sqrt(n_in)` neglects the median's variance. True per-pixel variance of `median(out) − mean(in)` is `σ²(π/(2 n_out) + 1/n_in)`. With `n_in ≈ 5–10`, the noise is under-stated by ~5–10 % and `peak_snr` is correspondingly inflated.
**Fix:** `noise = sqrt(var_out * (1/n_in + (π/2)/n_out))`.

**Control windows / insufficient valid nulls (lines 283–301) — BUG (minor).**
The `while` loop draws exactly 50 candidates that are never checked for gaps; `centroid_measurement` returns `None` for gap-hit windows and those are silently dropped. With a gap-heavy quarter (`n_controls` small), `np.std(..., ddof=1)` returns NaN for 1 element and `mad_err` returns 0 — a grossly under-stated error (or a crash in `np.median` of an empty list if none survive).
**Fix:** loop until 50 *valid* nulls are obtained (retry on `None`), or enforce a minimum count and refuse to report an error otherwise.

**Time-match by rounding (lines 215, 323) — FRAGILE, not strictly wrong.**
`round(x, 6)` (~0.086 s) works because Kepler LC and TPF `TIME` are bit-identical. But it is discontinuous at the rounding boundary, and a mismatch silently injects `f=0` for a whole cadence, which combined with the `fmax` bug above corrupts `in_img`. Tolerance-based matching (`np.searchsorted`/nearest within ~1e-3 day) would be safer. Not a failure in normal data.

**No bug found** in: offset sign, coordinate-frame handling, BKJD handling, or the null-based statistical-error calibration (beyond the degenerate-count case).
