**HIGH — `use_sky` falls back to pooled for mirrored stars when `cen_offset_uncalibrated=1`**
- Quote: `pooled = (... or o.get('cen_offset_uncalibrated') == 1)`; `use_sky = (not pooled and o.get('cen_mirrored') == 1 ...)` (lines 837–848). Also the `centroid-sky-offset` warning is guarded by `not pooled` (line 857).
- Failure: A mirrored star (module 13) with fewer than 3 null offsets has `cen_offset_uncalibrated=1`, so `pooled=True`, `use_sky=False`. The pooled detector-frame offset then decides, although a real sky offset can cancel in the pooled frame. Example: sky offset 5 px at 8σ, pooled offset 1 px because of mirror cancellation → no fail, no `centroid-sky-offset` warning; only `centroid-uncalibrated`. This contradicts the new rule (“the pooled detector-frame rule decides unless the axes are mirrored”) and can pass a blend.
- Fix: separate “indeterminate” from “uncalibrated” for `use_sky`. For mirrored stars with known orientation and ≥2 fit quarters, use the sky fit unless the sky fit itself is indeterminate; if uncalibrated, still use sky (or at minimum emit `centroid-sky-offset`). Do not gate `use_sky` on `cen_offset_uncalibrated`.

**MEDIUM — missing `cen_sig_det` / `cen_offset_pix_det` silently skips the pooled centroid test**
- Quote: `if g('cen_sig_det') >= 3 and g('cen_offset_pix_det') > 3.0:` (lines 854–855) and `cs5, co5 = ... (g('cen_sig_det'), g('cen_offset_pix_det'))` (line 877).
- Failure: For a row without `cen_sig_det` / `cen_offset_pix_det` (e.g. legacy v2.3 rows re-scored with `--legacy-rows`, where `cen_sig`/`cen_offset_pix` are the detector-frame values), `g()` returns `NaN`, all comparisons are False, and no centroid failure or warning is emitted. A legacy row with `cen_sig=8`, `cen_offset_pix=5` passes the centroid test silently.
- Fix: when `cen_sig_det`/`cen_offset_pix_det` are absent and `cen_mirrored` is absent (legacy row), fall back to `cen_sig`/`cen_offset_pix` for the pooled test; otherwise mark the centroid test indeterminate and warn.

**MEDIUM — quarter-selection SNR compares unscaled depth to CROWDSAP-scaled error**
- Quote: `dq *= cq; vd *= cq * cq; cds_pix = cds_pix * cq` followed by `vd_sel = vd` (lines 333–334); selection uses `dref / math.sqrt(x['vd_sel']) >= 2` (line 382).
- Failure: `vd_sel` is the variance of the CROWDSAP-scaled depth (`dq = cq * PDC_depth`), so `sqrt(vd_sel) = cq * sigma_PDC`. The expected scaled depth is `cq * dref`, but the code uses `dref / sqrt(vd_sel) = dref / (cq * sigma_PDC)`, which is too large by `1/cq`. For `cq=0.5`, a quarter with true expected SNR 1.5 is admitted as 3.0. This biases the per-quarter sky fit, which the new mirrored-star rule now relies on.
- Fix: set `vd_sel = vd` before scaling `vd` by `cq*cq`, or store `cq` and use `dref * cq / sqrt(vd_sel) >= 2`.

**LOW — stale comment contradicts pooled CROWDSAP≤0 handling**
- Quote: `# (missing CROWDSAP -> 1; <= 0 -> indeterminate)` (line 621) vs `if np.isfinite(cwi) and 0 < cwi < 1 ...` (line 626).
- Failure: The comment says CROWDSAP ≤ 0 makes the pooled offset indeterminate, but the code leaves the raw offset unchanged; the following comment says the opposite. A reader can implement the wrong rule.
- Fix: remove the stale `<= 0 -> indeterminate` clause from the first comment or implement the stated indeterminate behavior.
