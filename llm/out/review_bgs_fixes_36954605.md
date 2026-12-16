## 1. Fix status

- **A1 — fixed correctly.** `centroid_on_sky` now returns `offset_indeterminate=True` when the optimizer fails/non-finite and when the Hessian is not positive definite, instead of `inv(A0)` fallback (`vet_periodic.py:318-338`, patch hunk `@@ -307,6 +318,9` and `@@ -319,7 +333,8`).
- **A2 — fixed correctly.** `verdict` now warns `centroid-indeterminate` for either `cen_indeterminate == 1` or `cen_offset_indeterminate == 1` (`vet_periodic.py:674-675`, patch hunk `@@ -634,15 +664,15`; test added in `tests/py/test_vet_v24.py`).
- **A3 — partly fixed.** `REAL_CD` and `test_v24_real_season_matrices_ordinary_and_module13` cover 7619120, 7604328 and 9463288, but the module-13 offset is computed as `v / |v| * 6.0 * 3600`, i.e. 6 degrees, not 6 arcsec; the test therefore does not prove the intended arcsec-scale behaviour (test patch hunk `+def test_v24_real_season_matrices...`).
- **A4 — fixed correctly.** `centroid-disagree` now compares `cen_shift_sig_raw` with `cen_sig_det`, both raw significances (`vet_periodic.py:665-670`; updated warnings test).
- **A5 — partly fixed.** Shift and offset null scales are separated (`cen_scale_shift`, `cen_scale`; `vet_periodic.py:510-543`), but when there are <3 offset nulls it still falls back to the shift scale for the offset (`cen_null_scale_from_shift`), and the null offset fit mixes real `dq/vd` with the null epoch’s `cds` cross-covariance.
- **A6 — fixed correctly in the test.** `window_cov(..., return_windows=True)` exposes the actual windows and the test checks every window has consecutive cadence spacing `< 1.5*CAD` and none spans the gap (`vet_periodic.py:216-227`; test patch `test_v24_windows_do_not_cross_gaps`). Minor API caveat: `return_windows=True` returns before the normal `len(means) < min_windows`/conditioning checks.
- **A7 — fixed, but the statistical bound is weak.** Additive `+0.3` arcsec tolerances were removed; coverage uses `n=60`, threshold `hits >= 52` (86.7%). That is a valid one-sided binomial bound, but it is far from a 90 % coverage guarantee.
- **B (expected-SNR quarter selection) — partly fixed.** It no longer selects on the per-quarter measured `dq/sqrt(vd)`; it uses `depth_ref=depth` / `sqrt(vd)` (`vet_periodic.py:292-299`). But `depth` is still the measured mission-average depth from the same light curve, not an independent expected depth/SNR, so residual selection correlation remains.
- **B (CROWDSAP 0) — fixed correctly.** `cw = h[1].header.get('CROWDSAP')`; `0` is preserved, only missing is NaN (`vet_periodic.py:77-80`).

## 2. New bugs / issues introduced

- **Wrong units in the new A3 test.** `off = tuple(v / np.hypot(*v) * 6.0 * 3600)` in `test_v24_real_season_matrices_ordinary_and_module13` makes a 21,600 arcsec = 6 deg offset, not 6 arcsec. The test may pass but does not test the realistic arcsec regime; likely should be `* 6.0` (or explicitly convert degrees correctly).
- **Null-offset likelihood mixes epochs.** In `centroid_on_sky`, `fix_dq` replaces `dq, vd` with the real epoch’s values after `cds_pix` was computed from the null-epoch `C3` (`vet_periodic.py:265-270`). The null offset fit therefore uses real depth/error but null-epoch shift-depth cross-covariance. If `d_q` is treated as a fixed regressor, `vd`/`cds` should be zero; or if random, the cross-covariance should be consistent with the fixed depth.
- **Fallback still applies the wrong statistic to the offset.** `elif len(nulls) >= 3: cen_scale = cen_scale_shift` (`vet_periodic.py:535-539`) retains the original A5 issue when offset nulls are unavailable. It is flagged, but the offset significance is still scaled by the shift null scale.
- **`window_cov(return_windows=True)` bypasses validity checks.** It returns `wins` before checking `len(means) < min_windows` and covariance finiteness/conditioning (`vet_periodic.py:216-227`). Only used by the test here, but the API can return windows from a call that would be `None` in production.
- **`res_o.success` may be a strict new source of indeterminacy.** Nelder-Mead can set `success=False` on iteration exhaustion even with a finite usable optimum; this will now produce `offset_indeterminate` more often. Probably intentional, but it increases warnings.

## 3. A7 coverage threshold

The test uses the 2-D 95 % ellipse `chi2_2 < 5.99` (not a 3-sigma region; it is ~2.45 sigma radially). With `hits >= 52` of 60, the test rejects only when observed coverage is below `52/60 = 86.7 %`.

- At true coverage `p=0.95`, false-fail is `P(X < 52) ≈ 0.3 %`.
- At true coverage `p=0.90`, false-fail is `P(X < 52) ≈ 14 %` (passes 86 % of the time).

So the threshold is sensible only as a coarse CI guard against gross undercoverage; it is not a reliable test of 90 % coverage. CI flake rate is about 0.3 % if the covariance is correctly calibrated at 95 %, but about 14 % if true coverage is 90 %. For a stronger 90 %-coverage check, increase `n` and/or use a proper binomial lower bound.

## 4. Effect on real candidates

Yes, plausibly:

- **More `centroid-indeterminate` warnings:** optimizer/Hessian failures now become indeterminate, and the new expected-SNR quarter selection can leave no fit quarters for low-SNR candidates. Because indeterminate offset sets `cen_sig = NaN` and `cen_offset_pix = NaN`, such rows cannot trigger `centroid-offset` failure or `centroid-check`; they instead only warn. Thus some candidates that previously failed `centroid-offset` via a fallback covariance could now pass with a warning.
- **Fewer `centroid-disagree` warnings:** raw-vs-raw avoids the old calibrated-vs-raw asymmetry.
- **Offset significance can move either way:** `cen_sig` now uses the offset null scale instead of the shift null scale; when offset nulls are unavailable it falls back to the old shift scale.
- **CROWDSAP change is output-only** in this file; `verdict` does not use `crowdsap`, so pass/fail should not change from that.

## 5. Still to fix before merge

- **High:** Fix the A3 test offset units (`6.0 * 3600` → arcsec conversion) so the module-13 test actually exercises a realistic arcsec offset.
- **High/Medium:** Correct the `fix_dq` null-offset covariance: do not combine real `dq/vd` with null-epoch `cds`; make the fixed-depth likelihood internally consistent.
- **Medium:** Remove or change the `cen_scale = cen_scale_shift` fallback for offsets; leaving `cen_scale=1` or marking offset calibration indeterminate is safer than applying the shift scale.
- **Medium:** For B, either use a truly independent expected depth/SNR or explicitly document that the global measured depth is an acceptable approximation; current code still has residual selection bias.
- **Medium:** Confirm that an indeterminate offset should only warn, not fail; currently it can convert a previous centroid-offset failure into a pass with `centroid-indeterminate`.
- **Low:** Move `return_windows=True` handling after validity/min-window checks, or document it as a diagnostic-only path.
- **Low:** Consider making `CROWDSAP` parsing robust to empty-string/non-numeric header values (`float(cw)` can raise).
