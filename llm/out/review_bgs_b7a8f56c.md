1. **Pooled fallback:** The three triggers are wired: per-quarter shift/sky indeterminate via `cen_indeterminate=1` at `vet_periodic.py:574-575`; offset indeterminate via `cen_offset_indeterminate=1` at `:587-588`; fewer than 3 calibrated null offsets via `cen_offset_uncalibrated=1` at `:568-571`. `verdict()` selects the pooled rule at `:701-705`, and determinate/calibrated rows keep the v2.4 rule at `:706-707`. However, a NaN `cen_sig_det` or `cen_offset_pix_det` makes both pooled comparisons false, so the row gets neither `centroid-offset-pooled` nor `centroid-check`; it only gets the generic `centroid-indeterminate`/`centroid-uncalibrated` warning at `:718-721`. Thus it can bypass the pooled centroid fail/check. With no WCS and NaN `cen_sig`/`cen_offset_pix`, it can remain silent entirely (pre-existing no-WCS path).

2. **`cen_offset_converged` / null offsets:** Correct. The flag is set at `vet_periodic.py:344`, copied at `:583-584`, and a non-converged fit is forced indeterminate at `:587-588`. Null offset calibration excludes non-converged fits at `:558-559`.  
   
3. **Hessian check:** Correct. `H` is symmetrised at `:357`, eigendecomposed at `:358`, and required positive definite with scaled tolerance `lambda_min > 1e-8 lambda_max` at `:359`; `lambda_max <= 0` is caught by `ev.max() <= 0`. Since `m2lnl` is `-2 ln L`, the Hessian should be positive definite at the minimum and `cov = 2 H^-1` at `:361` has the correct sign/factor. Non-finite Hessians/eigenvalues are rejected.

4. **Null-only quarters comment:** Present and adequate at `vet_periodic.py:279-283`.

**New issues/tests:**
- **High (test):** `test_v24_pooled_centroid_fallback` calls `verdict(**base, ...)` at patch lines 14, 16, 18, 21, but `verdict` requires `(o, min_events, ...)` (`vet_periodic.py:665`). This raises `TypeError` and the test does not execute.
- **Low/Medium (production):** New pooled branch at `vet_periodic.py:701-705` can now skip a previously applicable per-quarter fail/warn when pooled is selected, e.g. uncalibrated offset, if the detector-frame values are NaN; only the generic warning at `:720` remains.
- **Low (test coverage):** `test_v24_unconverged_or_singular_offset_is_indeterminate` (patch lines 26-40) only forces `res.success=False`; it never creates a near-singular Hessian, so the “singular Hessian -> indeterminate” part claimed by its comment is not tested.
