1. **Correct.** `tests/py/test_vet_v24.py:178` changes the module-13 offset to `v/|v| * 6.0` (6 arcsec on sky), not degrees; still large enough for detector-vs-sky separation.

2. **Mostly correct, with a caveat.** In `fix_dq` mode (`tools/analysis/vet_periodic.py:273-286`) the likelihood is now internally consistent for quarters present in `fix_dq`: `dq` fixed to the real quarterly depth, `vd=0`, `cds_pix=0`, so `S=Cq`. However, for quarters absent from `fix_dq`, `dq=depth_ref` and `vd_sel` remains the null epoch’s `vd` (`:280-283`, used in selection at `:314-315`). Thus the null fit can include null-only quarters not present in the real estimator. In an ideal Gaussian model the offset-sig² distribution is still chi2₂, but with red-noise/covariance estimation it is not the same quarters/weights as the real estimator and can bias calibration.

3. **Correct.** The old shift-scale fallback is removed; with `<3` usable offset nulls `cen_scale` remains 1.0 and `cen_offset_uncalibrated` is set (`tools/analysis/vet_periodic.py:559-562`), and the row warns `centroid-uncalibrated` (`:697-698`).

4. **Partially correct.** `maxiter=20000`, `offset_converged`, and non-finite rejection are at `tools/analysis/vet_periodic.py:337-343`. The PD check (`:351-354`) checks `eigvalsh(cov)` from `cov=2 inv(H)` with only `<=0`, no tolerance; mathematically equivalent to H PD in exact arithmetic, but near-singular H is accepted and H is not symmetrized/checked directly. Also, `offset_converged` is not propagated to the final row and is not used in `verdict`, so a finite non-converged point with a locally PD Hessian can be accepted and can pass/miss `centroid-offset` incorrectly (`:337-343`, verdict around `:686-688`).

5. **Partially correct.** Empty/missing CROWDSAP -> NaN is correct (`tools/analysis/vet_periodic.py:79-84`). `window_cov(return_windows=True)` is commented test-only (`:228`). The quarter-selection note is only an inline comment (`:310-313`), not added to the docstring.

**New bugs**
- **Medium:** `offset_converged` is stored only in the internal `sky` dict (`tools/analysis/vet_periodic.py:340`) and never copied into the `vet()` output row (`:563-576`), so it is not reported in metrics.
- **Medium:** PD check uses `eigvalsh(cov) <= 0` with no tolerance (`tools/analysis/vet_periodic.py:351-354`); a near-singular but numerically positive Hessian can pass. Check `H` directly with a scaled tolerance.
- **Medium:** Non-converged Nelder-Mead results are accepted whenever finite and Hessian-PD, and `offset_converged` is ignored by `verdict` (`:337-343`, `:686-688`), so a premature point can produce a misleading `centroid-offset` result.
- **Low/Medium:** Mission-depth fallback adds null-only quarters to the null estimator (`:280-285`, `:314-315`); this changes the null estimator relative to the real fit and can bias red-noise calibration.
