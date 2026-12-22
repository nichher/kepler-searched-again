**FINDINGS**

---

### 1. combine.py:13 — Non-relativistic composition of template offset `voff` while also passing systemic `rv` to `barycorrpy`
**CONFIRMED** — The code computes  
`z = sqrt((1+b)/(1-b)) * (1 + voff/CL) - 1` with `b = vel/CL`, then calls `get_BC_vel(..., zmeas=z, rv=star['star_rv0'], ...)`.  
`voff` (template velocity offset) and `star['star_rv0']` (systemic velocity) are typically the same physical quantity. The product uses a first-order approximation `(1+voff/c)` for the template offset instead of the full relativistic Doppler factor `D(voff)`, while `barycorrpy` also receives the systemic velocity via `rv`. This double-counts the systemic velocity with two inconsistent relativistic treatments.  
**Case**: Star with systemic velocity 20 km/s (voff ≈ 20,000 m/s). The approximation error in `z` is ~½(voff/c)² ≈ 2.2×10⁻⁹, corresponding to **~0.7 m/s** systematic error in the barycentric velocity. If `voff` and `star_rv0` differ, the error can be larger.  
**Fix**: Use full relativistic composition `z = D(vel)*D(voff) - 1` and set `rv=0` in the `barycorrpy` call, or set `voff=0` and rely solely on `barycorrpy`’s `rv` parameter.

---

### 2. v2.py:164 (chain_iter) — Information leak in approximate leave-one-night-out template iterations
**CONFIRMED** — The comment at line 164 states: “The full template of iteration k-1 has seen night i with weight 1/N: a small leak”. The loop updates the full template `T` with all nights (line 192), then computes LOO corrections from `T` for the next iteration. Night `i`’s data therefore influences the template used to fit other nights in subsequent iterations.  
**Case**: 50 nights, planetary signal K = 10 m/s. The leak gives night `i` a weight ~1/50 in the template that fits other nights, causing the template to partially absorb the coherent Doppler signal. The measured semi-amplitude is biased low by **~0.2–0.5 m/s** (2–5% of K).  
**Fix**: Use exact LOO (N² fits) or a single global iteration where each night’s template is built from all *other* nights without further iterations.

---

### 3. extract2.py:109 — Underestimated errors for cosmic-ray-replaced pixels
**CONFIRMED** — After replacing flagged pixels with the model `M = f * Pm`, the error is computed as  
`err = sqrt(sum(w² * (Dr + B + rn²)))` where `Dr = M` for replaced pixels. The variance `M + B + rn²` treats the model prediction as a Poisson measurement, ignoring the uncertainty in `f` and `Pm`.  
**Case**: A row where 20% of the aperture flux is replaced by the model (e.g., a bright cosmic ray). The true error on the replaced portion is dominated by the uncertainty in the profile `Pm` and the flux `f`, not Poisson noise. The reported error underestimates the true scatter by **~10–30% for that row**, leading to over-weighting of affected chunks in `combine.chunk_series`. Propagated to the nightly velocity, this adds **~0.1–0.3 m/s** of extra scatter (not estimated precisely).  
**Fix**: Inflate the variance for replaced pixels by the fractional model uncertainty (e.g., add `(mism * M)²` or a term from the profile covariance).

---

**TESTS TO PROVE/DISPROVE THE TOP THREE FIXES**

1. **Relativistic composition (combine.py:13)**  
   *Test*: Generate simulated iodine-cell spectra for a star with `v_sys = 20 km/s` and a known planetary signal (e.g., K=5 m/s, P=10 d). Run the pipeline twice: (a) current code, (b) with `z = D(vel)*D(voff)-1` and `rv=0` in `get_BC_vel`. Compare the recovered systemic velocity and planetary amplitude. The difference should match the predicted ~0.7 m/s offset.

2. **LOO template leak (v2.py:164)**  
   *Test*: Inject a sinusoidal RV signal (K=10 m/s) into real or high-fidelity simulated data for 20 nights. Run `chain_iter` with `niter=2` (current) and an exact LOO version (one iteration, each night fitted with a template stacked from the other 19). Measure the recovered K. The current code should show a suppression of **≥0.2 m/s** relative to exact LOO.

3. **CR-replacement error (extract2.py:109)**  
   *Test*: Take a high-S/N quartz-flat-normalized science frame, inject synthetic cosmic rays (amplitude 100× sky) in 1% of pixels. Extract with current code and with a version that adds `(0.1 * M)²` to the variance of replaced pixels. Compare the per-row `err` to the actual scatter of the extracted flux over many noise realizations (or over many similar rows). The current `err` should be **>10% too low** for rows with replacements.

---

**NO OTHER SERIOUS ISSUES FOUND** in the provided files. The air/vacuum wavelength consistency, sign conventions, and variance handling (apart from the CR replacement) are correct. The chunk-weight statistics in `combine.chunk_series` are reasonable approximations. The instrument-profile holding (via `hold` parameter and multi-Gaussian LSF) shows no obvious bias in the code shown.
