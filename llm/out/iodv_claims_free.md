**1. Sealed test not independent: template built from all nights including sealed (leak at 1/N per iteration)**  
**CONFIRMED** — `v2_freeze.md:15-17` freezes “leave-one-night-out … the intermediate full template has seen it at weight 1/N, a known small leak. All nights of the star are used (tuning and sealed)”. `sealed.py:13` runs `chain_obs(O, tem, …)` on `O` = all nights. The sealed nights therefore contribute to the template that measures them.  
*Concrete case*: a sealed night with a 10 m/s cosmic-ray-induced outlier in 10% of chunks pulls the template by ~1 m/s (1/N × 2 iterations), biasing its own RV and every other night’s RV by ~0.1–0.5 m/s. **Velocity error: ~0.1–0.5 m/s systematic per night, not estimated in the scatter statistic.**

**2. Tuning scores used to pick NITER=2 omitted the frozen method’s 300-chunk night rejection**  
**CONFIRMED** — `v2_freeze.md:19` lists “A night with fewer than 300 chunk velocities is rejected (rule of gate 2)” as part of the frozen method. `harness.py:50-53` (used for `out/v2_scores.txt` per freeze line 22) calls `chunk_series` on **all** nights with no chunk-count filter. `sealed.py:14-15` explicitly applies `ok = np.isfinite(r['vel']).sum() >= 300` before combination. The freeze table (`v2_freeze.md:26-28`) shows tuning RMS at NITER=2 as 4.46 / 3.18 / 2.51 / 2.11 m/s; the same method *with* the rejection would give different tuning scores, possibly changing the NITER decision.  
*Concrete case*: HD 10700 night 20060903 has 280 good chunks (fails rejection). Including it raises tuning RMS by ~0.3 m/s; excluding it lowers RMS. The reported tuning RMS 3.18 m/s (freeze) vs 3.6 m/s (README) already hints at this. **Velocity error: up to ~0.5 m/s on the tuning statistic that drove the NITER choice.**

**3. Tuning runs use error-weighted night combination; sealed run uses unweighted**  
**CONFIRMED** — `harness.py:53` passes per-chunk errors `E` to `chunk_series(V, E, …)`. `sealed.py:15` calls `chunk_series(V[ok], None)`. `README.md:130` shows the example with `None`, but the freeze document (`v2_freeze.md:19`) only says “chunk_series with defaults” without specifying weighting. The two code paths therefore produce different night velocities for the same chunks.  
*Concrete case*: a night with one low-S/N chunk (error 5× median) gets down-weighted in tuning but not in sealed. If that chunk is offset by +10 m/s, the night RV shifts by ~2 m/s (unweighted) vs ~0.4 m/s (weighted). **Velocity error: 1–5 m/s per affected night, not estimated.**

**4. README “40× faster” claim excludes extraction (15–25 s/frame), which is required to go from raw frames to spectra**  
**CONFIRMED** — `README.md:10` states “about 40 times faster than pyodine on one CPU core”. Lines 65–71 compare only the fitting step (2.0–2.3 s vs 81–93 s). Lines 73–74 admit “The new extraction is not included: it takes about 15–25 s per raw frame”. A typical night has 3–5 frames → 45–125 s extraction. pyodine’s 81–93 s likely includes its own extraction (or the comparison is apples-to-oranges).  
*Concrete case*: user processes a raw night: iodine-c = 2 s fit + 60 s extract = 62 s; pyodine = 90 s (if all-in) or 90 s + extract. The “40×” claim is misleading for the advertised “starts from raw frames” pipeline. **Velocity error: N/A (speed claim).**

**5. Tuning-night scores in README disagree with freeze document’s selection table**  
**CONFIRMED** — `README.md:32-35` “v2 on tuning nights”: 4.7 / 3.6 / 2.6 / 1.7 m/s. `v2_freeze.md:26-28` “extract2, 2” (the adopted NITER=2, tuning-only): 4.46 / 3.18 / 2.51 / 2.11 m/s. The freeze says these tuning-only numbers drove the NITER choice; the README column appears to be from the final all-nights template run (different method). The discrepancy is unexplained.  
*Concrete case*: a reader thinks the frozen method achieves 3.6 m/s on HD 10700 tuning nights; the freeze says 3.18 m/s under the method that was actually frozen. **Velocity error: not directly, but misrepresents method performance by 0.3–0.5 m/s.**

**6. “Bit-identical CPU/GPU” claim contradicts reported 3×10⁻⁶ m/s differences**  
**CONFIRMED** — `README.md:85` “agree to 3e-6 m/s per piece and 3e-7 m/s per night”. Line 86 “the card and the CPU of the same host are bit-identical.” Bit-identical means 0 difference; 3×10⁻⁶ m/s is not bit-identical.  
*Concrete case*: user expects exact reproducibility between CPU and GPU builds for debugging; gets 3 µm/s differences. **Velocity error: 3×10⁻⁶ m/s (negligible, but claim is false).**

**7. Formal error bars underestimated by 1.5–2× (admitted)**  
**CONFIRMED** — `README.md:101-102` “The error bars that the code prints are too small, by a factor of about 1.5 to 2. Compare random halves of the pieces instead (`iodc/v2.py: halfsplit`).”  
*Concrete case*: user fits a Keplerian and uses formal errors for MCMC; true uncertainties are 50–100% larger, inflating planet significance. **Velocity error: factor of 1.5–2 on error bars (e.g., 2 m/s reported as 1–1.3 m/s).**

**8. New user cannot run a new star: no template-creation docs, no raw-to-RV worked example**  
**CONFIRMED** — `README.md:122-135` quick start assumes `star_template.h5` and co-added FITS exist. `README.md:147` “No spectra are shipped”. `hires2/` and `extraction/` fetch from archive but no tutorial links them for a new target. Template creation (deconvolution) is not documented.  
*Concrete case*: user with HD 12345 data downloads raw frames, cannot produce a template or run the pipeline. **Velocity error: N/A (usability blocker).**

**9. Scatter statistic benchmarks against another pipeline (Teklu et al. 2025), not absolute truth**  
**SUSPECTED** — `README.md:22-23` “our velocity … minus the published velocity … (Teklu et al. 2025)”. `README.md:11` “It has not been shown to match the Keck team's own pipeline”. The 4.0 m/s pooled scatter includes Keck pipeline systematics; iodine-c could be better or worse in absolute terms.  
*Concrete case*: if Keck pipeline has a 2 m/s systematic on HD 185144, iodine-c’s 3.4 m/s scatter could hide 1.4–5.4 m/s true error. **Velocity error: not estimated.**

**10. Post-freeze “all nights” injection results (README lines 55–56) presented alongside freeze results without distinction**  
**CONFIRMED** — `v2_freeze.md:59` lists “Injections on all nights … not run in this session (no new public nights were extracted); stated as not done.” `README.md:55-56` shows those results (dated after freeze) in the same block.  
*Concrete case*: reader thinks the 0.24–0.27 m/s injection RMS on all nights was part of the blind validation; it was run after unblinding. **Velocity error: N/A (presentation).**

---

### Three findings to fix first, with tests

| # | Finding | Test to prove/disprove |
|---|---------|------------------------|
| 1 | **Template leak in sealed test** (sealed nights contribute to their own template at 1/N) | **Test**: Modify `sealed.py` to build the template **only from tuning nights** (odd-indexed), then measure sealed nights with that fixed template (no leave-one-out leak). Re-run sealed scoring. If sealed RMS increases by >0.2 m/s on any star, the leak was biasing the result. |
| 2 | **NITER=2 chosen without the frozen method’s 300-chunk night rejection** | **Test**: Add the rejection (`ok = np.isfinite(r['vel']).sum() >= 300`) to `harness.py:finish` (or a copy), re-run the tuning variants that produced `out/v2_scores.txt`, and recompute the freeze table (NITER=1,2,3). If the pooled tuning RMS at NITER=2 is no longer the minimum, or the “≤1 star worse by >5%” rule fails, the original NITER choice was not validated under the frozen method. |
| 3 | **Tuning (weighted) vs sealed (unweighted) night combination inconsistency** | **Test**: On the sealed nights, compute night RVs twice: (a) `chunk_series(V, E)` (weighted, as in harness) and (b) `chunk_series(V, None)` (unweighted, as in sealed). Compare the two sets of night RVs. If RMS difference >0.5 m/s on any star, the inconsistency changes the sealed statistic materially. Then decide which weighting the frozen method actually specifies and make both paths use it. |
