1. **verdict_from_draws / analyze**
   - **Bug, line 616:** `ids = [s for s in ids if ... np.all(np.isfinite(S[s]))]` drops any source with even one non-finite draw. That removes the source from all draws and can let another source “win 100%” because of one NaN. `analyze` pre-filters the signal ensemble with `okd`, but `noise_only` and direct calls do not. **Fix:** build one common finite-draw mask over all candidates, slice every `S[s]` by that mask, and only drop a source if it has no finite draws; also guard zero valid draws.
   - **Bug, lines 759–763:** the signed projection uses `phi = atan2(SB, SA)` from the summed nominal vector. If `SA≈SB≈0` (cancelling/anti-phase signals), `phi` is arbitrary and the winner depends on an arbitrary phase. **Fix:** if `hypot(SA,SB)` is small relative to the sum of nominal amplitudes, either use the phase of the strongest nominal source or declare the phase ambiguous/inconclusive rather than projecting onto an arbitrary direction.
   - **Bug, lines 767–770:** in `combine_harmonic`, if one TPF’s draw is `None` or lacks candidate `c`, `_avg_ab` silently averages only the remaining TPFs. The draw stays finite and is not excluded by `okd`, so a failed TPF draw is treated as a full ensemble draw. **Fix:** require every TPF in `Wd[c]` to have a finite value for draw `d`; otherwise set that draw to `NaN` so `okd` rejects it.
   - Otherwise the signed-depth transit statistic is consistent (positive depth for a decrease).

2. **make_draws / draw_positions / PRF scale**
   - **No bug.** Sky east/north offsets are converted with RA scaled by `cos(dec)`, then WCS; detector-frame `pixoff` is added after WCS; target is fixed at index 0; `prf_image(scale)` correctly widens the PRF and renormalises.

3. **fit_global / K2 per-cadence shifts**
   - `fit_global` refit per draw is fine. Reusing nominal K2 pointing shifts is conceptually acceptable because they represent spacecraft pointing.
   - **Bug, lines 343–348:** `nominal_shifts` builds the flux-weighted composite image from Gaia `G` magnitudes (`gG = ...; cs = 10**(-0.4*(gG-gG.min()))`) instead of the fitted median-image fluxes `tp.c0[:-1]`. The faint-composite component is also assigned `tp.G0`, which is not its effective magnitude. This biases the K2 shift solution. **Fix:** use the fitted median-image component coefficients, e.g. `cs = np.maximum(tp.c0[:-1], 0)`, normalised as needed.
   - **Bug, line 419:** in the `percadence` branch, `medflux = np.r_[cs, c0[-1]]` reports/uses the Gaia-derived `cs` as source median fluxes instead of the fitted `c0[:-1]`. **Fix:** use `medflux = c0` (or the fitted source coefficients from the current median fit) in both branches.

4. **harm_measure / combine_harmonic**
   - **Bug, line 514:** `res[idx][m]` samples the full residual array, where `res` is zero outside the clipped/masked cadences `m`. Thus clipped cadences can be resampled as artificial zero residuals, biasing bootstrap variance downward and breaking the exact `coef + pinv(A) r*` model. **Fix:** resample residuals only from fitted cadences. E.g. set `res[~m] = np.nan`, and build `r*` from finite residuals only; for common indices across sources, use a common valid cadence mask or map missing cadences to nearest valid residuals.
   - **Bug, line 768:** same missing-TPF draw issue as item 1; require complete TPF coverage per draw.
   - Kappa scaling and between-TPF chi inflation themselves look consistent.

5. **Transit path**
   - Common whole-event bootstrap index across sources is fine; off-phase empirical error pooling is conceptually fine.
   - **Bug, lines 775–845 / 823:** `event_depths` returns absolute flux drops in e-/s, but `combine_transit` pools depths across TPFs with no flux/kappa normalisation, unlike `combine_harmonic`. If target/source flux scale differs between TPFs, pooled depths and weights are on inconsistent scales. **Fix:** compute `kappa` for each TPF as in `combine_harmonic` and divide each TPF’s depths by `kappa` (better: by that source’s median flux ratio per TPF), with weights scaled by `kappa**2`; apply the same to the off-phase pooling.
   - **Bug, line 797:** if `NE=0`, `rng.integers(0, NE, NE)` raises. **Fix:** guard `NE==0` and return an inconclusive/empty result.

6. **run_injections**
   - **Bug, line 889:** transit injections use no `kap` scaling while the transit depths are absolute-flux depths; this is inconsistent with a pooled/normalised transit combination. **Fix:** scale per-TPF injection amplitudes consistently with the flux/kappa convention used by `combine_transit` (or inject fractional depth × per-TPF source flux).
   - **Bug, lines 909–911:** harmonic injection recovery reuses `Wd[s]`, whose weights were computed from the nominal period `P`, to combine coefficients measured at the injection period `Pi`. Those variances are period/model dependent. **Fix:** compute injection-period weights from `base[s]['var_iid']` measured at `Pi`, or run a bootstrap at `Pi`.
   - Baseline subtraction and frac normalisation otherwise look correct for the harmonic cosine injection.

7. **PRF**
   - Clipping before normalising and per-phase renormalisation in `prf_image` are correct.
   - **Minor bug, line 119:** `check_prf_norm` calls `lattice_sum(..., clip=False)` while the actual rendered image uses clipped values before normalisation. This can reject a PRF because of spline undershoot even though the clipped/renormalised image is phase-independent. **Fix:** check the same clipped quantity used by `prf_image` (or clearly make the raw check non-fatal).

8. **WLS / cond_number**
   - **No bug.** `w ∝ 1/σ` applied as `A*w` gives the correct `1/σ²` least-squares weighting; column-normalised condition number is scale-free and appropriate.
