### 1. Code review — can the joint template absorb a velocity signal?

**Verified correct**: units, signs, relativistic Doppler (line 38), weighting (line 36), sigma-clipping (lines 50–55), minimum-epoch guard (line 57), gain parameter (line 68).

**Critical flaws / unproven claims**:

| Issue | Location | Why it matters |
|-------|----------|----------------|
| **`flat_model` may not represent a “flat template”** | `tsolve.py:14–18` | `ChunkSet` is given `tem.flux` but `TEM=0`. If the stellar continuum lives in `tem.flux`, `TEM=0` removes it → `MI` is *not* “iodine × continuum” but iodine on a flat (or zero) continuum. Then `Q = res/MI/td` injects continuum-shape errors into the template correction. |
| **Orthogonality claim is unenforced** | `tsolve.py:8` (docstring) | “Residual orthogonal to dModel/dv at its own fitted velocity” holds for the *current* fit, but the correction `dT` is added to the *template*, which changes dModel/dv for *all* epochs. With few epochs (N=4–5) the van Cittert loop can rotate template errors into a coherent velocity signal. |
| **Self-inclusion with few epochs** | `tsolve.py:68`, `29` | Each epoch is refit with a template that already contains its own previous residuals (no `exclude` used in reported runs). For N=4 nights, leave-one-out changes the stacked correction by ~25% — a direct overfitting path. |
| **No regularisation on `dT`** | `tsolve.py:40–61` | Only sigma-clipping and `cnt < max(2, 0.3*N)` guard. A high-frequency template wiggle that fits noise in 2/4 nights survives and is added to the template. |
| **Iodine residuals leak via `MI`** | `tsolve.py:36` | `Wt ∝ MI²/flux`. If `MI` has wrong continuum (see row 1), weights are wrong and iodine-model errors are up/down-weighted incorrectly. |
| **Velocity filter `vmax=1500 m/s`** | `tsolve.py:30` | Chunks with `|V_chunk - V_night - off| > 1.5 km/s` are dropped. For a star with real RV jitter >1.5 km/s (not 55 Cnc / HD 9407) this would clip the signal itself. |
| **`isolve.py` atlas correction uses per-chunk “winner-takes-all” weighting** | `isolve.py:28` | `new = w > W[n]` keeps only the highest-weight epoch per pixel. With few epochs this picks noise spikes, not the median. |

**Degeneracies**:  
- **Zero-point**: A constant offset in `tem.flux` is absorbed by the `TEM` parameter per chunk — *not* degenerate with velocity.  
- **Slope**: A linear trend in `tem.flux` vs. wavelength *is* degenerate with a velocity slope (template lines systematically shifted mimic a Doppler trend). The joint solve *can* absorb a long-term velocity drift into the template if the drift is coherent across the observed epochs.

---

### 2. 55 Cnc improvement — template error or something else?

**The improvement is real but the evidence is ambiguous**.

| Observation | What it suggests | Alternative explanation |
|-------------|------------------|-------------------------|
| Initial scatter 18.5 → 7.7 m/s (iter 1) | Template was a *large* error source | Initial template could be from a different star / very low S/N; any reasonable refinement would help |
| Slope 0.90 → 0.98–1.00 | Velocity scale recovered | Slope error is classic template-mismatch signature — but could also be a wavelength-solution scale error that the template correction accidentally fixes |
| Scatter *increases* after iter 2 (7.7 → 8.9 m/s) | **Overfitting starts at iter 3–4** | The “best” iteration is cherry-picked; the method has no convergence criterion |
| Co-added per night, few nights | Small ensemble → high variance in stacked correction | With ~10–20 nights, the template correction has ~30% sampling noise; the slope improvement could be a chance alignment with the published velocities |

**Decisive test**: Re-run the joint refinement **excluding 55 Cnc itself** (use only other stars’ epochs to build the template), then fit 55 Cnc. If scatter stays ~8 m/s and slope ~1.00, the template error was global. If it reverts to 18 m/s, the 55 Cnc data *self-corrected* — circular.

---

### 3. HD 9407 unchanged night-to-night scatter — remaining error budget

**Interpretation**: Fit residuals (χ²) drop (0.91% → 0.66%) but nightly RV scatter does not. The template refinement fixed *static* template errors (same for all epochs); the remaining 4 m/s scatter is **epoch-variable**.

**Likely causes in order, each with a cheap decisive test**:

| Rank | Cause | Cheap decisive test |
|------|-------|---------------------|
| 1 | **Instrumental profile (LSF) changes night-to-night** (focus, temperature, pressure) | Plot nightly RV offset vs. focus encoder / thermometer / pressure sensor. Correlation → instrumental. |
| 2 | **Wavelength zero-point drift** (ThAr/FP/laser comb drift not tracked) | Fit telluric lines (O₂, H₂O) in same exposures; their measured RV should be zero. Nightly telluric RV = instrumental zero-point. |
| 3 | **Telluric contamination varying with airmass/humidity** | Mask deep telluric regions (>1% depth), re-fit. Scatter drops → tellurics. |
| 4 | **Iodine cell temperature/pressure changes** (line depths shift) | Correlate nightly RV residuals with fitted `IOD` parameter. Slope ≠ 0 → iodine model error. |
| 5 | **Photon-noise floor** | Compute expected RV error from `flux`, `S/N`, line density per night. If ~4 m/s matches → fundamental limit. |
| 6 | **Stellar jitter** (even “quiet” stars have ~1–2 m/s) | Observe another quiet star (τ Cet, HD 10700) same nights. Common-mode scatter → instrumental; uncorrelated → stellar. |

---

### 4. Minimum tests that must pass before a science claim

No padding. Each test is binary (pass/fail) and concrete.

| # | Test | Pass criterion |
|---|------|----------------|
| 1 | **Injection recovery on *real* noise** (not synthetic) | Inject Keplerian signals (P=10–1000 d, K=1–10 m/s) into *actual* 55 Cnc / HD 9407 residuals, re-run full pipeline (tsolve + fit). Recovered K within 5% of injected, zero false positives at 3σ. |
| 2 | **Leave-one-night-out template stability** | Re-run `tsolve.refine` 5× (for HD 9407’s 5 nights), each time excluding one night. The excluded night’s RVs (fit with the other 4’s template) must agree with the full-template RVs to <0.5 m/s rms. |
| 3 | **Split-ensemble consistency** | Randomly split epochs 50/50, build two independent templates, fit all epochs with both. RV difference < 0.5 m/s rms per epoch. |
| 4 | **Iodine atlas independence** | Run full pipeline *with* and *without* `isolve.py` atlas correction. Final RVs must agree to <0.3 m/s rms. |
| 5 | **Telluric masking invariance** | Mask all pixels with telluric depth >0.5% (using a telluric model), re-fit. Nightly RVs shift <0.3 m/s. |
| 6 | **Chunk-level consistency** | For each epoch, compute RV from each chunk individually. Weighted rms of chunk RVs about the epoch mean must match the formal error (χ²/dof ≈ 1). |
| 7 | **Velocity standard star** | Observe a known RV-stable star (τ Cet, HD 10700) ≥5 nights same semester. Nightly scatter ≤ photon-noise prediction. |
| 8 | **Iteration convergence** | `dT` rms (line 61) must decrease monotonically and fall below 0.1% of `tem.flux` by iter 4. Non-monotonic scatter (55 Cnc: 7.7→8.9) must be explained or the run rejected. |
| 9 | **No self-inclusion bias** | Run with `exclude=[n]` for each night `n` (line 29). The correction `dT` for chunks *only observed on night n* must be zero (they’re excluded). Chunks observed on other nights must change <1% when night `n` is excluded. |
|10| **Published velocity comparison is not circular** | The “published velocities” used for scoring must come from a *different* telescope/instrument/pipeline. If same data, different reduction only — state explicitly. |

**If any test fails, the velocities are not science-ready.**
