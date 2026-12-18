### Verified Correct
- **Transit Masking & Gap Handling (`other_mask`, lines 198–208):** Correctly identifies and masks cadences of other known planets/EBs within $\pm 1$ duration using modulo wrapping, while skipping harmonic period matches ($1\times, 2\times, 0.5\times, 3\times, 1/3\times$).
- **Secondary Eclipse Phase Scan Window Exclusion (lines 555–565):** Phase-wrapping `min(p0, 1 - p0) * P < dur` correctly prevents phase-folded secondary eclipse scan windows from overlapping the primary transit window.
- **WCS & On-Sky Centroid Fitting (`centroid_on_sky`, lines 285–446):** Correctly transforms FITS WCS `CDi_j` matrices (deg/pix) into arcseconds, scales fitted offsets by `CROWDSAP`, and incorporates shift-depth cross-covariances into the GLS likelihood. The Hessian stability check (`offset_hess_rel <= 0.25`) properly rejects near-singular solutions.
- **Odd/Even Transit Depth Test (lines 546–552):** Correctly evaluates transit depth differences between odd and even transit events using inverse-variance weights.
- **Phase 0.5 Anti-phase / Half-period Check (lines 755–763, 923–927):** Correctly checks box depths at phase 0.5, using unclipped depth SNR and single-event share cuts (`ph05_share < 0.5`) to prevent single out-of-transit glitches from triggering false vetoes.

---

### Findings

#### [HIGH] Deflated Secondary Eclipse Significance via Double-Dipping Red Noise Calibration
- **File and Line Numbers:** `llm/facts/gem/vet_periodic_v24.py`, line 807 and line 826.
- **What goes wrong and when:**
  In `verdict()`, the secondary eclipse significance is evaluated as `g('sec_sig') / math.sqrt(scale)` where `scale = max(1.0, null_chi2red)`.
  
  `null_chi2red` measures the reduced $\chi^2$ of **per-transit depth scatter across epochs** at empty phases. For stars with out-of-transit variability, spot modulation, or orbital depth variations, `null_chi2red` is large (e.g., 13.8). 
  
  Dividing `sec_sig` by $\sqrt{\text{scale}}$ deflates the phase-folded secondary eclipse significance. For example, a Gaia-confirmed eclipsing binary with a raw secondary significance of $7.2\sigma$ and $\text{scale} = 13.8$ yields an adjusted significance of $7.2 / \sqrt{13.8} = 1.94\sigma$, falling below the $5.0\sigma$ threshold and allowing the EB to falsely pass as a planet candidate.

  **Design Flaw Analysis:**
  1. `sec_sig` is already normalized in `vet()` (line 564) by `es = sig1 * math.sqrt(nin / k)`, where `sig1` comes from `noise_per_window()`. `noise_per_window()` already takes the maximum of white noise and correlated red noise across $n$-cadence out-of-transit windows.
  2. `null_chi2red` measures epoch-to-epoch scatter of individual transit depths, not phase-folded light curve noise. High epoch-to-epoch scatter (e.g. from spot activity) inflates `scale` and artificially suppresses the phase-folded secondary dip detection.
- **Smallest fix:**
  Do not divide `sec_sig` by `math.sqrt(scale)` when checking for secondary eclipses in `verdict()`. Evaluate `sec_sig` directly against the threshold:

  ```python
  # Line 807
  if g('sec_sig') >= 5 and g('sec_depth_ppm') > 0.03 * g('depth_ppm'): f.append('secondary')
  ```
  ```python
  # Line 826 (for --kbonus)
  if (g('sec_sig') >= KBONUS_CUTS['sec_sig'] and g('sec_depth_ppm') > 0.03 * g('depth_ppm')
          and 'secondary' not in f): f.append('kb-secondary')
  ```
