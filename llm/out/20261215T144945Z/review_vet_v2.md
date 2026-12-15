Below I go through:

1. Real issues / statistical bugs in v2 (with line numbers, scenarios, fixes, and “verified correct” notes).
2. For each of the 10 rejected confirmed planets: is the flag fair vs a vetter weakness, and what single change helps most.
3. Centroid test assessment and how to do it right with MOM_CENTR1/2.
4. Overfitting risk and a cheap check.

---

## 1. Bugs / statistical issues in v2

### 1.1. `max_frac` is computed incorrectly and can be pathological

**Location:**  
- `vet_periodic.py` line 206.

```python
206	    s2 = w * d * np.abs(d); out['max_frac'] = round(float(np.max(s2) / np.sum(s2)) if np.sum(s2) > 0 else 1.0, 3)
```

**Intended meaning (from docstring):**  
“largest single transit's share of the total depth SNR² (1 event driving it)” → mathematically that should be  
\[
\mathrm{max\_frac} = \max_i \frac{(d_i/\sigma_i)^2}{\sum_j (d_j/\sigma_j)^2}
\]
i.e. \(\max_i w_i d_i^2 / \sum_j w_j d_j^2\) with \(w_i = 1/\sigma_i^2\).

**What the code actually does:**  
- Uses `s2 = w * d * abs(d)`.  
  - For a depth \(d<0\): `d*abs(d) = d⋅(-d) = -d²`, i.e. **negative**.
  - The sum `np.sum(s2)` can be ≈0 or negative if positive and negative depths mix.
- If `np.sum(s2) <= 0`, it **forces** `max_frac = 1.0` by the `else 1.0` branch.

**Concrete failure scenario:**

- For a low‑SNR real planet with many transits, you expect a mix of positive and negative individual depth estimates around the true depth.
- Suppose there’s one moderately strong positive transit and many noisy negative/positive fluctuations:
  - Several `d_i` negative → their contributions to `s2` are negative and cancel positive ones.
  - `np.sum(s2)` may become small or negative, so the code sets `max_frac = 1.0` → “one event”.
- This is exactly consistent with several of the failing confirmed planets:

  - **KIC 10187017 K00082.03**: `max_frac = 0.506` (borderline >0.5) with 39 transits and SNR 28.38 — a true multi‑event signal flagged as “one-event”.
  - **KIC 10187017 K00082.05**: `max_frac = 0.88` with 226 transits; again, physically absurd if the signal is present across the mission.
  - **KIC 5177859 K04246.01**: `max_frac = 1.0` while there are 186 transits (here SNR is low and centroid + secondary are bad, so it wouldn’t pass anyway, but it shows the pathology).

**Severity:** **High** (directly rejects confirmed planets and mischaracterizes “one-event-ness” of low‑SNR / noisy multi‑transit signals).

**Smallest fix:**

Replace line 206 with the mathematically correct SNR² expression:

```python
206	    s2 = w * d * d   # or: w * d**2
207	    out['max_frac'] = round(float(np.max(s2) / np.sum(s2)) if np.sum(s2) > 0 else 1.0, 3)
```

Optionally, to be even more robust to degenerate cases:

```python
s2 = w * d * d
tot = np.sum(s2)
out['max_frac'] = round(float(np.max(s2) / tot) if tot > 0 and np.isfinite(tot) else 1.0, 3)
```

This will:

- Prevent cancellation between positive and negative depths;
- Make `max_frac` genuinely reflect the share of SNR²;
- Likely rescue K00082.03 and K00082.05, and any other real multi‑transit signals currently mislabeled as “one-event” due to sign cancellations.


### 1.2. `max_frac` is computed from *all* transits, including those clipped as outliers

**Location:**

- Clipping loop: lines 196–203.
- Chi² after clipping: lines 204–205.
- `max_frac` is computed **after** clipping but uses the full `d`, `w` arrays (not `keep`): line 206.

```python
196	    keep = np.ones(len(d), bool); nmax = max(1, int(math.ceil(0.02 * len(d))))
...
203	    out['n_clip'] = int((~keep).sum())
204	    c2, dk = chi2_wm(d[keep], w[keep])
205	    out['chi2_p_clip'] = float(stats.chi2.sf(c2 / scale, dk)) if dk > 0 else 1.0
206	    s2 = w * d * np.abs(d); out['max_frac'] = ...
```

**What goes wrong:**

- The worst outliers (up to 2% of transits or at least one) are identified and excluded when computing `chi2_p_clip`.
- But `max_frac` is still computed using *all* transits, including those that were removed as outliers.
- This makes the “one-event” flag dominate even when the vetter itself has decided those events are bad and clipped them.

**Concrete example:**

- **KIC 10187017 K00082.04**
  - `n_tr = 163`, `n_clip = 1` (exactly one transit is recognized and clipped as a strong outlier).
  - `chi2_p_clip = 0.25` → after clipping, the remaining depths are statistically fine.
  - But `max_frac = 0.837` → that one clipped transit still accounts for ~84% of SNR² and triggers `"one-event"`.
  - This is logically inconsistent: you first admit that one transit is an outlier and ignore it for chi², then still condemn the TCE as “one-event” because of that same outlier.

**Severity:** **Medium** (conceptual inconsistency; contributes to rejections like K00082.04, but some of those also fail other tests like centroid offset).

**Smallest fix:**

Compute `max_frac` on the same subset of transits that survive clipping:

```python
s2 = w[keep] * d[keep] * d[keep]   # after fixing 1.1
tot = np.sum(s2)
out['max_frac'] = round(float(np.max(s2) / tot) if tot > 0 and np.isfinite(tot) else 1.0, 3)
```

This keeps the “one-event” test in line with what the vetter is really judging as “valid” transits.


### 1.3. Period‑ratio masking in `other_mask` treats real 3:1 (and 2:1, 1:2) planets as “same signal”

**Location:**

- `vet_periodic.py` lines 98–108.

```python
102	    for (Po, epo, duro) in others:
103	        r = Po / P
104	        if any(abs(r / k - 1) < 0.005 for k in (1, 2, 0.5, 3, 1 / 3)):
105	            continue
```

**Intended semantics:**

- Skip masking “other” KOIs if they’re just harmonics/aliases of the candidate’s own period (2×, ½×, 3×, ⅓×), assuming they are the *same* astrophysical signal.

**What actually happens:**

- Any known KOI with \(P_{\text{other}}/P\) ≈ 3 or 1/3 (to within 0.5%) is **never masked**, regardless of epoch.
- So a real 3:1 planetary system (e.g. P=10d, P_other=30d) with distinct, well‑separated ephemerides will have the long‑period transits left *in* the light curve when vetting the short­‑period candidate.
- This can:

  - Distort depth estimates and chi²;
  - Induce artificial “secondaries” or odd/even anomalies;
  - Or cause extra clipping.

**Concrete scenario to test:**

- Use `tests/py/test_vet_periodic.py::fake_lc` but extend it with a second transit train with `P2 = 3 * P` and a different `ep2` far from aliasing.
- Run `vet` with `others=[(P2, ep2, dur2)]`.
- Compare vet outputs with and without masking this “3× period” planet. If chi²_p_clip or secondary significance move drastically, you’re seeing this effect.

**Severity:** **Low–Medium** (affects fairly specific multi‑planet resonance cases; not a pure bug but a too‑aggressive assumption).

**Smallest fix:**

Make the “same signal” check include **epoch agreement**, e.g.:

```python
# Add an epoch matching requirement ~fraction of duration, or couple of hours
phase_diff = abs(((epo - ep + 0.5 * Po) % Po) - 0.5 * Po) / duro   # in units of durations
if any(abs(r / k - 1) < 0.005 for k in (1, 2, 0.5, 3, 1/3)) and phase_diff < 1:
    continue
```

So you only skip masking if both:

- The periods are harmonic, **and**
- The epochs actually align like aliases of the same signal.


### 1.4. `shape` guard condition slightly odd but not harmful

**Location:**

- `vet_periodic.py` lines 230–231.

```python
230	    dc, _ = box(res, np.abs(ph) < 0.25 * dur); do2, _ = box(res, intr & (np.abs(ph) >= 0.25 * dur))
231	    out['shape'] = round(do2 / dc, 2) if dc and np.isfinite(dc) and dc > 0 else np.nan
```

**Issue:**

- `if dc` uses the truthiness of a float. For `dc=0` it’s False, and you also require `dc>0`, so effectively it means “compute shape only if `dc>0` and finite”.
- That’s consistent with the notion “shape only defined when the central depth is a positive dip,” but the implicit truth test is non‑obvious.

**Severity:** **Low** (more style than bug; behavior is consistent with EB/planet expectations).

**Smallest fix (optional/clarity):**

```python
if np.isfinite(dc) and dc > 0:
    out['shape'] = round(do2 / dc, 2)
else:
    out['shape'] = np.nan
```


### 1.5. Null‑phase calibration and use of `scale` – looks statistically sound

**Location:**

- Null phases and calibration: lines 179–195.
- Usage in odd/even and secondary: lines 214, 268.

**Summary:**

- For each null phase, you:

  - Detrend with both the real transit windows and the null windows masked (`mk = mask | (abs(phk) < dur)`).
  - Measure per‑“null transit” depths and chi² with the **same** base `sig1` and 10% floor.
  - Compute `null_chi2red` as median reduced χ².
  - Set `scale = max(1, null_chi2red)`.
  - For the main signal, you divide χ² (and odd/even and secondary significances) by `scale` or `sqrt(scale)`.

**I checked that:**

- You never *tighten* the statistics when `null_chi2red<1` (`scale = max(1, s2)`).
- You consistently apply the same floor in transit and null regimes.

This matches the stated intent (“out-of-transit scatter underestimates masked-window errors by ~1.3× in χ²”).

**Verdict:** **Verified correct** conceptually for this style of calibration.


### 1.6. Centroid significance estimation – statistically well‑behaved

**Location:**

- `vet_periodic.py` lines 232–247.
- Tests: `tests/py/test_vet_periodic.py` lines 45–55.

Key points:

- Per axis, you detrend centroids with the same running median ignoring transit windows, then compute:

  ```python
  r = x - detrend(t, x, qt, mask, win)
  dshift, k = box(-r, intr)      # gives mean shift in that axis
  en = noise_per_window(r, oot & isfinite, nin)
  ecen = en * sqrt(nin / k)
  sig = dshift / ecen
  ```

- And combine axes in quadrature.

This gives:

- For pure noise: `cen_sig` ~ O(1) (verified by test `test_null_centroid_near_one`, lines 45–50).
- For a real injected centroid shift: `cen_sig > 5` (verified by `test_real_centroid_shift_detected`, lines 52–55).

**Verdict:** **Verified correct** statistically (independent of the “offset_pix” interpretation, which is addressed in Q3).


### 1.7. Miscellaneous checks

- **Detrending with masked windows (`detrend`)** (lines 65–75): logic consistent with goals; verified.
- **Noise estimate per window (`noise_per_window`)** (lines 83–92): robust MAD-based white and “red” noise estimate; verified.
- **Odd/even significance with calibration** (lines 208–215, 262–266):  
  You correctly divide the odd/even Δdepth significance by `sqrt(scale)` to reflect the null‑phase calibration. **Verified correct**.
- **Secondary search** (lines 215–225, 267–268):  
  SNR defined as depth / error from `sig1`, then divided by `sqrt(scale)` in `verdict` (line 268). The added 3% of primary depth threshold is coded as intended. **Verified correct**.
- **Edge cases for few transits / long durations**:  

  - For `n_tr < 3` you refuse to pass anyway (via `--min-events`).
  - `noise_per_window` returns `nan` when insufficient OOT samples; `vet` then fails with `fails='no-data'` (lines 155–158).  
  This is safe, if conservative. **Verified as intended**.


---

## 2. The 10 rejected confirmed planets: weakness vs fair flag, and best single change

Using `llm/facts/vet_v2_confirmed_fails.csv` lines 2–11.

I’ll classify each, then discuss what single change helps most.

### 2.1. KIC 3937814 (K04084.01, line 2)

- **Fails:** `inconsistent-depths`
- Metrics: `n_tr = 7`, `depth = 627 ppm`, `snr = 16`, `chi2_p_clip ≈ 2.0×10⁻⁴`, `null_chi2red ≈ 0.94`.
- No issues with odd/even, secondaries, or centroid; max_frac = 0.265 < 0.5.

**Interpretation:**

- Long period (215 d), only 7 transits: the current depth‑consistency test is quite stringent here (p > 10⁻³).
- With only 7 points, a small number of moderate outliers (e.g. star-spot crossings, subtle TTVs) can easily drive `p ~ 2×10⁻⁴` even if the system is astrophysically fine.

**Assessment:** **Vetter weakness** – the χ² threshold (1e‑3) is arguably too strict for low‑N, long‑period planets.

---

### 2.2. KIC 5177859 (K04246.01, line 3)

- **Fails:** `snr one-event centroid-offset`
- Metrics: `n_tr = 186`, `depth = 21.5 ppm`, `snr = 5.62` (< 7 threshold),  
  `max_frac = 1.0` (buggy, see 1.1/1.2),  
  `sec_sig = 17.45 σ`, `sec_depth = 67 ppm`,  
  `cen_sig = 14.18`, `cen_offset_pix = 3.425`.

**Interpretation:**

- Very low transit depth (~20 ppm), marginal SNR, with a ∼3.4 pixel centroid offset and a very significant, reasonably deep “secondary” (roughly 3× the transit depth).
- Even ignoring the `max_frac` bug, `snr < 7` plus strong centroid offset makes this look more like a background EB/artefact from the perspective of this vetter.

**Assessment:** **Fair flag** in this vetter’s design space (it is intentionally conservative for very low‑SNR, centroid‑offset + secondary‑like signals). Fixing `max_frac` won’t change it from failing.

---

### 2.3. KIC 9451706 (K00271.02, line 4)

- **Fails:** `inconsistent-depths` (warn: `centroid-check`)
- Metrics: `n_tr = 45`, `depth = 265 ppm`, `snr = 61`,  
  `null_chi2red = 2.574`, `chi2_p_clip ≈ 4.07×10⁻⁶`, `n_clip = 0`,  
  other metrics all good; centroid offset is modest (1.405 px) but highly significant (`cen_sig ≈ 103`; hence “centroid-check” warning).

**Interpretation:**

- Very high SNR, many transits.
- Depth scatter substantially larger than expected even after 10% floor and null‑phase calibration (`null_chi2red>2` and p_clip ≪ 10⁻³).
- Likely due to real astrophysics (spots, TTV/TDV).

**Assessment:** **Vetter weakness** – the depth‑consistency test is over‑sensitive to moderate astrophysical variations in high‑SNR systems.

---

### 2.4. KIC 6584273 (K03287.01, line 5)

- **Fails:** `centroid-offset`
- Metrics: `n_tr = 20`, `depth ≈ 298 ppm`, `snr ≈ 25`,  
  `chi2_p_clip ≈ 0.853` (depths are internally consistent),  
  `cen_sig ≈ 104`, `cen_offset_pix ≈ 5.6` (> 3 px threshold), `crowdsap = 1.0`.

**Interpretation:**

- The centroid signal is huge and implies a ~5.6 pixel offset, which by the simple shift/depth formula is very strongly indicative of an off‑target source.
- Given the known limitations in your centroid method (see Q3), this large offset may be exaggerated by season rotation and the way all cadences are co‑added.

**Assessment:** **Mostly vetter weakness** due to how centroid offsets are combined across seasons. NASA’s confirmed status suggests the true on-sky offset is probably smaller or confined to a particular neighbor.

Fixing the centroid combination (per-season vector treatment) may reduce the inferred offset and potentially rescue this.

---

### 2.5. KIC 7532973 (K01450.01, line 6)

- **Fails:** `secondary`
- Metrics: `depth ≈ 17,611 ppm` (~1.8%), `sec_depth ≈ 3,252 ppm` (~0.18%), `sec_sig ≈ 27.5 σ`, `sec_phase ≈ 0.508`.

**Interpretation:**

- Secondary eclipse at phase ~0.5, ~18% of the primary depth, detected at very high significance.
- Your documented intention: “hot‑Jupiter occultations are ~1% of the transit depth; eclipsing-binary secondaries usually far more”; you fail only when secondary ≥ 5σ and > 3% of depth.  
  This one is clearly in the “binary‑like” regime by that criterion.

**Assessment:** **Fair flag** within your design. This looks more like a luminous companion than a planet in your simplified model, even if the DR25 catalog lists it as confirmed.

---

### 2.6. KIC 9650808 (K01970.02, line 7)

- **Fails:** `odd-even`
- Metrics: `n_tr = 9`, `depth ≈ 740 ppm`, `snr ≈ 22`, `odd_even_sig = 3.21` (> 3 threshold), `null_chi2red ≈ 0.687`.

**Interpretation:**

- Only 9 transits; a 3.2σ odd/even difference at this N is not overwhelming.
- Could easily be due to spot crossings or one mildly distorted transit, not a true EB at half the period.

**Assessment:** **Vetter weakness** – fixed threshold of 3σ for odd/even, without any dependence on N or null calibration, is likely too tight for small‑N transiting planets.

---

### 2.7. KIC 10358759 (K00738.01, line 8)

- **Fails:** `inconsistent-depths`
- Metrics: `n_tr = 96`, `depth ≈ 812 ppm`, `snr ≈ 41`,  
  `null_chi2red ≈ 0.866`, `chi2_p_clip ≈ 1.9×10⁻⁴`.

**Interpretation:**

- Large number of high‑SNR transits; chi² says depths vary more than allowed by your photon+10% floor, even though null‑phase calibration is modest.
- Likely real astrophysical depth scatter (spots/stellar variability).

**Assessment:** **Vetter weakness** – again, the depth‑consistency threshold is too strict for active/high‑SNR hosts.

---

### 2.8. KIC 10187017 (K00082.03, line 9)

- **Fails:** `one-event`
- Metrics: `n_tr = 39`, `depth ≈ 127 ppm`, `snr ≈ 28`,  
  `null_chi2red ≈ 8.43` (strong time‑correlated noise),  
  `chi2_p_clip ≈ 0.918` (after calibration and clipping it’s fine),  
  `max_frac = 0.506`, `n_clip = 1`.

**Interpretation:**

- Depth statistics after clipping are fully acceptable.
- A `max_frac ≈ 0.506` with 39 transits and SNR 28 is *only* barely above the 0.5 cutoff; the inflated `max_frac` is plausibly due to the bug in §1.1/1.2.

**Assessment:** **Clearly a vetter weakness/bug** – this is a genuine multi‑event planet; classifying it as “one-event” is almost certainly an artefact of the flawed `max_frac` computation. Fixing `s2` to `w*d**2` and using `keep` should rescue it.

---

### 2.9. KIC 10187017 (K00082.04, line 10)

- **Fails:** `centroid-offset`
- Metrics: `n_tr = 163`, `depth ≈ 61 ppm`, `snr ≈ 22.5`,  
  `null_chi2red ≈ 5.4`, `chi2_p_clip ≈ 0.25`,  
  `max_frac = 0.837` (dominated by one or few events), `n_clip = 1`,  
  `cen_sig ≈ 57`, `cen_offset_pix ≈ 4.59`.

**Interpretation:**

- Even after clipping the worst depth, one transit still accounts for ~84% of SNR² → borderline “one-event” anyway (though this should be re‑computed using only `keep`).
- But it is decisively failing because of a large centroid offset (~4.6 px) at very high significance.

**Assessment:**

- **Centroid failure is likely a vetter weakness** tied to the current combination of MOM_CENTR1/2 across seasons (see Q3). A robust, per‑season centroid analysis might yield a smaller or more nuanced offset.
- The “one-event” aspect is also suspect due to the `max_frac` bug and using all transits instead of clipped (`keep`), but even fixing those might leave this candidate failing on centroid alone.

---

### 2.10. KIC 10187017 (K00082.05, line 11)

- **Fails:** `one-event` (warn: `centroid-check`)
- Metrics: `n_tr = 226`, `depth ≈ 16.5 ppm`, `snr ≈ 7.59` (just above 7),  
  `null_chi2red ≈ 10.8`, `chi2_p_clip ≈ 1.0` (depth variations fully calibrated away),  
  `max_frac = 0.88`, `n_clip = 2`,  
  `cen_sig ≈ 8`, `cen_offset_pix ≈ 2.01` (warn but not fail).

**Interpretation:**

- Extremely many shallow transits; this is exactly the regime where you expect many near‑zero and opposite‑sign depth estimates.
- `max_frac ≈ 0.88` is not believable as “one transit dominates everything” in a 226‑event series; much more likely a consequence of the flawed SNR² computation (w*d*abs(d) with cancellation).

**Assessment:** **Vetter weakness/bug** – `max_frac` is clearly misbehaving here; with a correct implementation this should not be classified as one‑event.

---

### 2.11. Single change that rescues the most, with minimal FP risk

Among the 10:

- 3 are failing **only `inconsistent-depths`**:  
  K04084.01, K00271.02, K00738.01.
- 3 are failing primarily due to **`one-event`** and are clearly affected by the `max_frac` bug:  
  K00082.03, K00082.05, partially K00082.04.
- 3 are **centroid‑offset** driven:  
  K03287.01, K00082.04, and K04246.01 (though that one also has bad SNR and strong secondary).
- 1 is genuine **`secondary`** heavy (K01450.01).
- 1 is **odd-even** (K01970.02).

**Mandatory bugfix (doesn’t really count as “tuning”):**

- Fix `max_frac` as in §1.1 and base it on `keep` as in §1.2.
  - That should cleanly rescue **K00082.03** and **K00082.05**.
  - It also makes the “one-event” test more faithful without obviously helping pathological FPs, because you’re still explicitly checking how much of the SNR² is in a single transit.

**If you ask for *one* threshold/logic change beyond bugfixes that likely rescues the most confirmed planets with minimal FP damage:**

- I would target the **depth‑consistency χ² threshold**.

A robust, FP‑friendly modification would be:

- **Lower `chi2_p_clip` threshold from `1e-3` to `1e-6`**, *after* null‑phase calibration and clipping, or
- Equivalently, keep `1e-3` but **increase the per‑transit floor from 10% to 15–20%** of the depth.

Rationale:

- With the current setup, the three confirmed planets failing only `inconsistent-depths` have:

  - `chi2_p_clip` ≈ \(2×10^{-4}\), \(4×10^{-6}\), \(2×10^{-4}\).

- Setting the threshold to `1e-6` would allow all three to pass; the truly egregious FPs, with chi² probabilities much lower than that, would still fail.
- Increasing the floor slightly (say 0.15 instead of 0.10) has a similar effect but is better grounded physically (more room for stellar variability and detrending imperfections) and tends not to rescue FPs whose depths vary *wildly*, because their χ² will still be catastrophic.

**So my recommendation:**

1. **First** fix `max_frac` (bug) – this cleanly rescues 2 of the 10 and improves behavior on marginal small‑depth planets without a strong FP risk.
2. **Second (single tunable change)**, if you want to hit the depth‑scatter false negatives:
   - Bump the per‑transit error floor from `0.10*depth` to `0.15*depth`.  
   That’s a one‑line change at line 164:

   ```python
   164	    floor = 0.10 * abs(depth)
   ```

   → e.g.

   ```python
   164	    floor = 0.15 * abs(depth)
   ```

   Test on the 195+245 set to verify how many FPs slip through; I’d expect only modest impact compared to dropping the χ² p‑threshold.

---

## 3. Is the centroid test sound? What’s the right way with MOM_CENTR1/2?

### 3.1. Current method

**Location:**

- Centroid processing: lines 232–251.
- In `verdict`: lines 272–276.

You currently:

1. Detrend MOM_CENTR1/2 per quarter with a running median, masking the transit windows.
2. Compute a *global* in‑minus‑out centroid shift per axis (`dshift`).
3. Estimate per-axis significance via `noise_per_window` and `k` (total in‑transit cadences).
4. Combine axis significances in quadrature into `cen_sig`.
5. Convert the *vector* shift to an implied source offset:
   \[
   \text{offset\_pix} \approx \frac{\sqrt{\Delta x^2 + \Delta y^2}}{\text{depth}}
   \]
6. Flag failures if `cen_sig ≥ 3` and `cen_offset_pix > 3`.

**Statistical part (per-axis error, cen_sig):**

- As noted under 1.6 and validated by the tests (`test_null_centroid_near_one`, `test_real_centroid_shift_detected`), the noise modeling and significance estimation are statistically sound.  
  **Verified correct**.

**Conceptual issues:**

1. **Seasonal rotation**: Kepler rotates 90° each quarter. MOM_CENTR1/2 are detector row/column, which rotate with the spacecraft. A fixed on‑sky offset projects into different combinations of (MOM_CENTR1, MOM_CENTR2) each season, with **sign changes and axis swaps**.
2. You currently average all cadences into a single `dshift` per axis, effectively assuming the centroid shift is in a fixed detector direction across the whole mission.
   - In reality, for a true off‑target transit, **the direction of the shift rotates by ~90°** each season.
   - That can *partially cancel* the net mean in each axis, underestimating the true radial shift.
3. Then you divide that possibly under‑estimated shift by the transit depth to get an on‑sky offset.

So: **the centroid statistics are internally consistent**, but the way detector axes are combined across seasons is not astrophysically correct.

### 3.2. Better way using only MOM_CENTR1/2 (no explicit WCS)

You don’t actually need RA/Dec or full WCS if you’re only asking “is there a large offset?” in *pixels*.

A more robust approach:

1. **Work per season or per quarter, not globally per axis.**

   For each quarter (or better, each **season**, because the roll repeats every 4 quarters):

   - Select cadences for that season.
   - Detrend `cx` and `cy` in that season only (as you already do per quarter).
   - Compute per-axis in–minus–out means: `Δcx_q`, `Δcy_q`, with errors `σ(Δcx_q)`, `σ(Δcy_q)` **for that season only**.

2. **Compute a radial shift magnitude per season:**

   \[
   R_q = \sqrt{\Delta cx_q^2 + \Delta cy_q^2}
   \]

   Error via propagation:

   \[
   \sigma_{R_q} \approx 
      \frac{1}{R_q} \left(
         (\Delta cx_q)^2 \sigma^2(\Delta cx_q) +
         (\Delta cy_q)^2 \sigma^2(\Delta cy_q)
      \right)^{1/2}
   \]

   or, more simply and conservatively, use the quadrature of the two axis significances:

   ```python
   s_qx = Δcx_q / σ(Δcx_q)
   s_qy = Δcy_q / σ(Δcy_q)
   s_q  = sqrt(s_qx**2 + s_qy**2)
   R_q  = sqrt(Δcx_q**2 + Δcy_q**2)
   σ_Rq ≈ R_q / s_q if s_q > 0 else np.inf
   ```

3. **Combine seasons in radial space, not axis space:**

   - Weighted mean of `R_q`:

     \[
     R = \frac{\sum_q w_q R_q}{\sum_q w_q}, \quad w_q = 1/\sigma_{R_q}^2
     \]

   - Combined uncertainty:

     \[
     \sigma_R = 1/\sqrt{\sum_q w_q}
     \]

   - Overall significance:

     \[
     \text{cen\_sig} = R / \sigma_R
     \]

   This way, **direction changes from season to season do not cancel**, because you always work with magnitudes. It also naturally down‑weights seasons where the centroid measurement is noisy.

4. **Compute implied offset per season and combine or just use global R/depth:**

   - On‑sky (pixel) offset per season: `offset_q = R_q / depth`.
   - Or global: `offset_pix = R / depth`.

   The “depth” is scalar and independent of season (assuming identical depths), so it’s fine to use the global depth.

This approach avoids having to know the spacecraft roll geometry; you only need MOM_CENTR1/2 and a season/quarter tag (which you already have via `qt`).

**Bottom line:**

- The current approach **underestimates** the centroid offset for real off‑axis sources when direction changes between quarters.
- It is *unlikely* to produce many **false centroid offsets** on real on‑target planets, because cancellation reduces signals, but it *can* mis‑estimate the offset magnitude in complex fields.
- Implementing the per‑season radial combination above would make the centroid test astrophysically sound while still using only MOM_CENTR1/2.

---

## 4. Overfitting risk and a cheap way to check it

You’ve tuned all thresholds on **the same 195 confirmed + 245 false positives** used for evaluating performance (lines 36–37 in `vet_periodic.py`).

This carries real overfitting risk, even though the model is simple:

- You’ve adjusted multiple knobs (SNR ≥ 7, odd_even < 3, `sec_sig`/sqrt(scale) ≥ 5 + depth fraction, `chi2_p_clip` > 1e-3, `max_frac` < 0.5, `0.5 < sap_ratio < 2`, centroid thresholds).
- 195 + 245 = 440 objects is not huge once you consider multiple interacting cuts.

**Cheap overfitting check: K‑fold cross‑validation on the same set**

1. **Randomly split** the 440 DR25 objects into, say, **5 folds** of ≈88 objects each, stratified so that the proportion of confirmed/FP is similar in each fold.

2. For each fold `i = 1..5`:

   - **Training set:** the other 4 folds (~352 objects).
   - Optionally (to keep it cheap) only tune a limited subset of thresholds: e.g.
     - `chi2_p_clip` threshold,
     - per‑transit floor (0.10–0.20),
     - odd/even σ threshold (3–4),
     - secondary depth fraction (0.03–0.05),
     - `max_frac` limit (0.4–0.6).
   - **Choose thresholds** that roughly reproduce your desired trade‑off (e.g., maximize F1 or minimize some loss) *only on the training set*.
   - **Evaluate performance on the held‑out fold**:
     - Fraction of confirmed planets passing,
     - Fraction of FPs failing.

3. **Aggregate** performance over folds.

4. **Compare**:

   - If performance on the full sample with your final chosen thresholds is **substantially better** than the cross‑validated performance (especially on the FPs), you’re overfitting.
   - If cross‑validated metrics are similar, the risk is low.

This doesn’t require external data; it just guards against having unintentionally tuned to idiosyncrasies of a handful of systems, especially rare edge cases like K01450.01.

If you want an even cheaper sanity check:

- Freeze all current thresholds.
- **Inject synthetic TCEs** (both planetary and EB‑like) into a representative subset of Kepler light curves (e.g. the s20k set) and check how well the vetter recovers them vs rejects impostors.
- Compare this to performance on the DR25 labeled set; large discrepancies would also signal over‑tuning to DR25’s particular demographics.

---

### Summary of key actionable items

1. **Fix the `max_frac` bug** (line 206: use `w*d**2`, and preferably only over `keep`ed transits). This is a real bug that directly causes false “one-event” flags.
2. **Consider relaxing the depth‑consistency test** for high‑SNR, multi‑transit planets (e.g. 15–20% floor), to avoid rejecting planets with real spot‑induced variability.
3. **Rework centroid combination** to be per‑season and radial (magnitude‑based) when using MOM_CENTR1/2, to avoid mis-estimating offsets across roll angles.
4. **Run simple K‑fold cross‑validation** on the 195+245 DR25 set to quantify (and hopefully limit) overfitting of your hand‑tuned thresholds.
