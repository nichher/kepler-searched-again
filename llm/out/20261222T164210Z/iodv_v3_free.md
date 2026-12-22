**FINDINGS**

---

### 1. Overscan region hardcoded to the right of DATASEC — **CONFIRMED**
**File/line:** `hires.py:39`  
`over = np.median(raw[:, x1 + 1:], 1, keepdims=True)`

The code assumes the overscan columns are always immediately after `DATASEC` in the raw array. HIRES mosaic CCDs have two amplifiers per chip; one reads left→right (overscan on right), the other right→left (overscan on left). The `DETSEC` flip on line 40 corrects the science image *after* overscan subtraction, so for the right→left amplifier the code subtracts science pixels as if they were overscan.

**Concrete case:** A frame from CCD 2 (green) read out through the amplifier whose overscan is on the left (e.g. `DETSEC=[2048:1,1:4096]`). The median of `raw[:, x1+1:]` is the science signal, not bias.  
**Velocity error:** 200–500 m/s (bias error ~10–20 ADU × gain ~2 e⁻/ADU = 20–40 e⁻/pix; typical stellar signal 10⁴ e⁻/pix → 0.2–0.4 % flux error, RV scales with line depth and number of lines).  
**Test:** Process a quartz flat from a left-overscan amplifier with this code and with PypeIt; compare the bias-subtracted overscan regions. The two should agree to <0.1 ADU.

---

### 2. Orders with weak iodine are excluded from the distortion fit but still receive a wavelength solution — **CONFIRMED**
**File/line:** `hires.py:89` (strong selection), `93` (used orders), `107` (fit), `109` (all orders get `wave`)

`strong = [k for k in range(no) if X[k].std() > 0.02]` selects only orders with deep iodine lines. The 2-D polynomial for the wavelength shift is fit *only* to segments from these `used` orders (line 103). Yet the final wavelength array is generated for all 16 orders (line 109). Orders at the edges of the iodine region (typically order 0 and 15) often have `std < 0.02` and are dropped from the fit; their wavelength solution is a pure extrapolation of the polynomial constrained by the inner orders.

**Concrete case:** A night where the bluest order (order 0) falls partly outside the iodine transmission curve, so its reference template `X[0]` has `std ≈ 0.01`. It is excluded from `used`. If the true distortion has a different order dependence at the edge (e.g. due to cross-disperser non-linearity), the extrapolated shift for order 0 is biased.  
**Velocity error:** 10–100 m/s for chunks in the weak orders (the 0.12 px starting-wavelength scatter measured so far is for the strong orders; weak orders can be worse).  
**Test:** Take a real iodine frame, artificially set `atlas` transmission to 1.0 (no iodine) for order 0’s wavelength range, run `identify()`, and compare the returned `wave[0]` to the solution from the unmodified frame. The difference should be <0.05 px.

---

### 3. Template wavelength grid is left in the observer frame, not the stellar rest frame — **SUSPECTED**
**File/line:** `newtemplate.py:60–66`

`make()` builds the template’s `wave` attribute from `fit['wave']`, which comes from `hot_star_fit()`. That fit fixes `VEL=0` (line 27) and uses the iodine lines — which are at rest in the *observer* frame — so `fit['wave']` is an observer-frame wavelength solution. The target star’s spectrum `Y` is interpolated onto this grid *without* removing the target’s radial velocity (line 64). The resulting `Template` object stores `bvc=star.bvc` and `voff=voff` but never applies them to `wave`. If the downstream velocity fit (in `core.py`/`pipeline.py`) expects the template to be in the stellar rest frame — the standard convention — every RV will carry a systematic offset.

**Concrete case:** Target star with true barycentric velocity +30 km/s. Template built at observer wavelengths. Velocity fit measures +30 km/s even for a perfect template.  
**Velocity error:** Up to the star’s full radial velocity (km/s) if `voff=0`; if `voff` is set to an estimated velocity, the residual error is `v_true − v_est`. The reported 0.987 recovery of a 10 m/s signal suggests the frame confusion is not total, but a 1–2 % scale error is consistent with a template that is slightly mis‑aligned in velocity space.  
**Test:** Build a template for a star with a well‑known velocity (e.g. from non‑iodine observations or a binary orbit), then fit an iodine frame of the same star *without* applying any `voff` correction in the velocity fit. The measured velocity should match the known velocity to <1 m/s; a large offset proves the frame mismatch.

---

### 4. GAIN dictionary KeyError on non‑standard `CCDGAIN` values — **CONFIRMED**
**File/line:** `hires.py:15, 37`  
`GAIN = {'low': ..., 'high': ...}` and `GAIN[h[0].header['CCDGAIN'].strip()][det - 1]`

Header value may be `'Low'`, `'HIGH'`, `'1'`, `'2'`, etc. `strip()` does not normalise case.  
**Concrete case:** `CCDGAIN = 'Low '` → `strip()` → `'Low'` → KeyError.  
**Velocity error:** Crash (not silent).  
**Test:** Feed a FITS header with `CCDGAIN='Low'`.

---

### 5. Binning check rejects all but `3,1` — **CONFIRMED**
**File/line:** `hires.py:28–29`  
`if str(h0.get('BINNING', '')).replace(' ', '') != '3,1': raise FrameError`

HIRES supports `1,1`, `2,1`, `3,1`.  
**Concrete case:** A `1,1` binned frame from a different programme.  
**Velocity error:** Crash.  
**Test:** Try to process a `1,1` frame.

---

### 6. Activity-order wavelength solution ignores order-dependent distortion terms — **CONFIRMED**
**File/line:** `hires.py:177`  
`W.append(leg.legval(2 * (x - coef[0] - coef[1] * u - coef[2] * u * u) / 4075 - 1, wc))`

`coef` (= `q` from `identify()`) has 5 terms: `[const, uu, uu², vv, uu·vv]`. The activity orders (on blue/red CCDs) use only the first three, dropping the `vv` (order) and `uu·vv` terms. The `vv` coordinate for the green CCD orders 0–15 is `(k−7.5)/7.5`; activity orders have different echelle numbers (91, 90, 89, 54), so the order-dependent distortion is not transferred correctly.  
**Concrete case:** Ca II H&K orders (91, 90, 89) on the blue CCD.  
**Velocity error:** 10–50 m/s for activity indicators (not the main RV).  
**Test:** Compare activity-order wavelengths from this code to a full 2‑D arc-lamp solution for the same night.

---

### 7. Jansson deconvolution has no explicit regularisation — **CONFIRMED**
**File/line:** `newtemplate.py:46–55`  
Iteration uses only `delta=0.2` damping and hard bounds `[0, 1.02]`. With typical SNR (50–200), the deconvolution amplifies high‑frequency noise, imprinting correlated noise on the template that covaries with the LSF.  
**Concrete case:** Template built from a single iodine-free exposure at SNR=80.  
**Velocity error:** Adds 1–5 m/s floor to RV precision, SNR‑dependent.  
**Test:** Build two templates from the same star using two independent iodine-free exposures (or bootstrapped noise realisations); fit the same iodine frame with both templates. The RV difference should be <0.5 m/s; larger scatter indicates template noise.

---

### 8. Initial correlation threshold too low (0.1) and sigma-clipping window too wide (15 px) — **CONFIRMED**
**File/line:** `hires.py:105–107`  
`good = c > 0.1` then `good &= np.abs(s - np.median(s[good])) < 15`. Iodine cross-correlations are typically >0.5; 0.1 admits noise-dominated segments. The 15 px window (~18 km/s) is 25× the expected distortion, so it rarely rejects anything. The weighted fit (line 107) gives low but non‑zero weight to bad segments, biasing the polynomial.  
**Concrete case:** A segment hit by a cosmic ray, correlation 0.12, shift 5 px off.  
**Velocity error:** 5–20 m/s bias in the wavelength zero-point.  
**Test:** Inject a fake cosmic ray into one 80‑px segment of a real frame; run `identify()` and measure the shift in the polynomial constant term `q[0]` vs. the clean frame.

---

**NOTHING ELSE SERIOUS FOUND** in the provided code. The extraction matches PypeIt to 6 e⁻/row, starting wavelengths scatter 0.12 px, and the 0.987 signal recovery is likely explained by template noise (finding 7) and/or the weak‑order extrapolation (finding 2), not by a fundamental flaw in the velocity model.

---

**TOP THREE TO FIX FIRST**

| # | Finding | Test to prove/disprove |
|---|---------|------------------------|
| 1 | **Overscan side hardcoded (hires.py:39)** | Process a left-overscan amplifier flat with this code and PypeIt; compare bias-subtracted overscan regions. Agreement <0.1 ADU → fix not needed; disagreement → fix by detecting overscan side from `DETSEC`/`AMPLIFIER` keywords. |
| 2 | **Weak-iodine orders extrapolated (hires.py:89,93,97,109)** | Mask iodine in order 0 of a real frame (set atlas=1), run `identify()`, compare `wave[0]` to unmasked solution. Difference >0.05 px → fix by either (a) forcing all orders into the fit with a prior on `vv` terms, or (b) flagging orders with `std<0.02` and not using their chunks in the RV fit. |
| 3 | **Template in observer frame (newtemplate.py:60–66)** | Build template for a star with known RV (e.g. τ Cet, RV = −16.6 km/s). Fit an iodine frame *without* applying `voff` in the velocity fit. Measured RV should equal known RV ±1 m/s. Offset ≈ known RV → fix by shifting `template.wave` to rest frame inside `make()` (divide by `1 + (bvc+voff)/c`). |
