Here is the independent senior review of the four Python scripts.

---

### Verified Correct

1. **Astrometry & WCS:** Pixel-to-sky affine mapping (`affine()` in `blend_image.py`) correctly computes the local transformation matrix $A = \partial(dE, dN)/\partial(dx, dy)$ and project pixel offsets to tangent plane sky offsets $(\Delta E, \Delta N)$ in arcseconds.
2. **Position Angle Convention:** Both `blend_image.py` (line 186) and `koi_census.py` (line 76) compute position angles using `math.atan2(dE, dN) % 360`. With $\Delta E$ positive East and $\Delta N$ positive North, this correctly evaluates to East of North ($0^\circ = \text{North}, 90^\circ = \text{East}, 180^\circ = \text{South}, 270^\circ = \text{West}$).
3. **Primary Saturation Photometry in Census:** `koi_census.py` (lines 48–54) fits a clipped quadratic relation $F146 - K_p$ vs $T_{\text{eff}}$ on unflagged (unsaturated) hosts to predict the primary F146 magnitude for saturated targets, correctly resolving catalog flux deficits caused by saturated cores.
4. **Weighted Matched Filtering:** The matched-filter signal and noise formulation ($f = \text{num}/\text{den}$ and $\sigma_f = 1/\sqrt{\text{den}}$ in `blend_image.py` lines 154–155) is mathematically exact for pixel inverse-variance weights $w_i = 1/\sigma_i$.

---

### Findings and Fixes

#### 1. CRITICAL: Incorrect Filter Field Extraction Drops All Catalog Census Data
* **Severity:** High / Critical
* **File & Line:** `blend_fetch.py` lines 40, 74; `blend_image.py` lines 210, 220; `koi_census.py` line 26.
* **What goes wrong:** In Roman WFI file naming conventions (e.g., `r010870100101_01101_0001_wfi01_cal.asdf`), `n.split('_')[-2]` extracts the detector ID (`'wfi01'`), **not** the filter/optical element (which is field 1, e.g. `'01101'` or `'f146'`). Consequently, `src.csv` populates column `filt` with `'wfi01'`, `'wfi02'`, etc. When `koi_census.py` executes line 26:
  ```python
  src = src[(src.prog == 1087) & (src.filt == 'f146') & ...]
  ```
  Zero rows match, causing the companion census to execute on an empty dataset and report no companions.
* **Smallest Fix:** In `blend_fetch.py` (lines 40, 74) and `blend_image.py` (lines 210, 220), change `n.split('_')[-2]` to `n.split('_')[1]`, or in `koi_census.py` line 26 change the filter condition to:
  ```python
  src = src[(src.prog == 1087) & np.isfinite(src.mag) & (src.psf_flux > 0)]
  ```

---

#### 2. BUG: Double Correction by `KFRAC` Distorts Matched-Filter Flux Scale & Contrast Curve
* **Severity:** High
* **File & Line:** `blend_image.py` lines 172 and 178.
* **What goes wrong:** In `blend_image.py`, the matched filter output `f = num / den` is computed against a kernel $K$ taken directly from the unit-sum normalized PSF $P$. Because $K(x,y) = P(x,y)$ inside the kernel box, the matched filter estimator $f$ **already estimates the total flux** $F_{\text{comp}}$ of the source. 
  In line 172:
  ```python
  curve.append([..., round(float(-2.5 * math.log10(lim / (Fp * KFRAC))) ...)])
  ```
  The primary flux $F_p$ is multiplied by `KFRAC` ($\sum K < 1$, typically $\sim 0.65$), artificially inflating the limit ratio $\text{lim} / (F_p \cdot \text{KFRAC})$ by a factor of $1/\text{KFRAC} \approx 1.5$. Taking $-2.5 \log_{10}$ makes the reported 5-sigma contrast $\Delta m$ **pessimistic by $\sim 0.4–0.5$ mag** (e.g., reporting 5.5 mag instead of 6.0 mag). In line 178, dividing `f[c]` by `KFRAC` passes an inflated initial guess to `fit_sources`.
* **Smallest Fix:**
  In `blend_image.py` line 172, replace `lim / (Fp * KFRAC)` with `lim / Fp`. In line 178, replace `float(f[c]) / KFRAC` with `float(f[c])`.

---

#### 3. BUG: Incomplete Companion Deduplication Loop in `blend_report.py`
* **Severity:** Medium
* **File & Line:** `blend_report.py` lines 48–60.
* **What goes wrong:** When deduplicating candidate companions across exposures:
  ```python
  for i, r in enumerate(ok):
      for c in r['companions']:
          if c.get('used'):
              continue
          grp = [c]
          for r2 in ok[i + 1:]:
              for c2 in r2['companions']:
                  if not c2.get('used') and math.hypot(...):
                      c2['used'] = True; grp.append(c2); break
  ```
  Matched companions `c2` in subsequent exposures `r2` are marked `c2['used'] = True`, but the candidate `c` in the outer exposure `r` is **never** marked `c['used'] = True`. If `r` contains a companion candidate that was already absorbed into a group started in a previous exposure `r_prev`, `c.get('used')` evaluates to `False`, leading to redundant companion groups and corrupted output statistics.
* **Smallest Fix:** Mark `c` as used inside the outer loop in `blend_report.py`:
  ```python
  for c in r['companions']:
      if c.get('used'):
          continue
      c['used'] = True
      grp = [c]
  ```

---

#### 4. LOGIC ERROR: Omission of Primary Flux in Dilution / Companion `can_host` Calculation
* **Severity:** Medium
* **File & Line:** `blend_report.py` line 70; `koi_census.py` lines 16, 111–113.
* **What goes wrong:** The required eclipse depth on a companion is calculated as $\delta_{\text{comp}} = \delta_{\text{obs}} \cdot 10^{0.4 \Delta m}$, which represents $\delta_{\text{obs}} \frac{F_{\text{prim}}}{F_{\text{comp}}}$. The exact physical flux dilution formula is:
  $$\delta_{\text{comp}} = \delta_{\text{obs}} \left( \frac{F_{\text{prim}} + F_{\text{comp}}}{F_{\text{comp}}} \right) = \delta_{\text{obs}} \left( 1 + 10^{0.4 \Delta m} \right)$$
  Neglecting the $+1$ term underestimates the required eclipse depth on the companion. For deep transits/eclipses or bright companions ($\Delta m \lesssim 1.5$), this allows companions to be flagged as capable of hosting the signal (`can_host = True`) when they would actually require an unphysical eclipse depth $\delta_{\text{comp}} > 100\%$.
* **Smallest Fix:** In `blend_report.py` line 70, change to:
  ```python
  need0 = depth * (1.0 + 10 ** (0.4 * c['dF146'])) if depth else None
  ```
  In `koi_census.py` lines 112–113, change to:
  ```python
  K['can_host_max'] = (d * (1.0 + 10 ** (0.4 * K.min_dF146)) <= 1.0)
  K['can_host'] = (d * (1.0 + 10 ** (0.4 * (K.min_dF146 + 1))) <= 1.0)
  ```

---

#### 5. METHODOLOGY: Optimistic 5-Sigma Contrast Curve at Small Separations ($\lesssim 0.5"$)
* **Severity:** Medium
* **File & Line:** `blend_image.py` lines 164–170.
* **What goes wrong:** In small radial annuli ($0.15"–0.4"$), a 0.1" wide ring contains only $N \approx 5–15$ resolution elements (Roman FWHM $\approx 0.11"$). The code calculates the threshold as $5 \times \text{MAD}$. Due to Student's $t$ small-sample statistics (Mawet et al. 2014), a $5 \sigma$ sample threshold for small $N$ yields a false-positive probability orders of magnitude higher than $5\sigma$ Gaussian confidence ($3 \times 10^{-7}$). This makes the contrast curve at $\lesssim 0.5"$ significantly too optimistic.
* **Smallest Fix:** Scale the threshold multiplier (currently `5`) by the small-sample Student's $t$ penalty factor $\sqrt{1 + 1/N} \cdot t_{5\sigma, N-1} / 5$, where $N \approx 2\pi r / \text{FWHM}$.
