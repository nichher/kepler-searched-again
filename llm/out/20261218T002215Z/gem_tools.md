Here is the review of the Dec 17, 2026 analysis tools and ports, followed by the requested evaluation of the secondary-eclipse significance scaling issue.

---

### Verified Correct

* **`gaia_dr4_kepler_xmatch.py`**: ADQL query formatting, 0.01° grid indexing and cos(Dec) sky distance calculation (`Grid.nearest`), 2:1 harmonic period matching logic ($P \cdot f / kp \approx 1$ for $f \in \{0.5, 1, 2\}$), and output record assembly.
* **`arch_fetch.py`**: Cone center mesh generation across the Kepler field box, quad-tree sub-cone splitting in `_region()` with depth capping to handle DACE API row limits, TAP sync queries for IA2, and `pyasassn` column fallback schema checks.
* **`orbit_window_single.py`** (excluding line 38 loop bounds): True anomaly to eccentric anomaly conversion (`atan2` formula in line 34), Kepler's 3rd law orbital semi-major axis calculation (`a_au`), running-median detrending, and vectorized cumulative-sum box search (`box_search`).

---

### Findings

#### 1. CRITICAL: MJD/BKJD Epoch Offset Corrupts Injected TCE Phase Matching
* **File & Line Numbers:** `pilot_longdur.py`, line 51 & 59
* **What goes wrong:** 
  Kepler light-curve timestamps are in BKJD ($\text{BJD} - 2454833.0$). In `pilot_longdur.py`, line 51 sets:
  ```python
  t0 = 130.0 + BK + float(rng.uniform(0, P))
  ```
  where `BK = 2454833.0 - 2400000.5 = 54832.5`. Because `130.0` is already in BKJD (start of Kepler science data), adding `BK` yields $t_0 \approx 54962.5$ (which is in MJD).
  
  When `KR_INJECT` attempts to inject transits, or when line 59 verifies the recovered TCE:
  ```python
  ph = (float(t[6]) - t0) / P
  ```
  `t[6]` (returned by `KRS`) is in BKJD ($\sim 130\text{--}1600$). Subtracting MJD $t_0$ ($\sim 54962$) creates a massive epoch offset of $\sim -54832$ days. As a result, `ph - round(ph)` yields an arbitrary phase error, failing the condition `abs(ph - round(ph)) * P < max(dh / 48, 0.1)`. Real recovered injections are incorrectly discarded and recorded as `mes = nan`.
* **Smallest Fix:**
  ```python
  # Line 51:
  t0 = 130.0 + float(rng.uniform(0, P))
  ```

---

#### 2. HIGH: Fixed Loop Bound Drops Conjunction Windows for Short/Medium Period Orbits
* **File & Line Numbers:** `orbit_window_single.py`, line 38
* **What goes wrong:** 
  In `conjunctions()`, the candidate period loop is defined as:
  ```python
  n0 = math.floor((t_lo - t0) / P) - 1
  for n in range(n0, n0 + 6):
  ```
  `range(n0, n0 + 6)` iterates over only 6 orbital periods (spanning $6 \times P$ days). Across the 1520-day Kepler baseline (`t_lo = 100`, `t_hi = 1620`), any system with period $P < 304$ days will have the majority of its conjunctions ignored. For example, a 10-day orbit will search only the first 5 conjunctions ($\sim 50$ days) and silently drop the remaining 140+ conjunctions across the 4-year light curve.
* **Smallest Fix:**
  ```python
  # Line 38:
  n1 = math.ceil((t_hi - t0) / P) + 1
  for n in range(n0, n1):
  ```

---

#### 3. MEDIUM: Label Override Matching Falls Through on Mismatched KOI Names
* **File & Line Numbers:** `label_overrides.py`, lines 29–36
* **What goes wrong:**
  In `_match(row, ov)`:
  ```python
  koi = (row.get('koi') or '').strip()
  if koi and ov.get('koi') and koi == ov['koi'].strip():
      return True
  ```
  If `row['koi']` is `'K00100.01'` and `ov['koi']` is `'K00100.02'` on the same KIC target, `koi == ov['koi'].strip()` evaluates to `False`. However, execution does not return `False`. It falls through to period matching (lines 32–36). If candidate `.01` has a period within $10^{-4}$ relative error of candidate `.02`'s override period, the disposition override intended for `.02` will be erroneously applied to candidate `.01`.
* **Smallest Fix:**
  ```python
  # Insert after line 31:
  if koi and ov.get('koi') and koi != ov['koi'].strip():
      return False
  ```

---

### Evaluation of Secondary-Eclipse Scaling (`vet_periodic_v24.py`)

#### Design Flaw Analysis
Dividing the secondary-eclipse significance $S_{\text{raw}} = \frac{\text{depth}_{\text{sec}}}{\sigma_{\text{sec}}}$ by $\sqrt{\text{scale}}$ is a **design flaw**. 

In transit/eclipse fitting, the standard error of the depth estimate ($\sigma_{\text{sec}}$) already scales inversely with the square root of the eclipse duration ($T_{\text{sec}}$). If `scale` represents a duration scale factor (e.g. $T_{\text{sec}} = \text{scale} \cdot T_{\text{pri}}$ due to orbital eccentricity), the raw depth uncertainty $\sigma_{\text{sec}}$ already accounts for $\sqrt{\text{scale}}$. Dividing $S_{\text{raw}}$ by $\sqrt{\text{scale}}$ penalizes the $Z$-score a second time. 

In the case of an eccentric eclipsing binary with $\text{scale} = 13.8$ and $S_{\text{raw}} = 7.2\,\sigma$:
$$S_{\text{scaled}} = \frac{7.2}{\sqrt{13.8}} = 1.94\,\sigma$$
This double-penalty deflates a statistically definitive $7.2\,\sigma$ secondary eclipse down to $1.94\,\sigma$, falling below typical vetting detection thresholds ($\sim 3\text{--}4\,\sigma$) and allowing an eclipsing binary to pass as a validated planet candidate.

#### Robust Replacement
1. **Unscaled Significance Evaluation:** Evaluate secondary eclipse significance using the true signal-to-noise ratio:
   $$S_{\text{sec}} = \frac{\text{depth}_{\text{sec}}}{\sigma_{\text{sec}}}$$
   where $\sigma_{\text{sec}}$ is calculated directly from the phase-folded out-of-transit variance over the duration $T_{\text{sec}}$, without applying additional post-hoc division by $\sqrt{\text{scale}}$.
2. **Two-Tier Secondary Threshold:** Flag target as a secondary eclipse / binary candidate if either:
   * $S_{\text{sec}} \ge 4.0$, **OR**
   * $S_{\text{sec}} \ge 3.0$ **AND** $\frac{\text{depth}_{\text{sec}}}{\text{depth}_{\text{pri}}} \ge 0.10$.
