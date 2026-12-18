### Findings

---

### [CRITICAL] `st_train.py`: Un-injected SAP flux grid during transit injection corrupts `sap_pdc` feature and breaks classifier

- **File and line numbers:** `st_train.py` line 105; `st_feat.py` lines 121–123.
- **What goes wrong:** In `star_job(kic)`, `g = F.raw_grid(p)` is loaded once at line 68 from the un-injected FITS/NPZ data. When transits are injected (lines 101–102), the injection function `inj` is applied to PDC flux inside `star_events()` (`prepare()`), producing a transit dip in PDC residual array `ri`. However, `_rows()` at line 105 receives the un-injected engineering grid `g`. 
  Inside `st_feat.event_features()`:
  - `pz` measures the PDC depth of the injected transit ($\approx -5$ to $-20\sigma$).
  - `sz` measures `g['sapn']` (un-injected SAP flux) at the transit center, which is pure noise ($\approx 0\sigma$).
  - `f['sap_pdc'] = sz / pz` evaluates to $\approx 0.0$ for **all** injected transits (`label = 1`).
  
  For real transits (and instrumental PDC dips present in actual data), both SAP and PDC exhibit matching depth, so `sap_pdc` $\approx 1.0$. As a result, `HistGradientBoostingClassifier` learns that `sap_pdc ≈ 0` indicates a positive transit (`label 1`), while `sap_pdc ≈ 1` indicates non-transits (`label 0`). When evaluated on test or real survey candidates (`st_scan.py`), genuine transits (with `sap_pdc ≈ 1`) will be systematically scored near 0 (rejected as glitches).
- **Fix:** Update `g['sapn']` with the injection when building injection rows in `st_train.py`:
  ```python
  # st_train.py line 105
  g_inj = dict(g)
  g_inj['sapn'] = g['sapn'] * inj(g['t0'] + np.arange(g['sapn'].size) * S.CAD)
  rows = _rows(kic, 'inj', 1, tgi, ri, evi, g_inj, extra=info, keep=hit)
  ```

---

### [HIGH] `st_ttv.py`: `link()` fails to test the observed period of double transits against candidate perturbers

- **File and line numbers:** `st_ttv.py` lines 65, 90.
- **What goes wrong:** `link(ev_t, ...)` for double transits (`len(ev_t) == 2`) tests candidate perturber periods `p2` from `cands`. At line 90, `link` iterates through three discrete trial periods: `p in (p2 * 0.9, p2, p2 * 1.1)`. For each trial period, `double_allowed(p, t1, t2, times)` is called, which checks (line 65):
  `if n < 1 or abs(abs(t2 - t1) - n * p) > 0.3: return False`
  
  Suppose a double-transit candidate has separation $\Delta t = |t2 - t1| = 305$ days, and a candidate perturber period is $P_2 = 300$ days (a 1.6% period mismatch, well within `tol = 0.10`). `link()` tests $p \in \{270, 300, 330\}$ days. For $p = 300$, $|305 - 300| = 5.0 > 0.3$ days, so `double_allowed()` returns `False`. The actual period implied by the double transit ($p_{\text{obs}} = 305$ days) is never evaluated. Consequently, almost all valid double transits with non-zero TTV/period mismatches are rejected by `link()`.
- **Fix:** In `link()`, for double transits, compute $p_{\text{obs}} = |t2 - t1| / n$ for integers $n \ge 1$, verify $p_{\text{obs}}$ is within tolerance of $P_2$, and test $p_{\text{obs}}$ in `double_allowed()`:
  ```python
  # st_ttv.py line 90
  if len(ev_t) == 2:
      dt = abs(ev_t[1] - ev_t[0])
      n = max(1, round(dt / p2))
      p_obs = dt / n
      if p_obs >= pmin and abs(p_obs / p2 - 1.0) <= tol and double_allowed(p_obs, ev_t[0], ev_t[1], times):
          mis = abs(p_obs / p2 - 1.0)
          if best is None or mis < best[2]:
              best = (p2, tag, mis)
  ```

---

### [MEDIUM] `st_feat.py`: Half-duration window size definition mismatch with `st_search.py`

- **File and line numbers:** `st_feat.py` line 89; `st_search.py` lines 127–128.
- **What goes wrong:** In `st_search.py`, event duration `dh` is converted to cadences via `m = max(2, int(round(dh / 24.0 / CAD)))`, and `h = m // 2`. In `st_feat.py`, line 89 computes `h = max(1, int(round(dd / 2 / S.CAD)))` where `dd = e['dur_h'] / 24.0`.
  For `dur_h = 4.5`:
  - `st_search.py`: $4.5 / 24 / 0.0204336 = 9.176 \implies m = 9, h = 4$.
  - `st_feat.py`: $4.5 / 24 / 2 / 0.0204336 = 4.588 \implies h = \text{round}(4.588) = 5$.
  
  This creates a 1-cadence offset in feature extraction windows (`seg`, `_z`) relative to the window geometry used during event identification in `st_search.py`.
- **Fix:** Align `h` calculation in `st_feat.py` with `st_search.py`:
  ```python
  # st_feat.py line 89
  m = max(2, int(round(e['dur_h'] / 24.0 / S.CAD)))
  h = m // 2
  ```

---

### Verified Correct

- **Resonance & Density Formulas (`st_ttv.py` lines 27–41, 80–84):** The first-order $j:j-1$ resonance formula $P_2 = j / ((j-1)/P_1 \pm 1/P_{\text{ttv}})$ correctly predicts perturber periods. The density-duration minimum period formula $P_{\min} = 365.25 (D / 13)^3 (\rho / 1.41) / \text{ecc\_fac}^3$ correctly models the apastron transit limit for eccentric orbits.
- **Search Grid & Detrending (`st_search.py` lines 65–153):** Regular cadence grid construction (`CAD = 0.0204336`), windowed running median detrending, cumulative sum box-filtering, robust scatter scale estimation ($1.4826 \times \text{MAD}$), and candidate suppression ($m$ cadences) are implemented correctly.
- **Engineering Data Parsing (`fetch2.py` lines 27–60):** FITS parsing via `astropy.io.fits`, S3 key retrieval for long-cadence (`_llc.fits`) files, quality filtering, and array concatenations are exact.
- **Workflow Pipeline & Security (`st-run.yml` lines 71–106):** Runner execution logic, matrix shard partitioning, payload TAR packaging, and AES-256-CBC + RSA-OAEP encryption prior to artifact storage are properly implemented.
