### Scope note (missing files)
Only `extract2.py`, `core.py`, `v2.py`, `template.py`, and `combine.py` were provided. The following referenced components are absent and could not be audited:
- `pipeline.py` (**where the two-pass fit and LSF holding from neighbouring chunks live**, plus the definitions of `r['vel']`, `r['dv']`, `r['verr']`, and `P.DEFAULT`),
- `data.py`, `evaluate.py`, `harness.py`, `stars.json` (initial wavelength scale air vs. vacuum, `tem.voff`, `star_rv0` units, `o.jd` midpoint convention),
- C sources (`iodc.c`, `iodk_kernel.h` — `iodc_stack` and `iodk_fit_many`).

---

### What looks clean (no serious issues found in the shown code)
- **No leak from published velocities or between tuning/sealed splits:** `o.truth` is only carried as metadata (`v2.py:30,33,209`) and subtracted in scoring (`v2.py:77`). `nights()` splits `i[::2]` vs. `i[1::2]` strictly (`v2.py:15`), and `loo_fits`, `chain`, and `chain_iter` stay within the requested split.
- **Doppler sign consistency:** Positive `vel` is redshift in both `combine.py:13` (`z = sqrt((1+b)/(1-b)) * (1 + voff/CL) - 1`) and `template.py:37-38,90-91` (`LS = lam / sqrt((1+b)/(1-b))`). Subtracting and adding back `dv` is consistent across `v2.py:74,76,217` and `template.py:25,79`.
- **Air vs. vacuum wavelengths:** No air/vacuum conversion occurs in any of the five files (cannot check whether the atlas, template, and initial wave solution agree).
- **Non-relativistic `voff` factor (`combine.py:13`):** `(1 + voff/CL)` vs. `sqrt((1+voff/CL)/(1-voff/CL))` differs by a constant `0.5 * voff² / c` (~1.5 m/s at 30 km/s), removed by mean subtraction (`v2.py:77`); the annual barycentric cross-term is `< 0.001 m/s`. *(However, a wrong **sign** or bad value of `tem.voff` — not visible here — would cause `2 * (voff_err / c) * v_b` ≈ 0.2 m/s per km/s error, i.e., ~6 m/s peak-to-peak if sign-flipped at 30 km/s.)*
- **Keck longitude (`combine.py:5`):** `longi=-155.4717` is Keck II rather than Keck I (`-155.47472`, HIRES), a ~300 m offset causing ~0.02 m/s diurnal velocity error.

---

### Findings

#### 1. Inverse-variance collapse from noisy per-chunk MAD weights (`combine.py:40,43` and `v2.py:75,217`) — **CONFIRMED**
- **Where:** `combine.py:40` computes `s = robust_sd(R, 0) * np.sqrt(no / max(no - 1.0, 1))`, floors it at `min_sig=4.0`, and `combine.py:43` sets `W = 1 / (1 + (|t|/3)**4) / s**2` inside a 30-iteration loop updating `rv`, `off`, and `s` together. `v2.py:75` and `v2.py:217` call `combine.chunk_series(V, None)` with `nu=0.0, prior_sig=None, floor=0.0` (ignoring formal chunk errors `r['verr']`).
- **Concrete case:** With `no = 10–20` nights (and ~624 chunks), the MAD estimator has only ~37% asymptotic efficiency (effective `df ≈ 3.7–7.4`). Chunks whose residuals happen by chance to be small get large weight `∝ 1/s²`, which pulls `rv` toward them, shrinking their residuals `R = V - rv - off` further until they hit `min_sig = 4.0`. A chunk collapsing to `4 m/s` gets `~40×` the weight of a `25 m/s` chunk, shrinking the effective chunk count `N_eff = (ΣW)² / ΣW²` and overfitting noise.
- **Velocity error:** Not precisely estimated (depends on `no` and the true distribution of chunk sigmas), but easily **~1–3 m/s** excess scatter above the photon-noise floor when `N` is small.

#### 2. Severely underestimated quoted RV errors (`combine.py:47`, `combine.py:40`) — **CONFIRMED**
- **Where:** `combine.py:47` sets `err = np.sqrt(np.nansum(W ** 2 * R ** 2, 1)) / W.sum(1)`.
- **Concrete case:** (a) No leverage/dof correction for fitting `off[j]` across `no` nights and `rv[i]` across chunks (especially large for the collapsed high-weight chunks in Finding 1); (b) `W` is negatively correlated with `R²` via both `1/s²` and the Student-like factor `1/(1 + (|t|/3)**4)`, biasing `ΣW²R²` low; (c) treats the ~624 chunks on a night as independent, ignoring night-level correlated errors (e.g., LSF/wavelength/scattered-light errors); (d) `combine.py:40` uses `no` instead of each chunk's actual finite night count `n_c` (up to 30% missing allowed at `combine.py:30`).
- **Velocity error:** Quoted `err` can be low by **a factor of ~2–4×** (explaining why `f` in `v2.py:97` can sit near 1 m/s while true RMS vs. published is ~4 m/s).

#### 3. Cosmic-ray detector misses moderate/strong hits and corrupts rows on bright hits (`extract2.py:68,101-105`) — **CONFIRMED**
- **Where:** `extract2.py:68,104`: `bad = inap & (~G | ((D - M) ** 2 > crsig ** 2 * (Vm + (mism * M) ** 2)))` with `crsig=6.0`, `mism=0.08`.
- **Concrete case:**
  1. **Missed CRs:** `crsig * mism = 0.48`. At S/N ~200 (`f ≈ 40,000 e-`, peak pixel `M ≈ 12,000 e-`), photon noise is `<1%`, yet a CR must exceed **48% of `M` (~5,760 e-, >50σ!)** to be flagged. A +4,000 e- CR (~10% of the row flux) passes undetected as a single-pixel spike.
  2. **Bright CRs wipe out rows:** `f` is initialized to raw `f0` (`extract2.py:87,101`), which includes unflagged CRs. For a +50,000 e- CR on a 10,000 e- row, `f0 = 60,000`, so `M = f0 * Pm` exceeds the real star pixels by `6×`; the real pixels fail the CR test, get replaced by `M`, `lost > 0.5`, and the entire row becomes `NaN` (`extract2.py:108`).
  3. **Bad pixels (`~G`) bias `f0` low:** `f0` simply omits masked pixels (`extract2.py:87`) without normalizing by `Σw·Pm`, biasing `M` low in the 2-iteration loop.
- **Velocity error:** Not estimated (single undetected +10% pixel spike creates a large local velocity outlier in its chunk, partly damped by `chunk_series` outlier weighting, or introduces systematic bias if clustered).

#### 4. Extraction variance ignores detector `V`, flat-fielding, background error, and repaired pixels (`extract2.py:103,108-109,126`) — **CONFIRMED**
- **Where:** `extract2.py:109`: `err = np.sqrt(np.sum(w ** 2 * np.where(np.isfinite(V) & inap, np.clip(Dr + B, 0, None) + rn ** 2, 0), 1))`.
- **Concrete case:**
  - `V` (divided by `pflat**2` at `extract2.py:126`) is never used except for `np.isfinite(V)`. For a pixel with `pflat = 0.85`, the true variance is `sci_flat/0.85 + rn²/0.85²`, not `sci_flat + rn²`.
  - The pixel-flat noise returned at `extract2.py:36` is discarded at `extract2.py:126`.
  - Variance of the subtracted background `B` (estimated from only ~6 pixels across `bg=(5.5, 8.5)`, `extract2.py:68,75-85`) is omitted.
  - Pixels replaced by the model `M` (`bad`) are treated as independent measurements with normal photon variance.
  - Rows set to `f = np.nan` (`lost > 0.5`, `extract2.py:108`) retain finite `err` at line 109.
- **Velocity error:** Not estimated (small per-pixel variance bias unless `B` is large or `pflat` is far from 1; also causes `clean_obs` or chunk `verr` to mis-weight bad/repaired pixels).

#### 5. Approximate LOO template refinement leaks night `i` into `loo[i]` at iteration 2 (`v2.py:161-176,180,183-194`) — **CONFIRMED**
- **Where:** `v2.py:180` sets `NITER = 2`. In both `chain_iter` (`v2.py:170-174`) and `chain_obs` (`v2.py:188-192`), iteration `k = 1` sets `T = full = S.solve(())[0]`, which includes night `i` with weight `1/N`. Iteration `k = 2` then fits all nights `j != i` against `T_full` and adds `S.solve({i}) - T_full` to `loo[i]`.
- **Concrete case:** Let `r_i = data_i - M(T0)`. At `k = 1`, `T_full ≈ T0 + (1 - 1/N) dT_{1,-i} + (1/N) r_i`. At `k = 2`, each night `j != i` has residual `r_j - T_full`, so averaging over `j != i` gives `dT_{2,-i} ≈ (1/N) dT_{1,-i} - (1/N) r_i`. Adding this to `loo[i]` yields `T0 + (1 + 1/N) dT_{1,-i} - (1/N) r_i` — it both **anti-leaks** `-(1/N) r_i` (night `i`'s own noise/artifacts at night `i`'s stellar-frame wavelengths) and over-applies `dT_{1,-i}` by `1/N`. (The docstring at `v2.py:164` notes the `1/N` leak.)
- **Velocity error:** Not estimated (scales as `1/N`; small for `N > 30`, meaningful for small `N` or if night `i` has a strong residual artifact; note that a pure Doppler shift is orthogonal to `dM/dv_i` at night `i`'s fitted velocity, so this is mainly noise/bias rather than direct signal absorption).

#### 6. `iodk_fit_many` backend path does not NaN out failed fits (`core.py:177-188` vs `192-193`) — **SUSPECTED**
- **Where:** `core.py:182-188` returns `r` immediately after `iodk_fit_many`. Only the legacy path (`core.py:192-193`) executes `bad = (r['status'] == 2) | (r['status'] == 3); p[bad] = np.nan`.
- **Concrete case:** Unless the C kernel (`iodk_fit_many`, source not provided) writes `NaN` into `p` itself on status 2 or 3, failed/unconverged chunks enter `r['vel']`, `template.py:84`, and `combine.py:29` with finite garbage values.
- **Velocity error:** Not estimated (depends on failure rate and C kernel behavior).

#### 7. `flat_model` omits `lsftab` and hardcodes `osample=4`, `pad=10` (`template.py:16,78`) — **SUSPECTED**
- **Where:** `template.py:16` builds `core.ChunkSet(model, r['flux'][g], None, tem.wave[g], tem.flux[g])` without passing `lsftab`, and uses default `pad=10`; `template.py:78` hardcodes `osample=4`. `template.py:16` also freezes the atlas window on the *fitted* `r['p']` rather than the initial `p` used in the fit.
- **Concrete case:** If the two-pass fit (in missing `pipeline.py`) holds the LSF from neighbouring chunks using `lsf=('table', ...)` or uses non-default `osample`/`pad`, `flat_model` evaluates `M_I2` with a missing `lsftab` (NULL pointer or wrong LSF) or mismatched model grid.
- **Velocity error:** Not estimated (catastrophic if `lsf=('table', ...)` is used with `lsftab=None` in C).

#### 8. Template stack weighting uses `1 / flux` (biased negative in deep lines) and ignores `sw` magnitude (`template.py:36,88`) — **CONFIRMED**
- **Where:** `template.py:36` and `template.py:88`: `w = np.where((r['sw'][g] > 0) & np.isfinite(MI) & (MI > 0) & np.isfinite(q), MI ** 2 / np.clip(fl, 1, None) * td ** 2, 0)`.
- **Concrete case:** (a) Negative noise fluctuations `ε < 0` in measured flux `fl = μ + ε` receive larger weight `1/(μ + ε)`, biasing `E[w·q]` negative by `≈ -1/(MI·td)` per pixel (~`-0.003%` at `fl = 40,000 e-`, much larger in deep line cores or low-S/N regions); (b) actual extraction inverse-variance weights in `r['sw']` are ignored except for `> 0`. Also, `td` is accepted in `(0.6, 1.4)` (`template.py:30,84`) but clipped to `[0.7, 1.3]` (`template.py:34,86`), causing up to ~7% scale error in `dT` on extreme-`td` chunks.
- **Velocity error:** Small (< ~0.1–0.3 m/s typically); larger in low-S/N spectra with deep lines.

#### 9. Single `NaN` in `tem.flux[c]` wipes out entire chunk `c` in `Stack.solve` (`template.py:96,101`) — **CONFIRMED**
- **Where:** `template.py:96` computes `tm = np.ascontiguousarray(np.mean(t.flux, 1), float)` (unlike `correction_py` at `template.py:26` which uses `np.nanmean`).
- **Concrete case:** If one pixel of `tem.flux[c]` is `NaN`, `tm[c]` is `NaN`, making all of `dT[c]` `NaN`; `np.where(np.isfinite(t.flux), t.flux + dT, t.flux)` at `template.py:101` then turns every pixel of chunk `c` into `NaN`.
- **Velocity error:** Loss of 1/624 chunks per affected chunk (negligible unless widespread).

#### 10. Minor edge cases noted in passing
- **`core.py:99-100` (`to_compat`):** computes `xs = x + [-m, m]` on line 99 but uses `x` instead of `xs` on line 100 (window mismatch of 0.5 px; only affects `to_compat`). — **CONFIRMED**
- **`extract2.py:33` (`pixel_flat`):** runs `median_filter(S, size=(win, 1))` along constant columns rather than along the curved trace (~0.43 px spatial shift across 41 rows), slightly blurring the flat reference near steep order edges. — **CONFIRMED**
- **`template.py:48` (`correction_py`):** `np.nan_to_num(Q[n, c])` substitutes zeros before `np.interp`, pulling valid neighbors slightly toward 0 (reference Python implementation; pipeline calls C `iodc_stack`). — **CONFIRMED**
- **`v2.py:140-144` (`clean_obs`):** if invoked, flags `|data/model - 1 - smooth| > 4*sd` dilated by 2 px, which can mask the steep cores of strong lines under a Doppler residual (not called in `chain_obs`). — **CONFIRMED**

---

### Top 3 findings to fix first (and one decisive test each)

1. **Per-chunk MAD weighting collapse and underestimated `err` (`combine.py:40,43,47` and `v2.py:75,217`)**
   - **Test:** On the tuning nights, compute the effective chunk count `N_eff = (ΣW)² / ΣW²` per night and the number of chunks pinned at `min_sig = 4.0`. Then compare pooled RV RMS vs. published and `halfsplit` for (a) current `chunk_series(V, None)`, (b) `chunk_series` with `prior_sig = median(verr, axis=0)` and `nu = 20–50` (already supported by `combine.py:41-42`), and (c) simple `1/verr²` or uniform robust weights. A large jump in `N_eff` and drop in RMS/`halfsplit` proves the collapse.

2. **Cosmic-ray threshold misses up to 48% peak-pixel CRs and raw `f0` wipes rows (`extract2.py:68,101-105`)**
   - **Test:** Inject single-pixel CRs at 15%, 30%, and 45% of the trace-peak pixel flux (and one at `5×` row flux) into a clean science frame, run `extract_order`, and record both `nrep` and the residual `f_cr / f_clean - 1`. Then lower `mism` from `0.08` to `0.02` (and initialize `f` from a profile-scaled median instead of raw `f0`), re-extract, and check whether the missed-CR spikes disappear and whether chunk outlier fractions / night RV RMS drop.

3. **Iteration-2 `T_full` leak in `chain_obs` / `chain_iter` (`v2.py:161-176,180,183-194`)**
   - **Test:** For one star on tuning nights (pick the star with the smallest `N`), run exact 2-iteration LOO (excluding night `i` from *both* iterations 1 and 2 — `N` independent 2-iteration stacks) and compare the resulting per-night RVs and pooled RMS against `chain_obs(..., niter=2)`. Any shift scaling as `~1/N` (or change in RMS / injection recovery gain) measures the exact impact of the leak. *(Also run a 1-second check on `core.py:177-188`: inspect `np.isfinite(r['p'][np.isin(r['status'], [2, 3]), 0]).sum()` on cached fits to immediately prove or disprove Finding 6.)*
