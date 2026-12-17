### Blockers

1. **`--kbonus` contradicts `secondary-occultation` (`vet_periodic_v25.py:892-896, 921-922`)**
   When a USP planet's occultation passes the v2.5 allowance, `'secondary-occultation'` is added to `warn` and `'secondary'` is not in `f`. Line 921–922 then fires `kb-secondary` because `sec_sig / sqrt(scale) >= 4.0`, `sec_depth_ppm > 0.03 * depth_ppm`, and `'secondary' not in f` — failing the planet while simultaneously warning `secondary-occultation`.
   - **Fix**: Gate `kb-secondary` on `'secondary-occultation' not in warn` (and, if `4 <= sec_sig/sqrt(scale) < 5` should also respect the allowance under `--kbonus`, share a single helper `is_occ_allowed(o, scale)` between both checks).

2. **EBs with 15%–25% secondaries at phase 0.5 now pass (`vet_periodic_v25.py:890-894`)**
   `occ_max_frac` is already an extreme upper bound ($A_g = 1$ reflected light *plus* $A_B = 0$ no-redistribution thermal emission, capped at 0.10). Adding a $3\sigma$ margin on top of `allow` permits any secondary with depth ratio $r < \text{occ\_max\_frac} / (1 - 3/S)$ where $S = \text{sec\_sig}/\sqrt{\text{scale}}$. At $S = 5.0$ and `occ_max_frac = 0.10`, an EB with a **25% secondary** passes `secondary` (and is below `ph05_frac > 0.4`, so it passes `half-period` too).
   - **Fix**: Add a hard cap on `sec_depth_ppm / depth_ppm` (e.g., `sec_depth_ppm <= min(0.15 * depth_ppm, allow + 2 * es)` or `sec_depth_ppm <= 1.2 * allow` when `occ_max_frac` already includes $A_g = 1$ + thermal).

3. **`ttv_coh_p` normal approximation makes the 8–11 transit regime dead (`vet_periodic_v25.py:572, 576-579`)**
   `stats.norm.sf(rho * math.sqrt(nn - 1)) < 1e-3` requires $\rho \sqrt{n_n - 1} > 3.090$. Since $\rho \le 1$, this is mathematically impossible for $n_n \le 10$ (`ok.sum() <= 11`, where the minimum possible p-value is `0.00135` even for $\rho = 1.0$). Long-period TTV planets with 8–11 transits can never pass.
   - **Fix**: Use `rho, p = stats.spearmanr(a, b, alternative='greater')` (Student-$t$ with $n_n - 2$ dof; guard `np.isfinite(p)` -> else `1.0`).

4. **Missing depth-recovery and transit-retention guards in `chi2_p_ttv` (`vet_periodic_v25.py:582-598`)**
   - **Silent transit dropping**: If shifting by `sm` pushes boxes into gaps (`k < 0.5 * nin`), transits are dropped with only `len(dt) >= 3` required — a 50-transit EB could be evaluated on 3 surviving windows.
   - **No depth check**: `chi2_p_ttv` only checks scatter of `dt` around its own mean `dmt`. If `sm` drifts off-transit onto flat baseline, `dt ~ 0` has tiny scatter and passes `chi2_p_ttv > 1e-3`. A genuine TTV recovery must recover (and typically deepen) the transit.
   - **Fix**: Require `len(dt) >= max(8, int(math.ceil(0.8 * len(tr))))` and `dmt >= 0.8 * depth` (and `dmt > 0`) before setting `chi2_p_ttv`.

---

### Should-Fix

5. **Self-inclusion in `running_median(sh, k=7)` causes look-elsewhere bias (`vet_periodic_v25.py:251-257, 580`)**
   Transit `i`'s own max-picked shift `sh[i]` is included in its median window (4–7 entries), so `sm[i]` is correlated with transit `i`'s noise (especially at the ends of the light curve).
   - **Fix**: Use a leave-one-out running median (`v = np.concatenate([x[max(0, i-h):i], x[i+1:i+h+1]])`) so transit `i`'s depth is never measured at a shift chosen using transit `i`'s own residuals.

6. **Correlated baseline slopes / starspot modulation can spoof `ttv_coh_p` (`vet_periodic_v25.py:233-248, 574-579`)**
   Any unremoved stellar modulation or quarter-level detrending tilt with timescale $> P$ (or beat period $> P$) produces an autocorrelated slope across `[-dur, +dur]`. `event_shifts` then picks `-0.5 * dur` or `+0.5 * dur` in long runs, yielding `ttv_coh_p << 1e-3` with zero TTVs. Combined with finding 4, a modulated blend/EB can pass.
   - **Fix**: In addition to leave-one-out smoothing and requiring `dmt > depth` (a true TTV recentering must *increase* depth relative to the smeared linear ephemeris, e.g., `dmt > 1.05 * depth`), consider detrending a local linear baseline or rejecting shifts when a large fraction of `sh` is pegged at `+-smax`.

7. **`OverflowError` in `occ_max_frac` for long-period / short-duration candidates (`vet_periodic_v25.py:640-643`)**
   When `x / tday > 709.78` (`P / dur > ~88,800`, e.g., `P = 1000 d, duration_h = 0.25`), `math.expm1(x / tday)` raises `OverflowError` and aborts `vet()`. Also if `dur <= 0`, `tday == 0` raises `ZeroDivisionError`.
   - **Fix**: `th = math.expm1(x / 5800.0) / math.expm1(x / tday) if tday > 0 and x / tday < 700 else 0.0`.

8. **TTV depth test uses smeared linear-ephemeris `floor` (`vet_periodic_v25.py:522, 589`)**
   For high-SNR TTV planets, the linear-ephemeris `depth` is smeared downward by 20–50%, making `floor = 0.15 * abs(depth)` too small for the deeper recentered depths `dt` and risking false fails on bright TTV planets.
   - **Fix**: Compute `dmt0` (unfloored weighted mean of `dt`) and use `floor_ttv = max(floor, 0.15 * abs(dmt0))` in `wt`.

9. **`near05` window of `+-1 duration` is overly wide for circular USP occultations (`vet_periodic_v25.py:889`)**
   At $P = 0.84\text{ d}, T = 1.8\text{ h}$, `dh / P_ = 0.089`, allowing eccentric EB secondaries at phase 0.41–0.59 (completely disjoint from phase 0.5) to qualify as planetary occultations. Since the secondary scan step is `0.5 * dur / P` (line 624), a true phase-0.5 occultation peaks within `0.5 * dur / P`.
   - **Fix**: Tighten to `abs(g('sec_phase') - 0.5) <= max(0.5 * dh / P_, 0.005)`.

10. **Gaps in transit number `ns` ignored by `spearmanr` and `running_median` (`vet_periodic_v25.py:251-257, 577`)**
    Consecutive entries in `sh[ok]` are paired and smoothed by array index even across multi-quarter gaps, mixing unrelated TTV phases.
    - **Fix**: In `spearmanr`, restrict to pairs with small transit-number separation (e.g., `np.diff(ns[ok]) <= 3`, falling back if too few) or weight/window `running_median` by transit-number distance rather than raw index.

---

### Nits

11. **Asymmetric `grid` in `event_shifts` excludes `0.0` (`vet_periodic_v25.py:236`)**
    `np.arange(-smax, smax + 1e-9, CAD)` is asymmetric and misses `0.0` whenever `smax` is not an integer multiple of `CAD`.
    - **Fix**: `m = int(math.floor(smax / CAD + 1e-9)); grid = np.arange(-m, m + 1) * CAD`.

12. **`sec_phase` is rounded inside `vet()` (`vet_periodic_v25.py:635`)**
    Violates the v2.4 invariant (line 844) that `vet()` keeps full precision and only `round_row()` rounds. Move `sec_phase=3` into `OUT_ROUND` and store raw `best[2]` in `vet()`.

13. **Test gaps (`tests/py/test_vet_v25.py`)**
    Add tests covering:
    - `--kbonus` with a Kepler-10 b-like occultation (catches Blocker 1).
    - Moderate-SNR EB with a 15%–25% secondary at phase 0.5 (`sec_sig ~ 5.5`; catches Blocker 2).
    - TTV planet with 8–11 transits (catches Blocker 3).
    - Shifted transits falling into gaps and off-transit shifts (catches Blocker 4).
    - Slow sinusoidal/spot modulation (correlated slope, no TTV) failing `inconsistent-depths` (catches Finding 6).
    - Long-period / short-duration `occ_max_frac` (e.g. `P = 1000 d, dur_h = 0.25`; catches Finding 7).
    - Eccentric EB secondary at `0.5 - 0.8 * dur / P` (catches Finding 9).
    - `--legacy-rows` (`cuts={'legacy': 1}`) combined with v2.5 verdict paths (currently only tested without `cuts`).
