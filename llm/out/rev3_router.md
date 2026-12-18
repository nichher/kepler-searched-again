### Findings for `llm/facts/rev3/vet_v25_fixes.diff`

1. **`vet_v25_fixes.diff`, `tests/py/test_vet_v25.py:22-24` — Medium**
   `test_v25_occ_no_overflow_long_period` cannot fail on a regression of the `math.expm1` overflow fix: at `P=600.0, dur_h=0.5`, `ra = 1.09e-4`, `tday = 54.7 K`, and `x / tday = 404.3 < 709.78` (never overflows float64 `expm1`), and `o.get('occ_max_frac', 0)` together with `or o['fails'] == 'no-data'` passes vacuously if `vet()` exits early (e.g. only 1 transit in 4 quarters at `P=600`) without computing `occ_max_frac`.
   **Minimal fix:** Use parameters with `x / tday > 710` (e.g. `P=2000.0, dur_h=0.5` -> `x / tday ≈ 738`) on a light curve long enough to avoid `no-data`, and assert `'occ_max_frac' in o and 0 <= o['occ_max_frac'] < 1e-3`.

2. **`vet_v25_fixes.diff`, `tools/analysis/vet_periodic.py:122` (vs `:109`, `:145`) — Low**
   An 8-transit TTV candidate (`len(tr) == 8`) enters the TTV block (`:109`) and satisfies `len(dt) >= 8` (`:145`), yet `cons` has length `len(tr) - 1 == 7`, so `if cons.sum() >= 8:` can never be satisfied and `out['ttv_coh_p']` stays `NaN` (preventing TTV rescue whenever `len(tr) == 8`).
   **Minimal fix:** Change `if cons.sum() >= 8:` to `if cons.sum() >= 7:` (matching 8 consecutive transits, as in the previous `ok.sum() >= 8` / `nn = 7`), or raise the guards at `:109` and `:145` to `9` if 8 consecutive pairs are intended.

3. **`vet_v25_fixes.diff`, `tools/analysis/vet_periodic.py:224-226` — Low**
   Under `cuts={'kbonus': 1}`, a candidate with `4.0 <= sec_sig / sqrt(scale) < 5.0`, `sec_depth_ppm > 0.03 * depth_ppm`, and `occultation_ok(o) == True` is excused from `kb-secondary` without receiving the `secondary-occultation` warning (line 202 only emits that warning at `>= 5`).
   **Minimal fix:**
   ```python
   if g('sec_sig') / math.sqrt(scale) >= KBONUS_CUTS['sec_sig'] and g('sec_depth_ppm') > 0.03 * g('depth_ppm') and 'secondary' not in f:
       if occultation_ok(o):
           if 'secondary-occultation' not in warn: warn.append('secondary-occultation')
       else:
           f.append('kb-secondary')
   ```

### Verified correct
- `event_shifts` (`vet_periodic.py:51-71`): symmetric cadence grid including `0`, matched-filter significance `-rr[m].mean() * sqrt(k)`, and `sel` bounds match `smax`.
- `loo_median` (`vet_periodic.py:77-88`): leave-one-out neighbor median over `|ns - ns[i]| <= h` excluding self and NaNs.
- `occ_max_frac` (`vet_periodic.py:164-169`): overflow guard `x / tday < 700` (`expm1(700) ≈ 1.0e304 < float64 max`) and non-positive/NaN `P`, `dur` handling.
- `occultation_ok` and `verdict` (`vet_periodic.py:186-220`): NaN-safe, removes the 3-sigma margin, tightens phase window to `0.5 * dh / P_`, and preserves legacy/older-row fallback.
- `test_v25_verdict_rules` additions and `test_v25_quarter_depth_change_still_fails` (`test_vet_v25.py:9-14, 27-34`).
