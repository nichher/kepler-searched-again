## (a) Status of the three original findings

**1. Secondary gate — NOT fully fixed (High).**
The gate is implemented at `vet_periodic.py:1078-1083` (`SEC_HALF_CUT=3.0`, l.1024), but the half-mission branch (l.1079) cannot do what the docstring says. `sec_half_min` is computed at l.733-738 as each half's significance divided by the **same** `sig1`, so for a phase-coherent dip `sec_half_min ≈ sec_sig / √2`. Consequently, when `sec_sig ≥ 5` (the failure threshold), `sec_half_min ≥ 5/√2 = 3.54 > 3.0` in expectation: the half branch is *always* satisfied at the threshold, so raw significance still counts and phase-coherent red noise at 5.1σ still fails. The only case the gate now saves is one that does **not** replicate in the halves (a glitch), i.e. not the case in the finding. The test `VAR` (tests l.40-41) masks this by hard-injecting `sec_half_min=0.2`, which a phase-coherent signal cannot produce.

**2. Odd/even — fixed.**
`wm_emp` now returns per-class dof (`n_-1`, l.677-686); `welch_dof` (l.976-981) and `two_sided_p` (l.984-986) implement Welch–Satterthwaite correctly (note `e1**4/n1` is the 4th power of the standard error over `k-1`, which is the correct term); the verdict (l.1051-1061) compares the two-sided p to `OE_P_CUT = 2*norm.sf(3) = 0.0026998` (l.989), and a NaN `odd_even_p_emp`/`odd_even_sig_emp` falls through to `odd_even_sig` rather than disabling the veto. `stats.t.sf`/`norm.sf` usage is correct.

**3. kb-secondary — fixed.**
`vet_periodic.py:1130` now uses `ss`, the value selected by `sec_mode` at l.1074-1083, instead of the hard-coded `sec_sig/sqrt(scale)`.

## (b) New bugs, severity-ranked

**High — 1. Half-mission cut 3.0 is not a discriminator and is tuned to Kepler-1541 b (`vet_periodic.py:1024,1079`).**
Because `sec_half_min ≈ sec_sig/√2` for a coherent signal (l.733-738), any cut below `5/√2 ≈ 3.54` is automatically true whenever the raw rule fires. `3.0` is thus mathematically "always on" for coherent signals. K1541's 3.24 clears it by 0.24 (tests l.43-44,61-63); raising the cut to anything that actually separates coherent noise (e.g. ≥3.6) makes K1541 fall back to scaled (7.16/√13.529 = 1.95 < 5) because its scan is 2.42 < 4.49 — i.e. the cut was chosen between 3.0 and 3.24 to keep that one SB1 failing, not from a calibrated distribution.
*Failing input:* `BASE + dict(depth_ppm=1000, sec_depth_ppm=50, sec_sig=5.1, null_chi2red=25, sec_sig_scan=1.0, sec_scan_cut=4.5, sec_half_min=3.6, sec_phase=0.37, occ_max_frac=0.0005)` → gated returns `'secondary'` (as `vet()` would for a coherent 5.1σ dip, since it would produce `sec_half_min ≈ 3.6`).

**High — 2. Gate silently passes real EBs in the 3–20 % secondary-depth band (`vet_periodic.py:1079-1103`).**
`secondary` needs scaled ≥5, `secondary-local` needs `sec_depth > 0.2*depth` **and** `sec_sig_scan >= sec_scan_cut`. An EB whose secondary is 5–20 % of the transit depth, on a red-noise star, with scan just under the cut and `sec_half_min < 3`, now passes where v2.5 (raw) failed it.
*Failing input:* `BASE + dict(depth_ppm=1000, sec_depth_ppm=150, sec_sig=6.0, null_chi2red=9.0, sec_sig_scan=4.0, sec_scan_cut=4.5, sec_half_min=2.5, sec_phase=0.40, occ_max_frac=0.005)` → scaled = 2.0, `secondary-local` needs >200 ppm so False, no fail at all.

**Medium — 3. `vet()`'s secondary-column computation is untested by the new suite (`vet_periodic.py:722-738`).**
Every secondary test in `test_vet_v26.py` injects `sec_sig_scan`/`sec_scan_cut`/`sec_half_min` into `verdict()`. A regression in l.733-738 (e.g. `sec_half_min` becoming NaN, or losing the `sqrt(nin/k)` factor) would not fail any v2.6 test, including `test_v26_kepler1541b_still_fails` (which injects 3.24).
*Failing input:* change l.738 to `out['sec_half_min'] = np.nan` — all 164 lines of the new test file still pass.

**Medium — 4. `odd_even_p_emp` / `odd_even_sig_emp` rounding can flip the strict threshold on re-score (`vet_periodic.py:996,1006-1009`).**
`odd_even_p_emp` is rounded to 3 sig figs and `odd_even_sig_emp` to 2 dp, while the cut `0.0026998…` sits between representable rounded values.
*Failing input:* row with `odd_even_p_emp=0.002695, odd_even_sig_emp=3.5` → fails now; after `round_row()`, `odd_even_p_emp=0.0027` and re-verdict gives `0.0027 < 0.0026998` = False → no fail. Likewise `odd_even_sig_emp=2.996` (no p, v2.5 row) passes now, then rounds to `3.00` and fails on re-score.

**Medium — 5. Empty parity class still disables odd/even (`vet_periodic.py:668-696,1054-1060`).**
`wm()` returns `(nan,nan)` when a class is empty (`~odd` or `odd` has zero events), so `odd_even_sig`, `odd_even_sig_emp` and `odd_even_p_emp` are all NaN. The verdict then takes the `else` branch `nan >= 3` → False: the veto is off, exactly the failure mode of finding 2, still reachable when transit numbers skip parity.
*Failing input:* `BASE + dict(n_tr=2, odd_n=2, even_n=0, odd_even_sig=nan, odd_even_sig_emp=nan, odd_even_p_emp=nan)` with `min_events=2` → passes (a 2-event EB whose two transits are both odd-numbered is never tested).

**Low — 6. NaN dof/error silently becomes the normal distribution (`vet_periodic.py:979-986`).**
`welch_dof` treats `np.isfinite(n1)` as the condition; a NaN `e` gives `t1=nan`, `nan > 0` is False, and the function returns `np.inf` (line 981) — "known error" — rather than NaN. `two_sided_p` then checks `np.isfinite(dof)`: a NaN dof is also treated as `inf` and falls back to `stats.norm.sf` (l.986).
*Failing input:* `welch_dof(float('nan'), 3.0, 1.0, 3.0)` → `inf`; `two_sided_p(2.0, float('nan'))` → `0.0455` (normal tail) instead of NaN.

**Low — 7. `welch_dof` can return 0 / divide-by-zero on degenerate dof (`vet_periodic.py:979-981`).**
If `t1+t2` overflows to `inf` (e.g. extreme `e`), `(e1²+e2²)² / inf` → `0.0`, which is then passed to `stats.t.sf(·, 0.0)` (returns NaN) → `two_sided_p` gives NaN and the verdict falls silently back to `odd_even_sig`. Not reachable from `vet()`'s current value ranges, but the guard `t1+t2 > 0` does not check finiteness.

**Low — 8. Old v2.5 rows keep the miscalibrated rule (`vet_periodic.py:1057-1058`).**
Intentional per the comment, but worth stating in the review: a v2.5 row with `odd_even_sig_emp=4.0`, `odd_even_p_emp` absent, still fails at `>= 3`, whereas an equivalent v2.6 row (2+2 events, t≈4, p≈0.048) passes. Re-scoring v2.5 output does not apply the calibration fix.

## (c) Will the new tests catch a regression?

Mostly no for the secondary gate, yes for odd/even and kbonus.

- **Secondary tests do not exercise the path they are meant to fix.** `test_v26_variability_secondary_no_longer_fails` (tests l.47-51), `test_v26_confirmed_secondary_still_fails` (l.54-58) and `test_v26_kepler1541b_still_fails` (l.61-63) all pass synthetic columns straight to `verdict()` with an unphysical `sec_half_min` (0.2 for a coherent signal, 3.24 for K1541). Nothing runs `vet()` on a light curve with phase-coherent red noise, so l.722-738 and the `sec_half_min ≈ sec_sig/√2` relation are never checked. Also the cut boundary is asserted exactly (3.0 fails, 2.9 doesn't, l.56-57), which locks the tuned value rather than testing a physically justified one.
- **Odd/even tests are good.** `test_v26_welch_helpers`, `test_v26_odd_even_two_vs_two_calibrated` (which independently reproduces the `wm_emp` estimator) and `test_v26_odd_even_columns_from_vet` would catch changes to the dof formula, the p formula, and the NaN fallback. Gap: the verdict boundary test is only exercised through `t=3.5`/`25`, so an inversion of `<`/`≤` at `OE_P_CUT` is not tested.
- **Kbonus test covers all modes** including the `'secondary' not in f` interaction (l.169-170); solid. It doesn't test `tier` mode, where `ss` is raw.
- **Round-trip is untested:** no test calls `round_row()` and re-runs `verdict()`, so the p/sig rounding flips above are invisible.
