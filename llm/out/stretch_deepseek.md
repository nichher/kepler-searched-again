I reviewed both files line by line, checked the physics/units algebra numerically (Sun-like star, P = 10 d, M_w = 0.6 → a ≈ 0.106 AU, R_E ≈ 7.5e6 m, depth ≈ 233 ppm, duration ≈ 3.3 h — matches the formulas in the code), and checked the BKJD/MJD arithmetic (BKJD = BJD − 2454833.0, MJD = JD − 2400000.5 ⇒ MJD = BKJD + 54832.5; BKJD 131.5 ↔ MJD 54964.0, BKJD 1591.5 ↔ MJD 56424.0, consistent with the hard-coded Kepler span).

## slb_filter.py

**Verified correct** (no bug found in the core logic):
- `load_stellar` l.34: logg is cgs, `10**logg/100` = m s⁻², M = gR²/G/ M☉ — correct (reproduces 1.004 M☉ for logg=4.44, R=1).
- `expected` l.40–44: Kepler's third law with (Ms+Mw)·M☉, R_E = sqrt(4 G M_w a)/c (D_L≈D_S self-lensing limit), amp = 2(R_E/R*)², crossing time = P R*/(π a) ×24 h — all dimensionally and numerically right.
- l.50 and l.22/89: glitch BKJD→MJD offset 54832.5 correct; l.97 padding `dur/48` is half the duration in days (hours/2/24), matching MJD-day quantities.
- l.83–87 band logic (Mw = 0.4–1.2 with ×2 allowance; asymmetric upper `+0.5 h` is slack, not a defect) and l.76–77 known-signal/slb exclusion are as documented.
- l.107–110 sorting/CSV writing, empty-rows fallback — fine.

**Findings**

1. **low — slb_filter.py:43 (and l.92–99): P ≤ 0 input is not rejected.** A detection row with `period_d = 0` reaches `expected()` where `a = 0` and line 43 does `0/0` → `ZeroDivisionError`, crashing the whole run. A very small positive P makes the `while t > 54964` loop at l.92 iterate ~(54964−ep)/P times (effectively a hang). Fix: right after parsing at l.67, `if not (P > 0 and math.isfinite(P)): d('bad period'); continue`.
2. **low — slb_filter.py:100: glitch masking is silently skipped when `n_ev == 0`.** If a detection's `epoch_mjd` lies outside the hard-coded [54964, 56424] (e.g., a reference epoch reported beyond the baseline, or a BKJD/MJD mix-up in one file), the loop counts nothing and the `if n_ev and ...` guard lets the detection through with `glitch_events=0`, defeating the mask. Fix: `if n_ev == 0: d('no events in span'); continue` before the ratio test.
3. **low — slb_filter.py:35 vs 71/76 (string-key joins): KIC keys are never normalized.** `st` is keyed by `r['kepid']` while detections/known use `r['kic']`; if either catalog writes IDs as `'757450.0'` or with whitespace, every `kic not in st` lookup silently drops the star as `'no stellar params'` (or the known list never matches). Not verifiable from the listing, but cheap to harden: `kic = str(int(float(r['kic'])))` in the detection loop and the same normalization in `load_stellar`/`known`.

## pilot_longdur.py

**Verified correct**: `base_env` strips `KR_*` (l.20); ±2 % search window (l.55) is consistent with the 0.5 % period-match tolerance and the epoch tolerance `max(dh/48, 0.1)` days (l.59) is the half-duration in days; CSV writer union-of-keys (l.74–76) is valid for the mixed `inj`/`fa` rows.

**Findings**

4. **medium — pilot_longdur.py:57–60: only `tce[0]` is inspected, so valid injections are silently recorded as NaN.** With red noise, or when the longer-duration grid points in grid B produce a higher-MES peak at a slightly different epoch/period inside the ±2 % window, the injected signal can be the second (or later) TCE. `tce[0]` then fails the period/epoch test and `mes{lab}` is `nan` even though the injection was detected, biasing the A-vs-B comparison toward "no difference". Fix: iterate all `tce` lines and take the max `float(t[4])` among those passing the period/epoch test (keep the matching line for `line{lab}`).
5. **low — pilot_longdur.py:70–71: `mes{lab}` and `line{lab}` disagree in the FA part.** `mes` is the maximum MES over all TCEs while `line` is always `tce[0]`; if KRS does not emit sorted output, the dumped line does not correspond to the recorded MES. Fix: `tbest = max(tce, key=lambda t: float(t[4]))` and use `tbest` for both.

**Uncertain — settle with these tests rather than guessing:**

6. **pilot_longdur.py:66 vs 69 (`KR_INVERT`).** The docstring groups `KR_INVERT=1` with the search settings (`KR_MIN_PERIOD`), but the code passes it only to `EXPORT` (l.66) and not to `KRS` (l.69). If `KR_INVERT` is read by the search executable (not the export stage), part 2 searches the *un-inverted* light curve and the false-alarm/`sec` numbers are for the wrong sign. Settle by grepping the export and search sources for `KR_INVERT`, or by running KRS once with `KR_INVERT=1` on a dump containing a known dip and checking whether the reported depth sign flips.
7. **pilot_longdur.py:13 (`E.NQ = 12` set after import).** This only works if `make_fits` reads the module global at call time; if `NQ` is baked into a default argument or into precomputed `E.C0`/end constants at import, the baseline stays at the module's default. Settle by printing `end - E.C0` from the first call (should be ≈ 12 quarters ≈ 1080 d).
8. **pilot_longdur.py:51 (`t0 = 130.0 + BK + ...`).** This constructs `t0` in **MJD** (≈ 54962.5). If the light curve written by `E.EXPORT`/`E.C0` is in **BKJD** (≈ 131, which is what Kepler FITS TIME columns are), the injection is ~54832.5 d after the baseline and *no transit is injected at all* — symptom: every part-1 `mesA/mesB` is `nan`. Settle by printing `E.C0`: ≈ 5.5×10⁴ ⇒ MJD, consistent; ≈ 10² ⇒ BKJD, and line 51 (and the TCE-epoch comparison at l.58) is off by `BK` days and must be removed.

No other wrong physics, unit, time-system, or statistics errors were found; the two files are otherwise sound.
