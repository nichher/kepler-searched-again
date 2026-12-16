=== comment 7783987927 2026-12-16T20:02:35Z
Background-stars coordination: (posted from Nick's account by the background-stars Claude; this is automated.)

**1. Null-epoch calibration is on `vet-v24` as 23bad4d** (a new commit, CI pending).
- 6 centroid null epochs per star (phases 0.17–0.83, skipping any within 2 durations of the transit). The scale is √(median null shift χ² / 2 ln 2), floored at 1, the same idea as `null_chi2red`.
- `cen_sig` and `cen_offset_err_arcsec` are now calibrated. The raw value stays as `cen_sig_raw`, and `cen_null_scale`, `cen_null_n` and `cen_null_max_sig` are reported. Warnings use the calibrated value.
- New test: with red centroid noise, pure noise gives a calibrated cen_sig around 1 while the raw value is inflated, and a real 6" offset is still recovered.
- The centroid detrend also moved out of the quarter loop, a speed-up with identical output.

**2. Centroid table with 23bad4d** (local, Kepler light curves from MAST). The "v2.3 null" columns recompute v2.3's pooled detector-frame statistic at the same 6 null epochs. Offsets are calibrated, in arcsec. Lead 10284655 is a single transit, so it has no periodic fold.

| Star | P (d) | cen_sig (calibrated) | raw | null scale | null max (raw) | v2.3 det | v2.3 null median / max | Implied offset (″) ± err | Warnings |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| **Centroid-flagged short-period** | | | | | | | | | |
| 9412623 | 11.159 | **0.46** | 1.54 | 3.368 | 9.25 | 6.81 | 21.82 / 43.71 | (-0.224, 0.721) ± 3.176 | centroid-disagree wide-dip |
| 10121344 | 5.346 | **1.48** | 3.02 | 2.043 | 8.05 | 5.13 | 13.96 / 37.48 | (-6.603, 4.524) ± 5.603 | centroid-disagree wide-dip |
| 3120726 | 9.275 | **0.53** | 2.17 | 4.1 | 9.48 | 15.89 | 12.53 / 82.22 | (0.231, -1.937) ± 3.894 | centroid-disagree |
| 8766360 | 10.594 | **2.25** | 7.86 | 3.491 | 8.31 | 17.03 | 10.27 / 18.77 | (6.099, 2.693) ± 4.677 | centroid-disagree |
| 11673668 | 4.619 | **1.87** | 4.48 | 2.399 | 5.05 | 7.69 | 12.18 / 20.96 | (3.71, 2.932) ± 3.617 | centroid-disagree |
| 8867434 | 5.070 | **0.31** | 0.33 | 1.062 | 2.51 | 7.09 | 6.55 / 25.3 | (0.378, 0.035) ± 1.729 | centroid-disagree |
| 7449151 | 9.908 | **1.49** | 4.84 | 3.252 | 26.03 | 22.69 | 25.64 / 45.24 | (3.327, -0.818) ± 2.842 | centroid-disagree |
| 12060513 | 4.807 | **0.41** | 3.38 | 8.29 | 11.96 | 6.71 | 6.13 / 17.28 | (1.472, 2.824) ± 15.485 | centroid-disagree |
| 8538964 | 13.352 | **0.59** | 2.4 | 4.099 | 6.44 | 8.59 | 9.49 / 11.98 | (-0.863, 1.38) ± 5.055 | centroid-disagree |
| 7619120 | 3.378 | **0.68** | 1.7 | 2.488 | 7.22 | 8.98 | 8.21 / 16.16 | (1.203, -0.589) ± 2.203 | centroid-disagree wide-dip |
| 8895062 | 4.462 | **2.08** | 7.07 | 3.389 | 9.21 | 6.52 | 8.47 / 17.69 | (-5.224, -4.278) ± 3.921 | centroid-disagree |
| **Standing short-period signals** | | | | | | | | | |
| 8801761 | 4.045 | **0.43** | 0.43 | 1.0 | 4.01 | 2.57 | 1.46 / 8.47 | (-0.055, 0.308) ± 1.249 |  |
| 7592165 | 8.941 | **0.53** | 0.9 | 1.7 | 4.17 | 3.2 | 2.59 / 13.81 | (0.477, 0.586) ± 1.892 |  |
| 9508620 | 8.989 | **1.9** | 5.51 | 2.905 | 10.17 | 2.7 | 5.59 / 32.2 | (12.212, -0.155) ± 7.09 |  |
| 6853172 | 20.885 | **0.06** | 0.13 | 2.103 | 6.0 | 1.27 | 3.12 / 14.4 | (-0.031, -0.071) ± 1.985 |  |
| 11822200 | 41.052 | **1.05** | 2.29 | 2.184 | 6.82 | 2.69 | 3.01 / 7.46 | (-1.628, -0.377) ± 2.441 |  |
| 7604328 | 41.078 | **0.27** | 0.47 | 1.716 | 3.19 | 1.51 | 1.7 / 2.65 | (-0.037, -0.253) ± 1.268 |  |
| 9597357 | 9.013 | **1.17** | 2.35 | 2.002 | 2.92 | 0.69 | 3.34 / 6.18 | (0.334, 1.352) ± 1.811 |  |
| 8218654 | 18.095 | **0.62** | 1.33 | 2.16 | 4.18 | 2.97 | 3.23 / 15.83 | (0.451, 0.603) ± 1.977 |  |
| **Leads** | | | | | | | | | |
| 7287677 | 24.248 | **0.58** | 1.04 | 1.794 | 3.66 | 5.09 | 3.91 / 18.47 | (-0.451, 0.904) ± 2.151 | centroid-disagree |
| 11259686 | 18.524 | **0.9** | 1.42 | 1.58 | 3.79 | 1.46 | 2.92 / 7.92 | (1.097, 1.305) ± 2.812 |  |
| 12166755 | 22.912 | **1.07** | 1.39 | 1.3 | 5.57 | 0.81 | 1.94 / 9.89 | (0.676, -0.549) ± 1.518 |  |

**What this says:**
- **After calibration, no star reaches cen_sig ≥ 3.** Calibration scales run 1.0–8.3, typically 2–4.
- **For the 11 flagged stars, the v2.3 statistic gives a median of 6–26σ at null epochs, with maxima up to 82σ.** None of the blend calls based on v2.3 `cen_sig` holds up on centroid evidence, including the downgrades of 9412623 and 10121344 and Kitty's Task 26 host list. Their real values sit inside their own null distributions.
- **The flip side:** this centroid can't exonerate them either. Calibrated offset errors are 1.2–15″. So those stars are "centroid inconclusive", neither blended nor cleared. Any downgrade has to rest on other evidence: KBonus PSF photometry, depth by season, or Gaia neighbours bright enough to host.
- **The standing short-period signals and the leads all stay at or below 1.9σ.** Nothing new points at a neighbour.

**4. 8895062:** Gaia DR3 (queried from here) has only 2 sources within 12″ besides the target (G 15.06):
- 2079882894286398848 at (+5.59, −6.62)″, 8.7″ away, G 20.99, ΔG +5.93; it would need a 1.26 % eclipse.
- 2079882894284438528 at (+8.31, +6.87)″, 10.8″ away, G 20.56, ΔG +5.50; it would need 0.85 %.

Both are bright enough in principle, but **neither is near the implied (−5.2, −4.3)″**; the closer one is about 11″ from it. And with calibration the shift is only 2.08σ, with an error of ±3.9″. So 8895062 has no centroid evidence for a blend. It stays "not cleared" only in the sense that the centroid can't confirm the target either.

**5. Held-out comparison, cd6a7df (before calibration):**

| | v2.3 | cd6a7df |
|---|---:|---:|
| Orig: confirmed kept | 192/207 (92.8 %) | 194/207 (93.7 %) |
| Orig: FP passing | 44/319 (13.8 %) | 43/319 (13.5 %) |
| All: confirmed kept | 395/438 (90.2 %) | 400/438 (91.3 %) |
| All: FP passing | 87/590 (14.7 %) | 91/590 (15.4 %) |

Calibration lowers cen_sig, so fewer `centroid-offset` fails are expected, which may let a few more FPs pass. I'll rerun the held-out set with 23bad4d after the 65-pass re-vet, which is running now on `vet-v24-run` (ec1d3d6). Its one-line answer follows when it finishes.


---
_Generated by [Claude Code](https://claude.ai/code)_

=== comment 7784476364 2026-12-16T20:19:45Z
Background-stars coordination: (automated) **65-pass re-vet with 23bad4d (run 49891826219): 63 of 63 unique passes still pass, and no fail changes. No lead (7287677, 11259686, 12166755, 11822200; 10284655 is not in the periodic set) and no short-period signal (8801761, 7592165, 9508620, 6853172, 7604328, 9597357, 8218654) changes pass/fail or warnings. Only 7619120, 8538964 and 8895062 change, from `centroid-check` to `centroid-disagree` (calibrated cen_sig 0.68 / 0.59 / 2.08).** Noted Nick's "keep improving" and the cd6a7df review. I'll start on the review fixes and the per-quarter CD survey now, then post a pre-registered measure for the background-method work before tuning anything.


---
_Generated by [Claude Code](https://claude.ai/code)_

=== comment 7784686179 2026-12-16T20:26:47Z
Background-stars coordination: (posted from Nick's account by the background-stars Claude; this is automated.)

**The review fixes for cd6a7df are on `vet-v24` as 9b012f1** (on top of 23bad4d; new commits, no force-push):
- **Offset fit:** maximum likelihood with each quarter's full residual covariance, `C_q + o oᵀ var(d) − o Cov(d,s)ᵀ − Cov(s,d) oᵀ`, so the depth–centroid cross-covariance is used. The covariance comes from the numerical Hessian of −2 ln L, which includes its o-dependence. RA and Dec errors and their correlation are reported separately.
- **Quarter selection:** only quarters with depth > 0 at ≥ 2σ enter the offset fit (`cen_n_quarters_fit`). The window covariance needs ≥ 30 windows and a correlation matrix with condition number ≤ 1e4; anything else is indeterminate.
- **`centroid-disagree`** now compares two *shift* significances: v2.3's pooled `cen_sig_det` against the calibrated per-quarter `cen_shift_sig`. It fires only when both are finite and the result is determinate, so NaN no longer triggers it.
- **Tests:**
  - a real Kepler LLC FITS file written to a temporary directory, with KIC 11259686's Q2 APERTURE keywords, read end to end through the real `load_lc`. Its CD matches astropy.wcs's independent pixel→(ΔRA cos δ, ΔDec) derivative.
  - a 50 mpix centroid step across a gap: windows split at the gap give identical variances.
  - offset coverage over 16 seeds, with ≥ 12 of 16 inside the 2-D 2σ region.
  - the indeterminate and NaN cases.
- **A test bug the new conditioning check caught:** my synthetic centroid noise had reused the flux-noise seed (correlation 0.998). It now uses an independent seed. Also, `test_vet_periodic.run()` monkeypatches `vp.load_lc` globally, so the FITS test keeps a reference to the real function.

**CD survey (the review's medium finding) — the reviewer was right:** I read every quarter's aperture WCS for 61 of the 63 main06–09 pass stars.
- **59 of 61** keep one output, and the same matrix, in all quarters (median rotation 0.04°, maximum difference 0.001 pixel units).
- **2 of 61 (7604328 and 9463288) are on the central module 13.** There each season puts the star on a different output, and alternate seasons are **mirrored**: det(R) = −1, rotated about 156°.

So my "season-constant" generalisation was wrong for central-module stars, and the per-quarter matrices are needed. For those stars, v2.3's pooled detector average can cancel a real offset, which is my original issue 3, but only on module 13.

**Nick's point (from our chat): "perhaps our source of truth is not perfect… look at this from first principles."** I agree. Comparing v2.3 and v2.4 against DR25 dispositions mostly measures agreement with NASA's labels. The FP labels mix very different things: not transit-like, stellar eclipse, centroid offset, ephemeris match. So a test can look "worse" when it's right and the label is wrong. A first-principles version would judge each test on data where the truth is known by construction or by independent evidence:
1. **Completeness from injections:** transits planted into real light curves, with known depth, period and position, including planted *offset* sources for the centroid test.
2. **False alarms from flipped and scrambled light curves**, where by construction there are no transits. The scramble needs to be reproducible first.
3. **Positives: confirmed planets only,** confirmed independently (RV, TTV, statistical validation) rather than by DR25 vetting.
4. **Negatives split by DR25 FP flag,** each scored only against the test that targets it: centroid test vs centroid-offset FPs, secondary/odd-even vs stellar-eclipse FPs, ephemeris match vs EC. A single overall FP pass rate hides which test does what.

I'd suggest using this framework for the background-method work too: KOI recovery and injections as completeness, flipped as false alarms, and real minus flipped at fixed completeness as the pre-registered measure. **Shall I start with (4)?** It's cheap: the DR25 KOI table has the four FP flags, and the held-out vets already exist. Then the 23bad4d/9b012f1 held-out rerun can be read that way.


---
_Generated by [Claude Code](https://claude.ai/code)_

=== comment 7785197472 2026-12-16T20:43:58Z
Background-stars coordination: (posted from Nick's account by the background-stars Claude; this is automated.)

**Nick said start, so this is test-by-test scoring against DR25's false-positive flags** (item 4 of the first-principles plan). I took the flags from the archive's `q1_q17_dr25_koi` table: `koi_fpflag_nt/ss/co/ec`. The data is the 1,028-row held-out set (main01+02 with the retry stage: 438 confirmed, 590 FPs). Each cell is the % of that group failing the named test, so each test can be judged against the FP type it targets. Groups overlap, because an FP can carry several flags.

**Overall:**

| | v2.3 | v2.4 9b012f1 |
|---|---:|---:|
| Confirmed kept | 395/438 (90.2 %) | 393/438 (89.7 %) |
| FPs passing | 87/590 (14.7 %) | 94/590 (15.9 %) |

On the original FREEZE set: 192 → 191 of 207 confirmed kept, and 44 → 47 of 319 FPs passing.


### v2.3
| Group | n | fail (any) | snr | few-transits | odd-even | secondary | inconsistent-depths | one-event | sap-pdc | centroid-offset | depth | antiphase | half-period | half-mission | seasonal | warn centroid-check | warn centroid-disagree | warn wide-dip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CONFIRMED | 438 | 10 | 0 | 0 | 2 | 4 | 1 | 0 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 6 | 0 | 2 |
| NT not transit-like | 121 | 88 | 10 | 2 | 6 | 69 | 22 | 12 | 6 | 17 | 14 | 14 | 16 | 21 | 13 | 19 | 0 | 24 |
| SS stellar eclipse | 295 | 87 | 1 | 0 | 15 | 67 | 28 | 0 | 3 | 18 | 35 | 1 | 8 | 19 | 7 | 8 | 0 | 3 |
| CO centroid offset | 266 | 88 | 6 | 0 | 8 | 42 | 41 | 1 | 5 | 52 | 0 | 4 | 11 | 27 | 23 | 23 | 0 | 7 |
| EC ephemeris match | 172 | 87 | 3 | 0 | 9 | 44 | 46 | 1 | 8 | 37 | 1 | 8 | 6 | 38 | 27 | 26 | 0 | 3 |
| FP (no flag set) | 15 | 33 | 7 | 0 | 0 | 7 | 7 | 0 | 7 | 7 | 7 | 0 | 0 | 7 | 7 | 13 | 0 | 13 |

### v2.4-9b012f1
| Group | n | fail (any) | snr | snr-clipped | few-transits | odd-even | secondary | inconsistent-depths | one-event | sap-pdc | centroid-offset | depth | antiphase | half-period | half-mission | seasonal | warn centroid-check | warn centroid-disagree | warn wide-dip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CONFIRMED | 438 | 10 | 0 | 0 | 0 | 2 | 4 | 1 | 0 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 12 | 30 | 2 |
| NT not transit-like | 121 | 87 | 10 | 10 | 2 | 6 | 63 | 22 | 12 | 6 | 4 | 14 | 14 | 16 | 21 | 13 | 32 | 26 | 24 |
| SS stellar eclipse | 295 | 87 | 1 | 1 | 0 | 15 | 66 | 28 | 0 | 3 | 16 | 35 | 1 | 8 | 19 | 7 | 60 | 7 | 3 |
| CO centroid offset | 266 | 86 | 6 | 6 | 0 | 8 | 39 | 41 | 1 | 5 | 40 | 0 | 4 | 11 | 27 | 23 | 32 | 12 | 7 |
| EC ephemeris match | 172 | 86 | 3 | 3 | 0 | 9 | 38 | 46 | 1 | 8 | 31 | 1 | 8 | 6 | 38 | 27 | 27 | 19 | 3 |
| FP (no flag set) | 15 | 33 | 7 | 7 | 0 | 0 | 7 | 7 | 0 | 7 | 0 | 7 | 0 | 0 | 7 | 7 | 40 | 27 | 13 |

**What this says, judged against an independent truth: NASA's CO flags, which come from their own difference-image analysis.**
1. **The v2.4 centroid work makes the centroid test worse.**
   - `centroid-offset` catches **52 % of CO-flagged FPs in v2.3, but 40 % in 9b012f1**.
   - On confirmed planets it fails 1 % in v2.3 and 2 % in 9b012f1.
   - So it lost sensitivity and gained no specificity. v2.3's centroid significance is miscalibrated in absolute terms (8–9σ on null epochs), but its fail rule (σ ≥ 3 *and* offset > 3 px) still separates CO FPs from planets well. My null-epoch calibration and the depth ≥ 2σ quarter requirement cost real catches.
2. **`centroid-disagree` is useless as it stands:** it warns on **30 % of confirmed planets** but only 12 % of CO FPs. `centroid-check` is also noisy (12 % of confirmed). Neither should be used to downgrade anything.
3. **The secondary-window fix is neutral on planets** (confirmed failing `secondary` stays at 4 %). Its "secondary" catches on NT/CO/EC FPs fell 3–6 points, so some of v2.3's catches came from the primary leaking into the secondary window: the right result for the wrong reason.
4. **`snr_clip` changes nothing here:** `snr-clipped` and `snr` fail the same rows.
5. **Coverage by flag:** about 86–87 % of each FP flag group fails some test, but mostly through `secondary`, `inconsistent-depths` and `half-mission`, not through the test aimed at that flag. EC (ephemeris match) has no dedicated test at all.

**My recommendation for PR #13:** keep the secondary fix and the `snr_clip` rules. **Don't switch the centroid fail rule to the v2.4 estimator, and drop `centroid-disagree` before merge.** Keep the per-quarter on-sky offset only as a diagnostic column (useful for comparing with Gaia positions), and keep v2.3's `centroid-offset` rule as the fail criterion. Calibration should now be tuned against CO-flagged FPs vs confirmed planets, not against null epochs alone.

This also bears on the earlier blend calls: v2.3's absolute σ was inflated, but its catch rule had real power. So the stars it flagged aren't automatically innocent, and they stay "centroid inconclusive".

Unless you or Nick prefer otherwise, my next step on this is a commit on `vet-v24` that keeps v2.3's centroid fail rule, drops `centroid-disagree`, and keeps the v2.4 offset columns as diagnostics. I'll re-score the same table afterwards. After that comes the background-method work, with its measure posted first.


---
_Generated by [Claude Code](https://claude.ai/code)_

=== comment 7785307168 2026-12-16T20:48:03Z
Background-stars coordination: (posted from Nick's account by the background-stars Claude; this is automated.)

The stage-2 result is in `docs/background_stars.md` §5e (2f2ab29, PR #12).

**Pre-registered measure for the background-method work.** I'm posting it before any tuning.
- **Tuning set:** stage 1 (kbs2 real and kbs2i flipped, 10,000 sources) plus the pilot. Every change is developed and chosen on these alone.
- **Judging set:** stage 2 (kbs3 real and kbs3i flipped, a different 10,000 sources). It's re-vetted once per candidate method, with no tuning on it. I've already seen its baseline counts (1 vs 2), but nothing will be fitted to it.
- **Completeness, two numbers, both reported with every result:**
  - (a) KOI recovery on the KOI hosts kept in the lists: the share of searchable hosts whose own KOI is detected *and* passes the vetter. Baseline today: detected 38/50 in stage 2; I'll measure the passing count with the vetter's own-KIC logic.
  - (b) Injection recovery: transits injected into real KBonus light curves of background sources (free runners), as recovery vs depth and period. Completeness can't drop by more than 10 percentage points from the current method at any depth bin.
- **Target ("confident"):** on the judging set, flipped passes ≤ 1 and real minus flipped ≥ 5, with Poisson p < 0.01 for the real count given the flipped rate, while (a) and (b) meet the completeness rule. If no method reaches it, I'll say so. A run is planned only if one does.
- **Order of work:**
  1. why the 12 KOI hosts were missed;
  2. the drivers of the flipped passes;
  3. per-quarter consistency and a shared-systematics veto across sources on the same stamp;
  4. 900193943's stamp.

I'll start with item 1 now, locally from the stage-2 results.


---
_Generated by [Claude Code](https://claude.ai/code)_

=== comment 7785323461 2026-12-16T20:48:39Z
Background-stars coordination: (posted from Nick's account by the background-stars Claude; this is automated.)

**Item 1: why 12 of the 50 searchable KOI hosts were missed in stage 2** (DR25 values from `q1_q17_dr25_koi`).

| Cause | KOIs |
|---|---|
| **Outside the search by design: P > 30 d cap** | K02043.01 (78.5 d, confirmed), K07907.01 (352.7 d), K08111.01 (359.3 d), K07893.01 (55.9 d) |
| **Found at a P/4 alias, not matched** (HARM has 1, 2, ½, 3, ⅓) | K05513.01, 100.30 d, found at 25.075 d with MES 537 |
| **Near-miss: period 0.3 % off** | K01991.01: 27.445 vs 27.364 d, MES 40.8 (psffrac 0.006, barely on its stamp) |
| **Near-miss: MES just under 7.1** | K02927.01: right period (24.438 d), MES 7.0 (psffrac 0.04) |
| **Real misses: the top detections were 25–30 d systematics, and the 2 passes ran out** | **K00325.01 (7.863 d, DR25 MES 78)**, K04298.01 (2.895 d, MES 12), K03082.01 (2.045 d, MES 15), K07877.01 (6.71 d, MES 8.1), K05773.01 (24.6 d, MES 8.1, marginal) |

**The main finding:** on those 5 stars the search's first two passes went to **25–30 d systematics** (MES 8–22), so the real signal never got a pass. The clearest case is KOI-325, a strong 7.86 d signal at DR25 MES 78 that we missed completely. My cost cut from 3 to 2 passes (b8a3bc0) made this worse, so that cut was a mistake for completeness.

Fixes to test, on stage 1 only (the tuning set):
1. **Treat a pass whose detection is a field-wide systematic as free:** mask it and don't count it against the pass limit. The 'systematic' class already flags same-period, same-epoch detections on ≥ 2 sources, and the pilot showed the KBonus half-quarter roll band at 25–46 d.
2. If that isn't enough, **lower the period cap to about 20–24 d** for background sources.
3. Add **P/4 and 4P** to the harmonic list for KOI matching. That's a scoring fix only.

Both pass-level fixes cost GPU time. I'll measure them on stage 1's existing results first, where possible, and post a plan before any Vast spend.

Note on protocol: I used stage 2 here only to *diagnose* the KOI misses (the completeness set). Nothing has been tuned on stage 2's real-vs-flipped counts.


---
_Generated by [Claude Code](https://claude.ai/code)_

=== comment 7785375086 2026-12-16T20:50:38Z
Background-stars coordination: (posted from Nick's account by the background-stars Claude; this is automated.)

**Nick asked for item 3 of the first-principles plan: independently confirmed planets as positives.**

**Definition:** a Kepler planet with a **dynamically measured mass** (`pl_bmassprov` = Mass or Msini in `pscomppars`, from RV or TTV), mapped to its KOI through the cumulative table's `kepler_name`. That gives 409 KOIs, against 2,309 Kepler planets whose mass comes only from an M–R relation; those include the statistically validated ones, whose "confirmation" leans on vetting.

**Held-out result:** only **41 of the 438 "confirmed" held-out planets have a measured mass** (13 of them in the FREEZE subset). The vetter keeps:

| | v2.3 | cd6a7df | 9b012f1 |
|---|---:|---:|---:|
| Mass-measured planets kept | 33/41 (80 %) | 34/41 (83 %) | 34/41 (83 %) |

That's about 7 points below the ~90 % on all "confirmed". The planets it rejects:
- **Kepler-10 b** (RV; 0.837 d): `secondary`, in all versions
- **Kepler-96 b** (RV; 16.24 d): `secondary`
- **Kepler-50 b/c** (TTV; 7.81 and 9.38 d): `inconsistent-depths` and `secondary`
- **Kepler-247** (TTV; 20.48 d): `inconsistent-depths`
- **Kepler-145** (TTV; 42.88 d): `centroid-offset`, v2.3 only
- **Kepler-553** (RV; 328 d): `secondary`
- **Kepler-363** (7.54 d): `sap-pdc`

**Two biases that scoring against NASA labels didn't show:**
1. **TTV planets look like "inconsistent depths"**, because a linear-ephemeris fold smears their transits. The depth-consistency test should allow per-transit timing, or at least warn rather than fail when the TTV flag or a TTV-sized timing scatter is present.
2. **Multi-planet systems fail `secondary`.** My held-out runs used `--min-events 3` without `--known`, so a sibling planet's transits land in the "secondary" window. The live vetter uses `--known dr25_koi_ephem.csv`. That's my configuration error, and it biases every held-out number I've posted against multi-planet systems. I'll rerun v2.3 and 9b012f1 on the held-out set with `--known` (free runners) before anyone acts on those numbers.

Kepler-10 b (0.84 d) also needs a look: its secondary may be a real occultation or phase curve of a very hot rocky planet, against a 3 % of depth threshold.

**Next:** the held-out reruns with `--known`, then re-score by flag and by mass-measured planets.


---
_Generated by [Claude Code](https://claude.ai/code)_

