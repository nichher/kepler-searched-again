# Candidate log

## Update 2026-12-16 16:30 UTC (false-alarm test; details in FREEZE.md, 16:30 entry)
- The same search and vetter run on 17,856 stars with inverted or season-scrambled light curves (noise only)
  passed 6 signals, none under 50 days. Scaled to main06–09 (69,938 stars), under 50 d at most 11.6 false passes
  are expected (95%) against 27 new real ones; over 50 d about 20 are expected against 19 real ones.
- Kept (under 50 d, where noise gave nothing): KIC 7287677 24.25 d, KIC 11259686 18.52 d, KIC 12166755 22.91 d,
  KIC 11822200 41.05 d. This test does not make them planets; the checks listed below still apply.
- Downgraded to "consistent with noise" (over 50 d): KIC 8056914 and KIC 4356441.
- Single transits (KIC 10284655, 5868059) are outside this test.

## Update 2026-12-16 14:10 UTC (main06–09 complete; details in FREEZE.md, 13:20 and 14:00 entries)
- KIC 7287677: NASA's K04815.01 on this star is a DR25 and cumulative CANDIDATE (score 0.848, no false-positive
  flags, 1.12 Earth radii). The new 24.2479 d signal is not an alias of it (period ratio 1.3198, 1.0% from 4:3).
  Its second-pass MES is 7.75, just above the 7.1 threshold: the most likely reason DR25 has no second TCE.
  Only 3 of its 61 predicted transits fall within 2.5 h of a K04815.01 transit. TESS cannot see a signal this
  shallow (TESS-silent).
- KIC 7031027 (250.9 d, 1,019 ppm) is dropped: the host is a red giant (DR25 logg 1.36, 46.9 Rsun), so the
  signal would need a star-sized companion.
- KIC 8056914: the host is a subgiant (2.25 Rsun, logg 3.69), about 5 Earth radii if real. TESS-silent.
- TESS cross-check of the 48 new main06–09 vet passes: 46 TESS-silent (all the top signals); KIC 9291618
  (1.906 d) is contradicted by TESS (expected SNR 10.3, nothing at the predicted phase); KIC 7258889 (44.84 d,
  3.5% deep) is unclear, most likely an eclipsing binary with a drifted ephemeris.
- Still to come: the false-alarm runs (inverted and season-scrambled light curves on 10,000 random stars) and the
  survey-wide threshold they give; every line above is rechecked against it.

## Current status (2026-12-15 15:10 UTC, after two outside reviews; details in the dated entries below)
None of these is a planet candidate yet. Each line says what would change that.
- KIC 7287677 (host of KOI K04815.01, 18.372 d), new signal at 24.2479 d, 130 ppm, 4.5 h (17:06 UTC): the best
  new signal of the v2.2 re-vet. Every transit-to-transit check passes (depths consistent, max share 0.08,
  odd/even 1.0 sigma); stacked difference image depth 136 +- 21 ppm (6.6 sigma) on the target (centroid 0.46",
  PSF 1.1", both under 2.5 sigma); 40 random epochs give at most SNR 2.2; Gaia DR3 shows no star within 12"
  (next one G=18.7 at 12.4"), target RUWE 1.05. DR25 star 0.83 Rsun, 0.91 Msun gives a 4.5 h expected
  duration, matching the fit, and a radius of about 1.1 Earth radii. Period ratio with K04815.01 is 1.320,
  near 4:3. Not in DR24/DR25 TCE or KOI lists. To do: transit fit, transit timing for both signals, check
  for any published second signal on this star.
- KIC 11259686 (Kepler-512), 18.524 d, 88 ppm, 1.5 h: signal of interest, likely a blended eclipsing binary
  on the G=18.6 star 1.68 arcsec away; needs resolved photometry of that star. The free Kepler tests cannot
  decide (15:10 UTC, candidates/k512/): the neighbour's share of the aperture light changes only 0.86-0.98
  between seasons, so season depths (76/105/82/127 ppm) fit a constant and a blend equally; the two-source
  fit of the difference image favours the target at the fitted PSF width (likelihood ratio ~1,500) but flips
  to the neighbour with a 1.6x wider PSF, so it measures the PSF model, not the source. Kepler-512 b's
  transit times wander by about 30 min, far inside the 5.8 h mask. Ephemeris P 18.52379 +- 0.00012 d,
  mid-time MJD 55684.502 +- 0.08 h; a 2027 transit is predicted to +-0.9 h (1 sigma). If the neighbour is
  the source it dims by about 2.2%, which a seeing-limited 2-4 m telescope can see in a timed observation.
  Gaia DR4: the neighbour is only flagged possibly variable (no EB or transit solution), RUWE 1.43; no decision.
- KIC 12166755, 22.912 d, ~380 ppm: weak; more likely the star than a planet. The GP rotation period (22.93 d)
  matches the signal period to 0.1%, the host is a 0.26 arcsec Gaia pair (RUWE 3.79), and the 40,000 random
  trials do not count the search that found it. Test: a fit with the rotation period held away from 22.9 d,
  and Gaia DR4 radial velocities for both stars.
- KIC 10284655, single transit at MJD 55990.74, ~1,150 ppm, ~15 h: probably real. To check: other stars on the
  same CCD channel at MJD 55990.7 (it falls 79.5 h after a data download), and Gaia stellar parameters
  (5549 K, 1.22 Rsun) in place of the KIC values for the period limits; the 15 h duration is the edge of the
  DR25 duration grid.
- KIC 5868059: one clean event (Q16, MJD ~56366.9) on the target; a single transit, not a 695.6 d period.

Single/double-transit search (priority 3) on the p10ks run (4,849 searched stars of the 10k pilot):
`tools/analysis/single_events.py` (glitch-masked with `shared_glitches.py`, DR25 TCE/KOI transits removed)
-> 529 single / 38 double events -> 409 isolated singles -> top 80 singles and 25 doubles looked at with
`tools/analysis/vet_events.py`.

## Recovered (validation): all three of the top-ranked events are published long-period candidates
| KIC | Ours | Published |
|---|---|---|
| 6191521 (Kepler-700 c, KOI-847 c) | 2 transits, MJD 55215.40 and 56321.72, P = 1106.32 d, ~3,800 ppm, ~15 h | P = 1106.343 d (Uehara+2016, ApJ 822, 2); P = 1106.238 d, t0 = 382.951 BKJD, 9.6 R_earth (Kawahara & Masuda 2019, Table 3) |
| 9662267 | 2 transits, MJD 55314.38 and 55780.58, P = 466.19 d, ~1,230 ppm, ~9 h | P = 466.192 d, t0 = 481.886 BKJD, ~4.4 R_earth (Kawahara & Masuda 2019, Table 3, clean sample) |
| 6342758 | 1 transit, MJD 55386.39, 8,340 ppm, ~6 h; our coverage test allows only P >= 272.6 d | t0 = 553.896 BKJD, P ~ 1.4 (+0.7/-0.3) x 10^3 d, 12 R_earth, b = 0.96 (Kawahara & Masuda 2019, Table 5: flagged, grazing or too large) |

Kawahara & Masuda 2019 = "Transiting Planets near the Snow Line from Kepler. I. Catalog", AJ 157, 218
(arXiv:1904.04980): 67 candidates with P >~ 2 yr. Times agree with ours to < 0.01 d.
None of these is new; they validate the single/double finder end to end (timing, depth, period).
To find new ones: cross-match every candidate against Kawahara & Masuda 2019, Uehara+2016,
Foreman-Mackey+2016, Wang+2015 (Planet Hunters) and Herman+2019 before looking further.

## Rejected (patterns to filter automatically)
- 2-cadence dips with a quality-flagged cadence (cosmic ray / momentum dump): KIC 4551822, 9653189, 10679824.
- Whitening ringing of a very deep known eclipse days away (KIC 8056313): known-signal window now widened for MES > 30.
- Events at a data-gap edge (KIC 11651634): use the edge flag (new kr_search) or vet_events gap_near.

## Self-lensing search (flipped light curves), p10ki2: 4,349 searched stars
- 2,252 stars (52%) have a periodic brightening detection; 409 robust (>= 3 events, MES without the
  largest >= 7.1); NASA's DR25 inverted run has TCEs on 231 of these stars (5.3%, its vetoes remove most);
  157 overlap, 105 at the same period (or 2x, 1/2x, 3x, 1/3x).
- Kept P > 10 d with consistent events (MES w/o largest >= half the MES): 184; no event in a shared
  glitch interval (normal + flipped glitch lists): 53; no event time shared with another candidate: 26.
- Top 6 by eye (plots/selflensing_top6_p10ki2.png): one detached EB (9851142, events are the ringing next
  to deep eclipses), three repeated stellar flares (6697041, 5094011, 4136992: fast rise, slow decay),
  two pulsating/variable stars. No self-lensing-like pulse (symmetric, flat-topped, few hours, ~0.1%).
- Needed next: a symmetry test (flares rise faster than they fade), removal of stars with known EB or
  DR25 TCE periods near the event times, and a variability veto, before looking at the rest.

### Shape test (tools/analysis/slb_shape.py, written by Kitty, reviewed and run by Claude)
On KOI-3278 + all 26 filtered candidates (candidates/slb_candidates_p10ki2.csv): KOI-3278 slb-like;
flare 9, variable 11, eb 1, unclear 3, slb-like 2 (KIC 11299616, 5788354). By eye: 11299616 has one
~1,000 ppm, ~1 h brightening with data (MJD 55256.8); its other predicted events fall in gaps or show
nothing (55605.0), so it is effectively a single short event (a small flare is as likely); 5788354 is
a variable star (the "pulses" are bumps in its wiggles). No self-lensing candidate from the first 4,349
stars. Tool improvement: require >= 2 events with data and a visible pulse in each.

## Single/double transits, round 2 (p10ks + p10kr, 8,803 stars), 2026-12-14

- p10kr machine 0's upload was truncated (checksum mismatch): 1,197 stars lost; rerun as p10kr2 (data/lists/p10kr_missing.txt).
- shared_glitches on all 8,803 stars: 88 intervals, 4.9% of the time span.
- single_events: 804 single and 42 double candidates. Published long-period planets recovered blind: Kepler-700 c (6191521), KIC 9662267, 6342758, 10683701 and, new this round, 10197310 (all Kawahara & Masuda 2019). 12 stars of the known_longperiod list were in the searched set.
- vet_events (red-noise SNR, SAP/PDC, step, wiggle): 14 singles pass; doubles: only Kepler-700 c passes both events.
- By eye (singles_round2_a.png, singles_round2_b.png), the 11 passes that are not in the published list:
  - KIC 10284655 (MJD 55990.74, ~1,170 ppm, ~15 h): clean box-shaped dip in PDC and SAP, no step. Best new single-transit candidate; needs pixel-level and Gaia checks.
  - KIC 7541738 (55481.57, ~670 ppm, 15 h) and 7694531 (56185.19, ~340 ppm, 10.5 h): marginal, on a wiggly or noisy baseline.
  - Rejected: 8694723 (flux jump and flagged cadences), 11231635 and 11968678 (level steps at a gap; one_sided=1), 9812169, 9883214 and 6294922 (stellar variability), 4570936 and 6880321 (one-cadence drops).
- Vetting lesson: one-sided events at a gap still pass the step test (Kitty's task 3 finding). Make one_sided plus a level change a veto.
- Kitty task 7 (Gaia DR3, DR25 stellar table, EB/TOI catalogues; details and links in the shared doc, 2026-12-14 21:42):
  - KIC 10284655 looks planet-like: RUWE 1.023, Rp ~3.6 Earth radii, P >= 667 d for a central transit; no DR25 TCE/KOI, not in the EB catalogue, no TOI. Remaining risk: a neighbour 8 arcsec away, ~3 mag fainter. Next: a pixel-level centroid check.
  - KIC 7541738: inconclusive (clean field, Rp ~3.6, P >= 355 d, but the event should have repeated unless b > ~0.69 or the orbit is eccentric).
  - KIC 7694531: leans blend or artefact (RUWE 1.236; needs a grazing b > ~0.87; a viable neighbour 4.6 mag fainter).
- vet_events now vetoes one-sided and gap-adjacent events, which leaves 11 round-2 single passes.
- KIC 10284655, light-curve centroid check (tools/analysis/vet_periodic.py in single-event mode, MOM_CENTR1/2,
  2026-12-14): depth 1,049 ppm, red-noise SNR 14.8, SAP/PDC 1.07, U-shaped (outer/central depth 0.67).
  In-transit centroid shift is 0.07/-0.15 milli-pixel (1.9 sigma), implying the dimming source lies
  0.15 px (~0.6 arcsec) from the target. A neighbour 8 arcsec (2 px) away would show about 13 times that
  shift, so the 8-arcsec neighbour is disfavoured. Plot: plots/KIC10284655_single_centroid.png.
  Remaining: pixel-level (TPF) difference image, a radial-velocity or high-resolution-imaging search in
  the literature, and the stellar density check (Kitty task 9).
- KIC 10284655, pixel-level difference image (tools/analysis/diff_image.py, Q12 TPF, 2026-12-15): depth 1,145 ppm,
  peak pixel SNR 14.0, difference image correlates with the star's image (r = 0.954). The difference centroid
  lies 0.11 arcsec (0.34 sigma) from the catalogue position, so the dimming is on the target; the 8-arcsec
  neighbour (2 px) is excluded. Same tool on Kepler-7 b: 6,999 ppm, r = 0.996, 0.21 arcsec.
  Plots: plots/KIC10284655_diff.png, plots/KIC5780885_diff.png.
- KIC 10284655 in TESS (tools/analysis/tess_single.py, FFI cutouts, sectors 14, 15, 40, 41, 54, 55, 74, 75, 81, 82):
  15-hour noise 806-3,412 ppm per sector, so a 1,050 ppm transit would have SNR 0.3-1.3. Injections are
  recovered 0-4% of the time. TESS cannot confirm or refute a second transit; the deepest TESS dips are
  systematics. Plot: plots/KIC10284655_tess.png.
- Periodic vetting of the pilot's 1,728 detections (run 49482772011): 1 pass, KIC 12166755 (P 22.912 d, 337 ppm,
  SNR 7.07, 47 transits, centroid offset 0.15 px). By eye it is weak; watch list only. Near-misses looked at by
  eye: 3649159 (depths 850/500/220 ppm, inconsistent), 11467509 and 4578644 (stellar variability), 2853889 and
  6953912 (1.4 and 1.8 px offsets: background sources), 365-375 d periods (annual systematics).
- Periodic vetting of the p10kr2 robust list (run 49486050665, 247 detections): 0 passes. Best near-miss
  KIC 9897089 (P 0.781 d, 602 ppm, SNR 21) has a secondary of 717 ppm at phase 0.5, deeper than the primary:
  an eclipsing binary at twice the period. The rest fail on SNR or several tests.
- KIC 12166755 follow-up (2026-12-15; P 22.91204 d, epoch MJD 54970.9076, 2.5 h, 337 ppm). It stays a candidate:
  - The signal is real in the data: vet_periodic at 40 random epochs gives SNR at most 2.7 (none reach 7.1);
    a local straight-line depth gives 331 +- 42 ppm (PDC) and 307 +- 42 ppm (SAP).
  - It is in the pixels and on the target: the stacked difference image over 43 transits in 6 CCD layouts
    (tools/analysis/diff_image_periodic.py) gives 369 +- 65 ppm (5.7 sigma, errors from resampling whole transits);
    a point-source fit puts the source 0.73 arcsec from the catalogue position (1.1 sigma, errors 0.5-1.1 arcsec;
    the systematic floor on Kepler-7 b is ~0.25-0.3 arcsec). Plot: plots/KIC12166755_pdiff.png.
    The vet plot's "centroid 5.55 sig" is not a warning: the flux-weighted centroid moves 0.15 px (0.6 arcsec)
    per unit depth, matching the pixel fit, and across all 1,713 rows of the same vetting run that statistic has a
    median of 18: its error counted the transits twice (fixed on 2026-12-15, branch vet-cen; the corrected
    value for this candidate is ~0.8 sigma). None of the 18 pilot rows that lose the centroid flag would pass.
    Looked at by eye (vet plot): a shallow box-like dip of ~350 ppm, steady across all 47 transits.
    Transit fit (scripts/analysis/fit_transit.py, batman, quadratic LD 0.55/0.15, b profiled; 50 transits,
    delta chi2 70 vs no transit): depth ~410 ppm at mid-transit, T14 ~2.4 h, Rp/R* ~0.018-0.022. Any b up to
    0.9 fits equally well; the DR25 density (2.04 g/cc) matches b ~0.85. Grazing geometries (b >= 1) are only
    mildly worse (delta chi2 2.6) but need a host density of 0.09-0.17 g/cc, i.e. an evolved star, not a
    K dwarf. Kepler-7 b with the same script: b 0, a/R* 7.9, k 0.079 (literature ~0.5, 6.6, 0.083: the
    straight-line detrending biases the shape a little). Plot: plots/KIC12166755_fit.png.
  - DOWNGRADED 2026-12-15 (rotation and look-elsewhere): the star rotates in 23.2-23.5 d (McQuillan 2014: 23.50 d,
    8,374 ppm; Santos 2019: 23.21 d; found by Kitty, task 12). scripts/analysis/rotation_check.py: depth does not
    track the local flux slope or level (p 0.6-0.9) and the signal is sharp in trial period (FWHM 0.003 d, as
    expected for a real transit), but the depth changes from year to year (Q1-4 24 +- 95, Q5-8 376 +- 99,
    Q9-12 524 +- 70, Q13-17 267 +- 82 ppm; chi2 19 for 3 dof; Kepler-7 b gives 4.4). And the light curve makes
    peaks just as strong at unrelated periods: with the same per-transit depths, P 23.397 d (next to the rotation
    period) gives white SNR 7.6 and empirical SNR 5.8 against the candidate's 7.9 and 5.3, and 22.824 d gives 7.3
    (scripts/analysis/peak_windows.py, rot_scan.py; searched only ~2 d of period). So the 22.91 d signal is not
    distinguishable from this spotted star's own noise peaks. Status: weak candidate, probably noise; a
    rotation-aware (GP) depth and null test is Kitty's task 13.
  - UPGRADED BACK 2026-12-15 10:50 UTC (spot-aware depth; weak candidate, alive): Kitty's
    tools/analysis/gp_depth.py (task 13) fits the depth with a rotation GP (MAP rotation period 22.93 d,
    3,123 ppm amplitude) in +-1.5 d windows: 384 +- 51 ppm (7.5 sigma), per year 255 +- 113, 304 +- 111,
    488 +- 94, 430 +- 97 ppm (now consistent, chi2 ~3 for 3 dof). The four noise peaks above drop to
    92-195 ppm (1.9-4.4 sigma) in the same fit (19.108, 22.824, 23.319, 30.206 d), and 40,000 random
    period/epoch trials (5-60 d, tools/analysis/gp_random_trials.py) give SNR mean 0.0, std 1.07, maximum
    4.2, none at 5. So in a model that knows about the spots, the 22.91 d signal stands well clear of this
    star's noise. Still open: P sits on the 22.9-23.5 d rotation period (a feature locked to rotation for 4
    years is unlikely, since spots live weeks to months, and a sharp 2.5 h dip is not spot-shaped), and the
    blended-EB risk below.
    The Gaia stars 13.7-19.7 arcsec away (G 18.5-20.1) are excluded by position.
  - But the "star" is two stars: Gaia DR3 resolves two sources 0.26 arcsec apart (G 16.35 and 16.10; RUWE 3.79,
    ipd_frac_multi_peak 92). Kepler cannot separate them. The transit is on one of them and is diluted about
    2x: the true depth is ~650-830 ppm. DR25 treats it as one K dwarf (Teff 4842 K, R 0.82 Rsun, rho 2.04 g/cc).
    Treating the host as one of two similar K dwarfs, Rp is roughly 2-2.5 Earth radii; the 2.5 h duration vs
    4.6 h for a central transit needs b ~0.85. Gaia list: candidates/gaia_12166755.csv.
  - Not a KOI and no DR25 TCE. Weak flags: odd/even 2.2 sigma, a 136 ppm dip at phase 0.34 (2.9 sigma).
  - Remaining risk: one star of the pair could be an eclipsing binary seen grazing and diluted. Next: literature
    and archive checks (Kitty), the shape (V or U) from a fit, and whether the pair is bound (Gaia parallaxes).

### Single transits: period limits from the real Kepler coverage (2026-12-15, Kitty task 11, tools/analysis/single_periods.py)
A period "hides" if every other predicted transit falls outside the baseline or has no quality-0 cadence within
T14/2. p_b0 = shortest circular period matching the duration at b = 0 (DR25 density).
| KIC | p_gap_min (d) | p_b0 at DR25 density -1 sigma / central / +1 sigma (d) | log-uniform share of [p_gap_min, P_vacuous] that hides |
|---|---|---|---|
| 10284655 | 434 | 282 / 602 / 728 | 7% (P_vacuous 1,027 d) |
| 7541738 | 530 | 187 / 329 / 420 | 8% (942 d) |
| 7694531 | 292 | 89 / 145 / 237 | 37% (1,221 d; only 9 quarters) |
So KIC 10284655 needs P >= 602 d at the central density (>= 434 d whatever the density), and between 602 d and
1,027 d only narrow windows hide.

### KIC 10284655: last archive checks (2026-12-15, Kitty task 10; not re-checked by Claude)
- Spacecraft: all 31 cadences in the 15 h window are quality 0; nearest momentum dump -29.5 h, monthly download
  ended 79.5 h before mid-transit (thermal settling after downloads lasts ~3 d, so the event is near the tail of it;
  PDC corrects it and the dip is a 15 h box, not a multi-day ramp). A sub-threshold Argabrightening cadence at -2 h
  is unflagged on this target and shows no spike.
- No spectrum in LAMOST-Kepler, APOGEE DR17, CKS, SDSS, DESI DR1 or Gaia RVS; Gaia DR3 binarity indicators all clean
  (RUWE 1.02, ipd_frac_multi_peak 0, no NSS solution). No high-resolution imaging (never a KOI). DR25 Teff/radius are
  photometric/isochrone values and disagree with Gaia GSP-Phot (5549 K, 1.22 Rsun).
- Verdict: nothing kills it; one moderate-resolution spectrum would be the most useful follow-up.

## Periodic vetting, s20k (2026-12-15; vet run 49521857749, 2,968 robust detections with >= 3 events)
5 passed (plots in branch collected, collected/49521857749/). NASA Exoplanet Archive check (cumulative
KOI, DR24 KOI and Q1-Q16 TCE tables, analysis run collected/analysis/20261215T111532Z):
- 3937814, 10.729 d, 197 ppm: KOI-4084.02, a known candidate (DR24/cumulative; not a DR25 TCE). Rediscovery.
- 9837828, 6.809 d, 753 ppm: KOI-4670.01, known candidate (Q1-Q16 TCE); only 3 quarters of data and a
  catalog radius of 89 Earth radii, so not a planet as listed. Rediscovery.
- 11259686, 18.524 d, 90 ppm, 1.5 h: no KOI or TCE at this period; the star hosts Kepler-512 b (34.436 d,
  found and masked in pass 1). Weak: the strongest event (transit 8, ~550 ppm, 36% of the signal) is 1.3 h
  from a Kepler-512 b transit, depths are inconsistent (chi2 p 1.7e-8) and 1.5 h is short for an 18.5 d
  orbit around a 1.36 Rsun star (grazing at best). Next: refit with b's transits masked wider.
  UPDATE 12:45 UTC (Kitty task 18, reproduced by Claude): with b's transits masked (gp_depth --mask, factor 2
  or 3) the depth is 88+-10 ppm, 9.2 sigma; 40 null shifts max 24 ppm; 10,000 random ephemerides (5-60 d)
  max SNR 3.5. gp_vet: odd/even -0.7 sigma, no secondary at phase 0.5 (2+-10 ppm), but V-shaped (trapezoid
  beats box by delta chi2 14) and T14 1.5 h vs 6.2 h central, so b = 0.97 if on this star. Per year
  119/99/47/98 ppm (Q9-12 about 2 sigma low). Pixel difference image (13 quarter groups): 99+-18 ppm on the
  target's pixels, image correlation mostly 0.6-0.9; the inverse-variance offset is dominated by one
  two-transit group and is not trustworthy. Gaia DR3: a G=18.56 source 1.68 arcsec away (5.95 mag fainter,
  no parallax), too close to separate with Kepler pixels; a 2% eclipse on it would mimic 88 ppm. Status:
  candidate (KIC 11259686, P 18.52384 d), not in any KOI/TCE list; main risk is a blended eclipsing binary.
  Needs high-resolution imaging or the faint star's colour to go further.
- 5868059, 695.6 d, 337 ppm, 12.5 h, 3 events: no KOI, TCE or Kepler planet on the star. Depths 170/435/435
  ppm and a 6.6-sigma centroid shift during transit. Pixel-level look (diff_image_periodic.py, 11:55 UTC):
  each event is in a different quarter. Q16 (418+-52 ppm) is on the target (PSF offset 1.3 arcsec, image
  correlation 0.79); Q9 (464 ppm) is a plus/minus pixel pair 3.6 arcsec away with correlation 0.02, which
  looks like a pointing jump, not a dimming; Q1 (228+-125 ppm) is too weak to place. So the 695.6 d period
  rests on one clean event: treat the Q16 dip (MJD ~56366.9) as a single-transit candidate on the target.
- 9466571, 370.5 d, 912 ppm, 3 events: no KOI or TCE; the events sit at data-gap edges with sparse
  points, depths 300/1000/1400 ppm and a 7.7-sigma centroid shift. Most likely systematics.
No new planet candidate from s20k yet; 11259686 and 5868059 stay on the follow-up list.
