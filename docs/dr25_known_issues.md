# Known DR25 limitations and what they mean for this rerun

Written 2026-12-15 (17:12 UTC). The sources are papers and NASA documents. Each item says where the limit is
documented, whether this pipeline already deals with it, and whether it points to planets that DR25 likely
missed. None of these is a bug that NASA left unfixed: the DR25 TPS paper lists only bugs that were fixed
(SOC 9.2 bias correction, decimated MAD filter). Every item below is a documented design choice or measured loss.

## Sources
- TPS DR25: Twicken et al. 2016, AJ 152, 158 (arXiv:1604.06140), https://ar5iv.labs.arxiv.org/html/1604.06140
- DR25 completeness: Christiansen et al. 2020, AJ 160, 159 (arXiv:2010.04796), https://ar5iv.arxiv.org/html/2010.04796
- DR25 catalogue: Thompson et al. 2018, ApJS 235, 38
- DR25 data release notes KSCI-19065-001, https://archive.stsci.edu/kepler/release_notes/release_notes25/KSCI-19065-001DRN25.pdf
- Multi-planet order loss: Zink et al. 2019, MNRAS 483, 4479, https://www.ipac.caltech.edu/publication/2019MNRAS.483.4479Z
- Lost planets in multis: Schmitt et al. 2017 (arXiv:1703.09229, Kepler-150 f), https://ar5iv.arxiv.org/html/1703.09229
- Robovetter false positive that was a planet: Vanderburg et al. 2020 (Kepler-1649 c), https://ar5iv.labs.arxiv.org/html/2004.06725
- Independent searches: Shallue & Vanderburg 2018 (Kepler-90 i, Kepler-80 g, search of known multi-planet stars);
  Kunimoto, Matthews & Ngo 2020 (17 new candidates, BLS at S/N > 6), https://ar5iv.labs.arxiv.org/html/2003.04397;
  arXiv:2501.03019 (small long-period planets; reliability, not detection, is the main limit)

## The list

| # | DR25 limit (source) | This pipeline | Points to missed planets? |
|---|---|---|---|
| 1 | TPS vetoes: robust statistic (6.8 sigma) rejected 43,313 detections above MES 7.1; chi2 vetoes; 4 of 8 missed "golden" KOIs failed chi2(GOF) (Twicken 2016) | Vetoes not ported; every MES >= 7.1 detection goes to our own vetter | Yes, and we already search this space |
| 2 | Time limit: work units cut to 35 h; 2,497 stars (1.3%) timed out before all 14 durations; 25 known KOIs got no TCE (Twicken 2016) | Every star needs all 14 durations for status ok | Yes. Those stars get a full search from us. The list itself is not yet in the repo |
| 3 | Multi-planet search: transits of each TCE cut out ("Swiss cheese"); later planets lose 5.5% efficiency under 200 d and 15.9% over 200 d (Zink 2019); 3-10% lost at 400-500 d (Schmitt 2017); multi-planet search stops early when DV time runs short; 10 TCEs per star cap | Same masking in the frozen run; KR_REWHITEN (rwk1, running) re-whitens after each detection | Yes: the planet-host stage (FREEZE 16:47). Kepler-90 i and Kepler-80 g came from exactly this kind of search |
| 4 | Shortest period 0.5 d (KOI 6262.01 at 0.34 d missed); durations 1.5-15 h only; sub-cadence transits fail (Twicken 2016) | Same grid in the main run; USP injections done (injB3: 254/300 below 0.5 d); long durations held until injections | Yes, small: USP and > 15 h searches are separate stages |
| 5 | Harmonic removal degrades signals shorter than about 3 d (Twicken 2016; Christiansen 2020 sees a small loss at 0-50 d) | Not found in our whitening code (to confirm) | Possibly more short-period sensitivity for us, and more false alarms from pulsating stars |
| 6 | Strict periodicity: TTV planets smear (Kepler-247 d below threshold in DV) (Twicken 2016) | Same assumption | Yes for strong-TTV systems; not handled anywhere yet |
| 7 | Excluded targets: 975 contact and semi-detached EBs; 89 short-cadence guest targets left off by mistake; Q0 and the Q16 11.3 d gap not searched (Twicken 2016) | Our star list follows DR25's; EBs not searched | Small. The 89 left-off targets could be checked against our list |
| 8 | Robovetter removes about 13% of injected planets (Christiansen 2020); real planets sit in the false-positive list: Kepler-1649 c failed "model-shift uniqueness" because the pipeline aperture ignored the star's proper motion (Vanderburg 2020) | Our vetter re-vets everything without the Robovetter | Yes, see the cross-match below |
| 9 | PDC: Q12 sensitivity dropouts left uncorrected; Q17 suppresses signals longer than about a third of a quarter; rolling-band flags (QUALITY bits 18-19) not corrected (release notes) | Quality flags stored, not used (FREEZE 15:00); our 10161309 "pass" is a step and slow recovery | No new planets; it explains false alarms. Vetter v3 could flag transits that sit on sensitivity drops |
| 10 | Long-period false alarms concentrate on a few channels (44, 58, 62) and near Kepler's 372 d orbit; reliability for small long-period planets 16-37% (Christiansen 2020; Thompson 2018; arXiv:2501.03019) | Our 367.5 d and 338 d "passes" are this | No; vetter v3 rule: period near 372 d or its multiples, and those channels, need pixel checks |
| 11 | Lower efficiency for cool dwarfs (92%), noisy stars (positive CDPP slope, 90%), faint stars (Kp > 16, 81%) and outer-ring channels (Christiansen 2020) | Same data | A little; no special action |

## Cross-match: DR25 false positives that pass our vetter v2.2
On the held-out main01+main02 stars, 42 of 312 DR25 false positives pass v2.2 (local v2.2 run on the main01+02 FP set, as in FREEZE 16:47). By
Robovetter flag: 15 stellar eclipse (deep V shapes and secondaries: a gap in our vetter, which has no
V-shape test), 9 centroid offset, 9 centroid plus ephemeris match, 7 "not transit-like" only, 2 mixed. The
7 "not transit-like" only are the Kepler-1649 c kind and worth a look:
K01628.03 (37.84 d, 192 ppm, MOD_NONUNIQ_DV, third KOI on its star), K07093.01 (97.99 d, 132 ppm, score 0.43,
MOD_NONUNIQ_ALT, the same flag as Kepler-1649 c), K02215.01 (22.04 d, 313 ppm, SNR 61, LPP_DV), and four long
periods (344, 351, 382, 509 d) with Skye, chases or inconsistent-transit flags that are more likely false alarms.
Data: collected/analysis/20261215T171135Z/dr25_koi_fp.csv (4,020 DR25 false positives with flags and scores).

## What changes
1. Planet-host stage (item 3) stays the top new search, gated on rwk1. The literature backs it.
2. Rescue check of DR25 false positives flagged only "not transit-like" (item 8), done 17:16 UTC (analysis run
   49599507560): K01628.03 and K07093.01 are already CANDIDATE in NASA's current cumulative KOI table, so not
   new; K02215.01 lasts 61 h with a 29 Earth-radius depth (a star, not a planet). Nothing new from these three.
   (That run's difference images used MJD = BKJD + 54833, half a day off; only K02215.01's 61 h transit survives
   that, so its pixel result stands and the other two are void.)
3. Vetter v3 candidates (items 9, 10, and the EB gap above): V-shape test, period near 372 d, sensitivity-drop
   steps. Tested on the confirmed and FP sets before use.
4. Get the DR25 timed-out star list (item 2); the stellar table query for TPS columns returned nothing.
