# Public radial-velocity check of the top signals of interest (Dec 16, 2026)

Sources searched (via GitHub Actions on this branch): Gaia DR3 (RVs, parallaxes, radii), APOGEE DR17 (VizieR III/286),
Keck KOA (HIRES, KPF, NIRC2), ESO archive, DACE, NEID, LAMOST, CKS, KGPS (Weiss 2024), Furlan 2017, Berger 2020, ExoFOP.
Results folders: results/rv/49808902663, 49810624007, 49811735542, 49813906597 and the pass-4 run.

| Star | Signal | Public RV data | Limit at the signal's period | Expected wobble if real |
|---|---|---|---|---|
| KIC 7287677 | 24.25 d, ~1.0 Re | APOGEE, 23 good visits over 263 d (rms 0.22 km/s) | 3σ K < 0.23 km/s at 24.25 d (Msini < ~3 MJ); < ~0.29 km/s at 18.37 d | ~0.3 m/s |
| KIC 8056914 | 495.5 d | Gaia DR3 (12 epochs, scatter ~5.8 km/s), 1 APOGEE visit | only rules out a companion above ~0.4-0.5 Msun | ~0.4 m/s |
| KIC 10284655 | single 15 h transit | none | none | ~0.7 m/s |
| KIC 4356441 | 472.6 d | none | none | ~0.6 m/s |
| KIC 11822200 | 41.05 d | none | none | ~0.6 m/s |

Notes
- KIC 7287677: a brown dwarf (K ~0.96 km/s) or a star on a 24.25 d or 18.37 d orbit around this star is ruled out. RVs cannot test a blend with a background star. Keck NIRC2 AO images exist (2015, 2016); Furlan 2017 lists no companion.
- KIC 8056914: NASA's DR25 radius (2.25 Rsun) is wrong. APOGEE logg 4.56, Berger 2020 R = 0.785 Rsun, Gaia parallax 5.23 mas (191 pc): a K dwarf. The signal would be ~1.8 Re, not ~5 Re, and a 6 h duration fits (impact parameter ~0.87). Gaia also shows a fainter star (G 16.9) within 2" with the same parallax (5.10 mas): a likely bound companion, so the signal could be on either star. RUWE 1.54.
- KIC 10284655: Berger 2020 R = 1.33 Rsun (slightly evolved), so the single transit is ~4.9 Re, not ~3.6 Re.
- No Keck HIRES/KPF, ESO or DACE spectra for any of the five (Kepler-10 control returned 101 HIRES rows, so the zeros are real). NEID and LAMOST queries returned nothing even for the control, so those two are not confirmed empty.
- All expected planet wobbles are well below what any archive reaches for Kp 13-16 stars.
