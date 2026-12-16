# Glow search full run on one Vultr CPU VM (2026-12-16)

Search: `tools/analysis/glow_search.py` (commit 31594a9, unchanged; plan `docs/glow_search_plan.md`, pilot
`docs/glow_pilot.md`) over the DR25 target list, on one rented Vultr VM at a time, from the research budget
(owner's limits: under $25 for this run, inside the account's free credit, one VM at a time, VM always destroyed).

## Machinery (branch research/glow-run)
- `data/lists/glow_all.txt`: all 200,038 DR25 target IDs in the frozen shuffled order (stage2, pilot10k, s20k,
  main01..09 concatenated, de-duplicated).
- `tools/analysis/glow_batch.py`: per star, list and download the long-cadence FITS from the public MAST S3
  mirror (6 parallel GETs, listing completeness and FITS-column checks as `vet_events.fetch`), run
  `glow_search.analyse` with the DR25 KOI transits masked (`data/known/dr25_koi_ephem.csv`), delete the files.
  Streams `candidates.csv` (glow_search columns) and `status.txt` (kic, status, n_files, CROWDSAP, CDPP6, KIC
  Teff/logg/Kp, wall s). Resumable; stops starting stars at a deadline; aborts if the first 50 stars all fail.
- `scripts/vultr_glow.sh` (runner) reuses `scripts/vultr_nasa.sh` (now sourceable, label prefix `kr-glow-`), and
  `scripts/vultr_glow_vm.sh` (VM: apt python3-numpy/astropy, clone at the pushed SHA, 1.5 workers per vCPU).
  `vultr.yml` ACTION=glow (settings refuse while any other instance is on the account, and check the free
  credit), ACTION=glowcollect. The job commits its outputs to branch pilot-results, `results/glow/<stage>/`
  (`candidates.csv.gz` split into 45 MB parts when larger: `cat part* > candidates.csv.gz`).
- `.github/workflows/vultr-reaper.yml` on main now also destroys `kr-glow-*` instances older than 6 h.
- `tools/analysis/glow_summarize.py`: merges the shards, quiet flag, failure counts, passes at z >= 100 matched
  against `data/known/all_known_signals.csv` (KOIs, Q1-Q16/DR24/DR25 TCEs, Kirk et al. 2016 EBs).

## Runs (all on voc-c-32c-64gb-500s-amd, 32 dedicated AMD EPYC-Rome vCPU, 64 GB, $0.877/h from the API, ewr)
| stage | Actions run | lines of glow_all.txt | stars done | VM hours | cost (runtime x price) | note |
|---|---|---|---|---|---|---|
| glowsmoke | 49678447924 | 1-783 | 783 | 0.78 | $0.68 | ran with 1 worker (GNU `nproc` honours OMP_NUM_THREADS=1; fixed), cancelled; VM destroyed by the job |
| glowsmoke2 | 49686225117 | 784-6,075 | 5,292 | 0.22 | $0.19 | 48 workers, 10 min of search: **31,200 stars/h** |
| (64-vCPU try) | 49688885840 | - | 0 | 0 | $0 | voc-g-64c refused at create ("maximum monthly fee limit"), nothing created |
| glow01 | 49689200974 | 6,076-151,734 | 145,659 | 4.55 | $3.99 | 270 min of search, 32,350 stars/h, stopped by the time limit |
| **total** | | **1-151,734** | **151,734 of 200,038 (75.9 %)** | 5.55 | **$4.86** | |

Account pending charges went from $7.16 (before the first glow VM; includes the NASA-path VM) to $13.85 after
glow01 ($6.69, which also covers the end of the NASA-path VM and any hourly rounding); credit left about $246.
Every VM was destroyed by its own job (each destroy step: "instances with tag kr-auto now: (none)").
Wall time from the first launch (23:54 UTC) to the end of glow01 (05:37): 5.7 h; the rest did not fit the ~6 h
window, so the run stops here.

Status of the 151,734 stars: 151,699 ok, 34 with no long-cadence files on S3, 1 with no usable data, 0 errors.
Rows: 451,054 (top 3 period families per star). Outputs: branch pilot-results, `results/glow/{glowsmoke,
glowsmoke2,glow01}/` (glow01's candidates.csv.gz in two parts).

**Resume** (48,304 stars, lines 151,735-200,038, ~1.6 h of search, ~$2): on branch vultr-run set
`ACTION=glow`, `GLOW_STAGE=glow02`, `GLOW_START=151735`, `GLOW_COUNT=48304`, `GLOW_RUN_MIN=120`,
`GLOW_MAX_USD=3` and push (vultr.conf there is left at ACTION=list with these values prepared). HAT-P-7 (KIC 10666592, line
185,150) is in that remainder.

## Results (151,734 stars; `python3 tools/analysis/glow_summarize.py <the three stage dirs> --zprod 100`)
- Quiet flag (KIC logg >= 4.0, 4,800-6,500 K, Kp <= 14.5, CROWDSAP >= 0.95, CDPP6 <= median 60.2 ppm):
  16,660 quiet stars of 33,318 dwarfs passing the other cuts.
- Stars with any row at z >= 100: 26,310. Stars with a row passing every test at z >= 30: 1,470 (0.97 %).
- **Rows passing every test at z >= 100: 336 on 323 stars** (43 quiet; 126 at a period related to a known KOI/TCE;
  45 Kirk EBs).
- Test failures (rows): one-harmonic 379,822, weak 285,449, subharmonic 269,951, incoherent 149,879,
  beaming-sign 89,656, rotation 78,209, harmonic3 75,147, mass 54,611, reflection 41,535, half-mission 25,816.
- Known checks: Kepler-76 (KIC 4570949) passes at 1.54497 d, z 814, the same as the pilot; KOI-13 (9941662)
  passes at 1.76358 d, z 2,532; KIC 3851707 (pilot's coherent non-planetary companion) passes at z 5,033.

### Top 20 passing rows at z >= 100 (by z)
Masses: ellipsoidal M sin^2 i and beaming M sin i from the KIC star (sin i = 1). The highest-z passes are
not planets: they are stellar binaries and pulsators that the cuts let through for the reasons in the notes.
| KIC | P (d) | z | A_refl / A_beam / A_ellip (ppm, +-) | M sin^2 i ellip / M sin i beam (MJ) | Teff / logg / Kp | quiet | known signal at P (or related) | notes |
|---|---|---|---|---|---|---|---|---|
| 6187893 | 0.78917 | 93703 | 719.7 / 22.5 / 6799.8 (+-21.6) | 5.4 / 6.3 | 5374 / 3.34 / 11.7 | 0 | Kirk EB @P, TCE @3P/2, TCE @P | giant/subgiant (logg 3.34); amplitude >= 100 ppm: stellar binary likely |
| 12253106 | 4.10278 | 35537 | 1.1 / 55.9 / 84.4 (+-0.5) | 25 / 79 | 7709 / 3.99 / 8.4 | 0 | TCE @1P/2, TCE @P | hot (7709 K): pulsator likely |
| 6461601 | 2.28005 | 33897 | 150.3 / -2.4 / 430.0 (+-2.5) | 49 / -1.4 | 6296 / 4.12 / 12.7 | 0 | TCE @2P, TCE @4P/3, TCE @P | amplitude >= 100 ppm: stellar binary likely |
| 7031714 | 0.81414 | 33294 | 931.2 / 15.5 / 1608.2 (+-9.8) | 0.52 / 6.4 | 4964 / 2.93 / 12.1 | 0 | TCE @P | giant/subgiant (logg 2.93); amplitude >= 100 ppm: stellar binary likely |
| 7216003 | 1.37719 | 32743 | 271.4 / 93.2 / 65.3 (+-1.6) | 8.6 / 56 | 6616 / 4.27 / 12.2 | 0 | TCE at other P | hot (6616 K): pulsator likely; amplitude >= 100 ppm: stellar binary likely |
| 8823868 | 2.76628 | 29190 | 2.5 / 48.4 / 236.4 (+-1.4) | 49 / 80 | 9974 / 4.05 / 11.4 | 0 | KOI (other P), Kirk EB (other P), TCE @P | hot (9974 K): pulsator likely; amplitude >= 100 ppm: stellar binary likely |
| 8480250 | 0.64532 | 29185 | 496.2 / 2.1 / 1164.2 (+-7.4) | 53 / 0.46 | 5157 / 4.64 / 15.6 | 0 | TCE @P | amplitude >= 100 ppm: stellar binary likely |
| 8177958 | 0.61763 | 28324 | 1749.7 / 98.2 / 323.0 (+-10.6) | 11 / 51 | 6884 / 4.29 / 12.0 | 0 | Kirk EB @1P/2 | hot (6884 K): pulsator likely; amplitude >= 100 ppm: stellar binary likely |
| 10904343 | 3.05960 | 28049 | 365.0 / 6.6 / 110.5 (+-2.3) | 26 / 5.7 | 6723 / 3.99 / 10.3 | 0 | TCE @2P, TCE @P | hot (6723 K): pulsator likely; amplitude >= 100 ppm: stellar binary likely |
| 9111849 | 0.88005 | 26762 | 311.0 / 7.6 / 107.8 (+-2.0) | 1.2 / 4.4 | 6628 / 3.83 / 13.1 | 0 | KOI (other P), TCE @P | hot (6628 K): pulsator likely; amplitude >= 100 ppm: stellar binary likely |
| 5814568 | 1.25551 | 24638 | 73.1 / 63.3 / 233.9 (+-1.6) | 17 / 36 | 6640 / 4.31 / 13.6 | 0 | none | hot (6640 K): pulsator likely; amplitude >= 100 ppm: stellar binary likely |
| 9581296 | 1.51988 | 23752 | 45.3 / 5.5 / 9.4 (+-0.3) | 1.1 / 6.6 | 9099 / 4.07 / 9.6 | 0 | none | hot (9099 K): pulsator likely |
| 9021052 | 1.22595 | 23334 | 650.9 / 23.2 / 472.4 (+-5.3) | 20 / 11 | 6124 / 4.14 / 13.1 | 0 | TCE @P | amplitude >= 100 ppm: stellar binary likely |
| 12934846 | 0.58001 | 22479 | 3067.9 / 65.1 / 284.6 (+-20.6) | 6.2 / 42 | 7276 / 4.06 / 14.0 | 0 | TCE at other P | hot (7276 K): pulsator likely; amplitude >= 100 ppm: stellar binary likely |
| 12218729 | 0.50416 | 22107 | 523.0 / 6033.3 / 203.8 (+-40.8) | nan / nan | nan / nan / 10.9 | 0 | TCE at other P | no KIC mass/radius: mass test not applied; amplitude >= 100 ppm: stellar binary likely |
| 8818095 | 1.08807 | 21899 | 184.3 / 2.7 / 10.0 (+-1.2) | 2.3 / 1.1 | 5952 / 4.35 / 13.4 | 1 | TCE @2P, TCE @P | amplitude >= 100 ppm: stellar binary likely |
| 8382207 | 1.25871 | 20253 | 225.1 / 30.5 / 1580.2 (+-11.2) | nan / nan | nan / nan / 13.7 | 0 | TCE @P | no KIC mass/radius: mass test not applied; amplitude >= 100 ppm: stellar binary likely |
| 6593286 | 1.83098 | 20119 | 100.1 / 990.2 / 667.2 (+-8.5) | nan / nan | nan / nan / 13.6 | 0 | none | no KIC mass/radius: mass test not applied; amplitude >= 100 ppm: stellar binary likely |
| 10153521 | 1.73886 | 19280 | 119.9 / 132.6 / 27.3 (+-1.3) | 13 / 48 | 5037 / 4.55 / 13.2 | 1 | none | amplitude >= 100 ppm: stellar binary likely |
| 8016222 | 5.60804 | 19112 | 8.8 / 97.8 / 26.7 (+-0.7) | 31 / 77 | 6178 / 4.25 / 11.6 | 1 | none | - |

What gets through, and should be cut in the next version of the code (not changed in this run):
1. **Missing KIC mass/radius** (8 rows): the mass and reflection tests compare against NaN and pass; such rows
   should fail, or be flagged.
2. **Evolved stars** (logg < 3.8): a large R* makes a stellar companion's ellipsoidal amplitude imply a planetary
   mass; restrict to the quiet-star cuts or use logg >= 3.8.
3. **Amplitudes of hundreds to thousands of ppm**: no planet gives an ellipsoidal or reflection amplitude above
   ~100 ppm at P > 0.5 d (KOI-13, the largest known, is ~60 ppm); add an absolute amplitude cap.
4. **Hot stars** (Teff > 6,500 K: delta Sct / gamma Dor) and known EBs (Kirk 2016).

### After those four sanity cuts (finite KIC mass, logg >= 3.8, 4,000-6,500 K, |A_ellip| and |A_refl| < 100 ppm, not a Kirk EB)
104 rows on 102 stars remain; 55 sit at the period (or a simple ratio) of a known KOI/TCE, 49 do not (20 of those on
quiet stars). Top 20 by z:
| KIC | P (d) | z | A_refl / A_beam / A_ellip (ppm, +-) | M sin^2 i ellip / M sin i beam (MJ) | Teff / logg / Kp | quiet | known signal at P (or related) | notes |
|---|---|---|---|---|---|---|---|---|
| 8016222 | 5.60804 | 19112 | 8.8 / 97.8 / 26.7 (+-0.7) | 31 / 77 | 6178 / 4.25 / 11.6 | 1 | none | - |
| 3851707 | 3.12913 | 5033 | 7.7 / 100.1 / 74.4 (+-1.8) | 42 / 76 | 6484 / 4.38 / 13.1 | 1 | none | - |
| 5120062 | 5.34935 | 3324 | 62.1 / -2.9 / 10.7 (+-1.1) | 15 / -1.9 | 6233 / 4.19 / 13.0 | 1 | none | - |
| 9418692 | 5.14504 | 1971 | 61.9 / 65.6 / 8.2 (+-2.0) | 15 / 39 | 5591 / 4.23 / 13.8 | 1 | none | - |
| 6864536 | 2.32525 | 1928 | 17.4 / 28.1 / 11.0 (+-0.8) | 3.6 / 16 | 6119 / 4.35 / 12.8 | 1 | TCE @P | - |
| 6057776 | 3.99041 | 1710 | 11.0 / 217.0 / 35.9 (+-5.3) | 72 / 71 | 4545 / 4.71 / 16.0 | 0 | none | - |
| 10226448 | 0.66066 | 1656 | 7.3 / 6.2 / 68.6 (+-1.7) | 1.8 / 2 | 5808 / 4.43 / 14.0 | 0 | TCE @P | - |
| 10029231 | 0.77065 | 1545 | 7.3 / 1.4 / 77.5 (+-2.0) | 3.4 / 0.37 | 5337 / 4.52 / 12.8 | 1 | none | - |
| 10749841 | 0.89050 | 1412 | 52.8 / 28.2 / 46.5 (+-2.0) | 3.1 / 12 | 6173 / 4.45 / 14.5 | 0 | TCE @P | - |
| 10164866 | 3.55179 | 1315 | 82.0 / 41.1 / 15.4 (+-2.6) | 7.4 / 27 | 6195 / 4.09 / 11.1 | 1 | none | - |
| 4913858 | 2.29051 | 1245 | 64.1 / 6.7 / 34.7 (+-2.1) | 21 / 3.5 | 5926 / 4.53 / 14.9 | 0 | TCE @P | - |
| 10029231 | 0.77394 | 1175 | 8.2 / 1.1 / 72.6 (+-2.1) | 3.2 / 0.29 | 5337 / 4.52 / 12.8 | 1 | none | - |
| 9291039 | 2.93624 | 920 | 40.3 / 7.1 / 12.7 (+-1.4) | 2.4 / 4.7 | 6026 / 3.96 / 12.2 | 0 | KOI (other P), KOI false positive @1P/3, TCE @1P/3 | - |
| 4570949 | 1.54497 | 814 | 48.5 / 16.4 / 12.8 (+-1.7) | 1.5 / 9.3 | 6308 / 4.19 / 13.3 | 1 | KOI confirmed @P, TCE @2P, TCE @P | - |
| 10347101 | 8.51720 | 772 | 43.8 / 7.5 / 5.9 (+-1.6) | 35 / 7.7 | 6394 / 4.24 / 12.1 | 1 | TCE @P | - |
| 2854927 | 3.29609 | 684 | 33.2 / 74.7 / 10.6 (+-3.1) | 13 / 49 | 6202 / 4.46 / 15.1 | 0 | TCE @1P/2 | - |
| 7766113 | 0.83545 | 669 | 2.6 / -0.1 / 21.6 (+-0.8) | 1 / -0.04 | 5964 / 4.43 / 13.7 | 1 | TCE @P | - |
| 11521678 | 0.58674 | 618 | 67.9 / -3.3 / 8.8 (+-2.8) | 0.43 / -0.88 | 5362 / 4.44 / 15.2 | 0 | TCE @P | - |
| 8161816 | 2.20297 | 607 | 6.1 / 26.9 / 78.8 (+-3.4) | 35 / 13 | 5778 / 4.54 / 15.5 | 0 | TCE @1P/2, TCE @P | - |
| 8233797 | 1.32711 | 592 | 10.1 / 27.4 / 35.1 (+-1.9) | 5.3 / 8.1 | 5227 / 4.57 / 14.5 | 0 | TCE @P | - |

Reading of this list: most of these are known transiting or eclipsing systems re-found through their phase curves
(TCE at P), i.e. the search works but is not finding new things there; the rows with "none" and beaming masses of
30-80 MJ (8016222, 3851707, 6057776, 9418692, 12354315) look like non-eclipsing low-mass-star or brown-dwarf
companions in the BEER-binary sense, like the pilot's KIC 3851707. The lower-mass "none" rows (5120062,
10029231, 10164866) are the most interesting for follow-up; 10029231 appears twice (0.7707 d and 0.7739 d, the
same signal split), which by itself argues for a spot or pulsation origin. None is a planet claim: each needs the
steps of docs/glow_search_plan.md "What a detection claim needs" (per-year and SAP consistency, pixel-level
centroid, rotation catalogue, RVs).

## False-alarm caveat
The z statistic is calibrated on the 340-star quiet pilot only; the thresholds and the family/one-harmonic/rotation
logic were tuned on that pilot and the three known planets, so these counts are not an independent false-alarm
test. Over 151,734 stars and ~3,000-6,000 independent frequencies each, chance passes at z >= 30 number in the
hundreds (1,470 stars pass at z >= 30, ~1 %); at z >= 100 the remaining passes are dominated by real astrophysical
variability (binaries, pulsators, spots) rather than noise, which the four cuts above must remove. The rotation test
used only the code's stand-in (no McQuillan/Santos catalogue), so spotted stars with coherent spots can still pass.
A threshold from phase-scrambled light curves, the rotation catalogues, and the per-year/SAP checks are needed
before any candidate is called more than a candidate.
