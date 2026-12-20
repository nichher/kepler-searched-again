# Stretch goal: stars nobody targeted (background, edge and FFI stars)

Branch `stretch/background-stars`. Feasibility study and pilot, 2026-12-15. Nothing here touches the main
run's branches, lists or budget. The pilot ran on free GitHub-hosted runners (public repo): $0 spent.

## 1. Prior work: what has already been done

| Work | What it did | Covers |
|---|---|---|
| **KBonus-BKG** (Martínez-Palomera, Hedges & Dotson 2023, AJ 166, 238; MAST HLSP `kbonus-bkg`, DOI 10.17909/7jbr-w430) | PSF photometry (Linearized Field Deblending, `psfmachine`) of every Gaia DR3 source with G < 19 on the long-cadence TPF pixels, PSF model from the FFIs. 606,900 light curves: **406,548 background sources** + 200,352 Kepler targets. CDPP < 100 ppm for G < 16. Files carry corrected PSF flux, 2-day-flattened PSF flux, aperture (SAP) flux, per-quarter centroids and apertures. | Item 1 (background stars) and item 2 (edge stars: sources partly on the stamp are in, with `psffrac` < 1) completely, for extraction. Item 3: the FFIs were used, for the PSF model. |
| **KBonus-APEXBA** (Martínez-Palomera et al. 2022, AJ 163, 93) | Aperture photometry of 9,327 sources in the EXBA background super-apertures; BLS search: 1 planet candidate, 69 EBs. | The EXBA masks. |
| **Betka, Kepler Bonus survey** (github.com/adambetka2/Kepler-Bonus-Survey; adambetka.com, Nov 2026; not peer reviewed) | v1 (Oct 2026): all 406,547 KBonus sources, custom deterministic + shallow BLS search, 0.2-1,000 d, 5 vetting gates: 989 BOIs + 2,438 weaker BOI*. v2: 57,889 M/K dwarfs in crowding-corrected SAP: 663 BOIs. **10 planets statistically validated** (adapted TRICERATOPS). v3 (KeplerX: TRASHDUMP iterative matched filter, MES >= 7.1, 0.5-500 d, INCInERATOr pixel localisation, calibrated on 23,127 injected/real/negative cases): **built, not started** as of 3 Dec 2026. Development recovery of v1: 542/687 known planets at 0.5-100 d, 10/47 above 100 d. | A full search of item 1, without a measured completeness or reliability. Full outcome ledger public (`results/kbonus-20261010/compact-signals.csv.gz`, 99,505 signals). |
| **Bienias & Szabó 2025** (A&A 694, A209) | Pixel-level periodicity search of background pixels in the original Kepler field: 7 hot-Jupiter candidates (P 2.5-4.8 d); EB and RR Lyr surveys in earlier papers. | Deep short-period signals in background pixels. |
| **neb-sky-results** (github.com/austrianer, 10 Dec 2026; hobby project) | BLS 0.7-20 d on ranks 20,000-24,999 of the KBonus M-dwarf subset with an inverted-flux control: 29 survivors vs 32 in the control, i.e. at the noise level. | A small M-dwarf slice. |
| Kepler team: Bryson et al. 2013, Coughlin et al. 2014 | Pixel-level background-false-positive tests; ephemeris matching (contamination between targets). | The leakage problem in the other direction. |

**Bottom line: item 1 is not unsearched.** The extraction exists and is public; a full transit search with
10 validated planets exists; a TPS-like calibrated search (Betka v3) is ready to start. What has not been
done is a search with NASA's own TPS and a DR25-style measured completeness (injections) and reliability
(inverted / scrambled runs), and an independent check of the published BOIs.

## 2. How many un-searched stars, and data

From the KBonus source catalog (`hlsp_kbonus-bkg_kepler_kepler_source-catalog_kepler_v1.0_cat.fits`, 606,900
rows; background = KIC not the TPF's own target, which gives 425,219 by this rule vs the paper's 406,548):

| Background sources | G < 17 | G < 17.5 | G < 18 | G < 19 |
|---|---:|---:|---:|---:|
| PSF photometry in >= 1 quarter | 124,976 | 174,819 | 237,402 | 407,433 |
| ... in >= 4 quarters | 92,106 | 126,182 | 168,071 | 279,981 |
| ... in >= 8 quarters | 72,596 | 97,573 | 127,660 | 206,472 |

By magnitude: G 14-15 15.8k, 15-16 35.1k, 16-17 70.6k, 17-18 117.6k, 18-19 179.2k. The median background
source has only 16 % of its PSF on the stamp (`psffrac`); 307k have < 50 % (edge stars). Median quarters
with data: 9-15 (G < 16) and 9-10 (G > 16): a background star falls on a stamp only in some roll seasons.
Truly un-searched by anyone: none of these; by a calibrated TPS-grade search: all of them.

Stars not in KBonus: Gaia sources fainter than G = 19 (a transit there needs a depth of several percent:
EBs, giant planets around M dwarfs only), and sources whose PSF fit failed. Not worth a pipeline.

Data volume (measured):
- KBonus light curves: 4.8 TB in all (MAST), ~8 MB per file (11.5 MB for a 17-quarter one); background
  only ~3.2 TB. Bulk: one cURL line per file from MAST's download API (`bulkdl.sh`, 606,900 lines), or lftp.
  From this workspace one stream ran at 7.7 MB/s.
- Kepler long-cadence TPFs (needed only to re-extract or to check candidates at the pixel level): 31 MB
  gzipped per target over all quarters (30 random targets) -> **~6 TB** for ~200k targets, not ~1 TB. The
  TPFs are on MAST's web archive; the STScI AWS mirror (`stpubdata`) has the light curves but listed no TPFs
  for the targets tried.
- Recommendation: **stream, don't store.** Each GPU worker fetches one 8 MB KBonus file per source
  (1-2 s, much less than the search), as `scripts/kbonus_star.sh` does, and deletes it; only the converted
  quarters of detected sources are kept for vetting. Nothing goes on Nick's machines. TPFs are fetched
  per candidate (tens of MB each), never in bulk.

## 3. Finding the stars

Not needed as a separate step: KBonus already cross-matched Gaia DR3 (G < 19) to every stamp's WCS and
records, per source, the TPF it is on (`tpforg`), the share of its PSF on the stamp (`psffrac`), the quarters
with PSF and SAP photometry, CROWDSAP/FLFRCSAP and the KIC match. `tools/kbonus/make_pilot_list.py` selects from
it. The FFIs are only needed for checks (contamination, a missing neighbour), as KBonus already used them for
the PSF model.

## 4. Extraction method

Use **KBonus's PSF photometry (LFD) as the extraction**, and do not build a new one. It is the PRF/PSF method
the brief proposes: a PSF model fitted on the FFIs, evaluated at Gaia DR3 positions in each TPF, all sources
in the stamp fitted together (so a bright target's light is modelled, not apertured), with corrections for
velocity aberration and focus changes. Rebuilding that with the Kepler PRF model would cost weeks and ~6 TB of
TPF downloads to reach the same place.

We use the **corrected PSF flux** (`FLUX`), not the 2-day-flattened one (`PSF_FLAT_FLUX`), which would erase
transits longer than ~half a day and duplicates the detrending TPS does itself. Quarters without PSF flux
are gaps (`KB_FLUX=psf`); SAP for background sources in 1-pixel apertures is dominated by the target's wings
and would bring in leakage. Kept as an option (`KB_FLUX=auto|sap`).

Which star the dip is on (every candidate):
1. **Ephemeris match** against the stamp's target and nearby KOIs/TCEs/EBs (`data/known/all_known_signals.csv`):
   a background source showing the target's period and epoch is leakage (`tools/kbonus/pilot_summary.py`).
2. **Flux-deficit test across the stamp**: the same transit's absolute flux deficit (depth x mean flux) on
   every KBonus source on the stamp; the true host has the largest one, and the others' are consistent with
   their PSF overlap. Planned, not yet coded.
3. **Pixel level**: difference image of the TPF in and out of transit (`tools/analysis/diff_image_periodic.py`)
   against Gaia positions; INCInERATOr-style PRF localisation for the survivors.

## 5. Pilot

Sample (`data/lists/kbonus_pilot.txt`): one module-sized patch (0.5 deg radius around RA 298.93, Dec 40.41,
the patch with the most usable KOI neighbours), background sources with G < 17.5 and PSF photometry in >= 8
quarters: all 212 within 30" of a KOI host (leakage test) + 300 seeded random others = 512.

Path: KBonus file -> `tools/kbonus/kbonus_to_llc.py` (per-quarter files shaped like Kepler light curves) ->
the unchanged `tools/export_tps.py` -> NASA stitching (Octave) -> `kr_search` (CPU build, `-DFOLD_CPU`), DR25
configuration, threshold 7.1. Runs: `.github/workflows/kbonus-pilot.yml`, normal (`kbp2`) and inverted
(`kbp2i`, the false-alarm control).

Throughput: the CPU fold is the bottleneck: one source took > 35 min on 2 cores (this workspace), ~15-20 min
on a 4-core runner, against ~3 s on a GPU. Free runners are fine for 500 sources, not for 100,000.

Results: the free-runner CPU pilot failed at the stitch (runner build lacked the prefold shims; fixed) and was replaced by the GPU benchmarks in section 6.

## 5b. Making it fast (2026-12-15)

Per-source time on the KBonus path, one source (900095295, G 15.4, 17 quarters), single core, outputs compared
byte for byte with the previous step unless noted:

| Step | Stitch (Octave) | How |
|---|---:|---|
| runner build without the C gap filler | ~120 s | NASA's m-file gap filling (95 s) |
| pod build (C `fill_short_gaps`) | 23.7 s | `make gapfill-mex` (what the main run's pods use) |
| no-op `pause` | 22.3 s | NASA's CDPP progress report sleeps `pause(1)` once per star (`tests/octave/kbonus_shims/pause.m`, via `OCTAVE_PATH`) |
| C `piecewise_robustfit_timeseries` | 11.8 s | `src/mex/piecewise_robustfit_timeseries.c` around the existing bit-exact port `gf_piecewise_robustfit`; check mode 41/41 calls identical. Removed ~30,700 interpreted `median` and 2,052 `robustfit` calls (long-gap filling in `fill_gaps_in_time_series`). GPT-6.3 (OpenRouter, $0.51) ranked it first independently and predicted 13-16 s |
| C gap-fill internals | 10.9 s | medians by selection instead of copy+qsort (zeros keep the sort path: +0/-0 ties), `madsigma` without its two sorts, Burg AR swaps buffers instead of copying; `test_gapfill_units`: 12/12 bit-identical |
| **quarter gate** (input change) | **3.7 s** | quarters with header `PSFFRAC` < 0.5 written as gaps; < 2 good quarters -> skipped before stitch and search |

Why the gate: on a Vast RTX 3090 ($0.242/h, 32 CPUs; run kbv1, 248 pilot sources, before the gate) **every**
source had a detection (1,432 at MES >= 7.1, median 18, mostly P > 100 d), 93 % used all 6 search passes, and
the GPU fold (21 s per source, 6 passes) was the bottleneck: ~600 sources/hour. A background source falls mostly
off its stamp in 3 of the 4 seasons (PSFFRAC 0.08-0.18 here); those quarters have 3-9x the scatter and 10 % drifts.
Keeping only on-stamp quarters halves the stitched flux's robust scatter (0.0051 -> 0.0024) and should bring the
search back to ~1 pass. Cost: fewer quarters per source (typically one season in four for faint neighbours).

### Pilot science result: flipped control and vetting (kbv6 real vs kbv7i flipped, 2026-12-16)

Same 512 sources, same settings (flattened PSF flux, PSFFRAC gate, 30-d cap); passes 1-3, P < 30 d, after removing
leakage (ephemeris match to the neighbour's KOI/TCE/EB) and systematics (same period and epoch on >= 2 other sources):

| | 'new' detections | on sources | pass `vet_periodic.py` v2.2 | credible |
|---|---:|---:|---:|---:|
| real (kbv6) | 263 | 159 | 2 | **0** |
| flipped (kbv7i) | 570 | 294 | 0 | 0 |

- Before vetting the flipped light curves give *more* detections than the real ones: KBonus PSF photometry has more
  upward than downward glitches. The raw detection count says nothing about planets.
- After vetting both are clean. The 2 real passes (900133920 at 26.90 d, 900119344 at 29.51 d, both G ~ 17.3) are
  each one single-cadence glitch (17,000 / 33,000 ppm) with every other event near zero: per-transit chi2 p < 1e-160,
  single-event share 0.39 / 0.35, just under the vetter's 0.4. **Vetter hole (shared code, flagged for the main
  run):** a per-transit chi2 p that extreme with one event that deep should fail even below the share limit.
- The `sap-pdc` test fails on most KBonus candidates by construction (the SAP aperture of a background source is
  mostly the bright neighbour); it needs a KBonus-specific version (flux-deficit across the stamp's sources).
- Expected planets in this pilot: ~0.01 (Betka: 10 validated in 406,547 sources). The pilot cannot find planets;
  it shows the chain runs clean.

Vetting driver: `tools/kbonus/vet_pilot.sh` (converter `--invert` for the flipped run). Wall time here: ~25 min for
833 candidates on 2 cores, MAST downloads included.

## 5c. Stage 1: 10,000 random usable sources, real vs flipped (kbs2 / kbs2i, 2026-12-16)

List `data/lists/kbonus_stage10k.txt`: 10,000 random sources from the 167,559 usable ones (G < 18, >= 4 PSF
quarters, pilot excluded, seed 20261216). Each run on one 8x RTX 3090 Vast machine (`KR_NGPUS`, all 8 GPUs used).

| | Real (kbs2) | Flipped (kbs2i) |
|---|---:|---:|
| Machine | 96 vCPU, $1.069/h | 72 vCPU, $1.39/h |
| Search wall time (10,000 sources) | 60 min | 102 min |
| Machine cost (setup, search, vet attempt) | ~$1.50 | ~$3.10 |
| Searched / < 2 good quarters / Octave failure | 5,773 / 4,034 / 193 | 5,771 / 4,034 / 192 |
| Detections MES >= 7.1, P < 30 d: leak / systematic / new | 230 / 6,319 / 1,126 | 177 / 11,274 / 984 |
| **Vetted PASS** (`vet_periodic --kbonus`, all rows vetted, 0 errors) | **28 on 26 sources (2.5 %)** | **23 (2.3 %)**, corrected; first reported as 0, see below |

The search is CPU-bound (Octave stitch), so the 96-CPU machine was ~1.7x faster per source. Prefer the most vCPUs
per dollar for the full run. 40 % of usable sources fail the PSFFRAC >= 0.5 gate, so only ~60 % are searched.

The 28 real passes, by eye and by ephemeris match (`candidates/kbonus/kbs2_passes.csv`):
- **5 strong**: a consistent transit-shaped dip in every quarter, and no known KOI, TCE or EB within 90" or with
  a field-wide ephemeris match. 900488157 (P 3.722 d, 590 ppm, MES 53), 900352936 (14.980 d, 930 ppm), 900114502
  (11.954 d, 660 ppm), 900239328 (9.124 d, 4,800 ppm), 900486395 (12.413 d, 107 ppm). Most are probably eclipsing
  binaries or diluted signals on faint stars. Each needs pixel-level (difference-image) attribution before any
  claim. None is in Betka's signal list.
- **2 contamination**: exact period-and-epoch matches to known signals several degrees away (Coughlin-style
  focal-plane contamination). 900108138 at 5.185 d = KOI-1900.01; 900444223 = DR25 TCE on KIC 11722906. A third
  pass (900108138 at 8.458 d) is on the same contaminated source.
- **20 noise**: the vetter passes them, but per-transit depths scatter or the phase curve is systematics. The vetter
  needs a KBonus-specific per-transit consistency cut before it can run unattended.

**Correction (2026-12-16, whole-repo review): the first flipped vetting was invalid.** `kbonus_to_llc.py --invert`
inverted the flux after writing the file, so the flipped candidates were vetted against the real light curves (where
their "dips" are brightenings) and all failed trivially. Fixed (`8442c70`, with a test) and re-vetted: **23 of 984
flipped candidates pass (2.3 %), the same rate as the real run (28 of 1,126, 2.5 %).** As a group the real passes are
consistent with false alarms. Flipped passes reach clipped SNR 41.5 and MES 29.4, and 900359581 passes in both runs
at P = 11.2575 d (a systematic). Only **900488157** (P 3.722 d, 590 ppm, clipped SNR 62, MES 53) is stronger than every
flipped false alarm. The other four "strong" signals are matched or exceeded by flipped false alarms and are
downgraded to weak in `candidates/kbonus/kbs2_passes.csv`. Flipped metrics: `candidates/kbonus/kbs2i_vet_metrics.csv`.

**Second correction (2026-12-16): most "strong" passes are known KOIs on the source itself.** KBonus names a
source's file by its own KIC ID when it has one (8,995 of the 10,000 stage-1 sources). `pilot_summary.py` matched
known signals only against the stamp's target and the neighbouring KOI host, never the source's own KIC. And 1,042 of
the 10,000 "background" sources (994 of the 5,773 searched) are DR25 targets: the main run searches them directly.
With the source's own KIC checked (fixed; new class `target` for DR25 targets, `--targets`):

| Vetted passes | Real | Flipped |
|---|---:|---:|
| Known signal on the source's own KIC | 8 | 1 (KOI-1104.01, a false positive) |
| Source is a DR25 target (main-run territory) | 2 | 3 |
| **Background sources (not DR25 targets, no known signal)** | **18 of 4,779 searched** | **19 of 4,779 searched** |

The 8 real known-signal passes: **900488157 = KIC 9279669 = KOI-585.01 (CONFIRMED, P 3.72216 d)**, 900114502 =
KOI-2883.01 (confirmed), 900486395 = KOI-2488.01 (confirmed), 900108138 = KOI-2243.01 and .02 (confirmed; the 5.185-d
signal is on the source itself, not contamination from KOI-1900.01 as said above), 900352936 = KOI-2186.01
(candidate), 900091177 = KOI-7693.01 (candidate), 900115322 = KOI-6009.01 (false positive). So the only signal "above
the flipped tail" was a confirmed planet, and the difference image on target 9279645's stamp (no dip, −7 ± 27 ppm)
fits: KOI-585 is its own Kepler target, and most of its light is off that stamp. On true background sources the real
and flipped runs give the same number of passes: **stage 1 shows no evidence of new background planets.** The good
news is completeness: the KBonus light curves plus the TPS search recover these KOIs at full strength (MES up to 53).

Lessons: on-machine vetting died on missing Python modules (scipy, then pandas) while exiting 0. Both are now
installed and checked up front, and `vet_pilot.sh` fails on any per-candidate error. Matching known signals by
period alone over 83k signals gives a chance hit for almost every candidate. Require the epoch, and either sky
proximity or a tight (2e-4) period match.

## 5d. KBonus vetter cuts v1 (2026-12-16, `vet_periodic.py --kbonus` only)

With `--kbonus`, three more failures (main-run verdicts are unchanged: `tests/py/test_vet_kbonus_cuts.py`
re-scores 1,000 saved main06-09 vet rows, and all 13,865 were checked when the cuts went in):
`kb-snr-clipped` (clipped snr < 10), `kb-seasonal` (shallowest season < 0.5 of the mean depth), `kb-secondary`
(secondary at >= 4 sigma on calibrated errors and > 3 % of the depth; the shared cut is 5 sigma).

| Vetted set (passes before -> after) | Before | After |
|---|---:|---:|
| 250 confirmed DR25 planets, P < 30 d, KBonus PSF light curves (247 vetted) | 193 | **170 (88 % of before, 69 % of all)** |
| Stage-1 flipped (tuned on these) | 23 | **0** |
| Pilot flipped, held out (570 candidates) | 3 | **0** |
| Stage-1 real | 28 | 9 |
| Stage-1 real, background sources only (not DR25 targets, no known signal) | 18 | **3** |

The 3 background survivors: 900239328 (P 9.124 d, 4,800 ppm, deep: likely an eclipsing binary), 900401412 (3.039 d)
and 900444223 (1.691 d, matches a DR25 TCE on KIC 11722906 far away: contamination). So **stage 1 leaves at most one
or two unexplained background signals per 4,800 searched sources, and 0 flipped false alarms per ~10,600 flipped
candidates vetted.** The held-out check is weak (only 3 held-out passes to remove), and the confirmed set is bright
targets, not faint background sources, so completeness on real background planets is lower than 88 %.

Next stage lists drop DR25 targets except KOI hosts (`make_stage_list.py --targets`): the rest of the G < 18 sample
is 141,784 sources (16,823 DR25 targets dropped; pilot and stage 1 excluded).

## 5e. Stage 2: 10,000 fresh background sources, real vs flipped (kbs3 / kbs3i, 2026-12-16)

List `data/lists/kbonus_stage2_10k.txt` (seed 20261217; pilot and stage 1 excluded; 16,823 DR25 targets dropped,
53 KOI hosts kept as a completeness check). Two 8x RTX 3090 Vast machines, ~93 min each, **~$4.70 in total**. The
on-machine vetting ran out of machine time, so the 'new' candidates were vetted on free GitHub runners with the
`--kbonus` v1 cuts (runs 49885715938 and 49885822634).

| | Real (kbs3) | Flipped (kbs3i) |
|---|---:|---:|
| Searched / with a result | 5,256 / 10,000 | same sources |
| pilot_summary classes: new / leak / systematic / target | 1,185 / 228 / 5,313 / 49 | 1,037 / 149 / 10,262 / 88 |
| Vetted (errors / no-data) | 1,185 (0 / 40) | 1,037 (0 / 46) |
| **Passes on background sources** | **1** | **2** |

The one real pass, 900193943 (P 19.563 d, 125 ppm, snr_clip 11.1), carries `centroid-check` and `wide-dip`
warnings: a weak lead, not a candidate. **Completeness:** 38 of the 50 searchable KOI hosts in the list had their KOI
found on their own KBonus light curve. Real and flipped are equal, as in stage 1: **the stop rule is hit**, and the full
run is not started. Nick's decision (2026-12-16): the goal stays open; improve the method on free runners and the
stage-1/2 data until real beats flipped by a clear margin at a known completeness, then plan a run (cap $30).

Lesson for any later run: vet on free runners, not on the rented machines (the vetting step used ~15 % of the
machine time and hit the time guard).

## 6. Cost of a full run (measured, 2026-12-16)

GPU benchmarks on Vast (`.github/workflows/kbonus-vast.yml`, research budget, ~$0.15-0.30 each), all 512 pilot
sources, unchanged NASA stitch + GPU fold:

| Run | Setting | Median search per source | GPU fold per source | Detections per searched source |
|---|---|---:|---:|---:|
| kbv1 | all PSF quarters | 192 s | 21 s (6 passes) | 5.8 |
| kbv2 | + PSFFRAC >= 0.5 gate | 202 s | 21 s | 5.3 |
| kbv3 | + 45-d cap (< 12 good quarters) | 117 s | 17 s | 4.7 |
| kbv4 | + KBonus flattened PSF flux | 138 s | 17 s | 3.8 |
| kbv5 | + 45-d cap for all; 3090 vs A4000 | 47 s | 6.9 s (3090), 14.0 s (A4000) | 2.5 |
| **kbv6** | **30-d cap** | **36 s** | **4.6 s** | **2.2** |

kbv6 on one RTX 3090 ($0.153/h, 26 CPUs): 512 list sources in ~19 min after setup (147 skipped for < 2 good
quarters): **~1,600 list sources per hour, ~$0.10 per 1,000**. The A4000 ($0.118/h) folds 2x slower: dearer
per source. CPUs are no longer the limit (stitch median 11.6 s on 25 parallel workers). With 3 passes (default
since kbv6) the GPU time drops ~29 % more.

| Sample | Sources | One pass | Calibrated set (normal + flipped + scrambled + 25 % injections, 3.25 passes) |
|---|---:|---:|---:|
| G < 18, PSF >= 4 quarters | 168,071 | ~$17 | **~$55** |
| all background | 406,548 | ~$40 | ~$130 |

(The earlier estimate, $390 / $950, used the main run's $0.72 per 1,000.) Spent on this work so far: ~$1.40
(six Vast benchmarks ~$0.90, GPT-6.3 $0.51); free LLM reviews $0.

Robustness for the full run (lessons from the main run's lost GPUs): many machines, one shard each; results
pulled every 10 min (`scripts/kbonus_vast_machine.sh`), so a dead machine loses at most 10 min; stars without a
result go to `retry.txt`; machines destroy themselves after HOURS and on every exit path.

What the pilot found (kbv6, 365 searched sources): 794 detections at MES >= 7.1, P < 30 d: 139 leakage from a
known KOI/TCE/EB of the bright neighbour (several background sources are probably the true hosts of KOIs that DR25
marked false positive), 209 systematics (same period and epoch on >= 2 other sources), 4 matching Betka's v1
signals, 442 unexplained. The unexplained rate (~1.2 per source) is far above a planet rate: before any candidate
list, the flipped-light-curve control must set the threshold, as in the main run.

## 7. Recommendation

**Full normal pass (2026-12-17): see `docs/background_stars_normal_pass.md`.** 63,278 sources searched (~$32.8 with
download fees), 96 vetter passes on 21,651 new detections, uncalibrated: no candidate claims.
After the second retry (same day): all 131,784 sources have a result, 68,166 searched (~$33.9), 112 vetter passes on
23,018 new detections with vetter v2.4, still uncalibrated.

Updated after the control (2026-12-16):
- Do not build a new extraction: KBonus is the PSF photometry this needed.
- Next, before any full run: a 10,000-source stage, normal + flipped (~$2 on one 3090, ~3 h), vetted on the Oracle
  VM, with two vetter fixes first (single-glitch hole; KBonus version of the SAP/PSF test). Go to the full
  calibrated run (~$55) only if flipped survivors stay ~0 per 10k and the real ones are not all artifacts.
- Offer Betka our leak/systematic lists and TPS results as a cross-check rather than racing his v3.

**Go/no-go after stage 1, corrected twice (2026-12-16): NOT YET.** An earlier version of this section said GO,
based on a flipped control that turned out to be invalid (see 5c). With the corrected control, the vetter passes
~2.4 % of detections whether or not the light curve is flipped. The one signal above the false-alarm tail,
900488157, is the confirmed planet KOI-585.01 (second correction in 5c), and on true background sources real and
flipped passes are equal (18 vs 19). Before spending on the full run: (1) take DR25 targets out of the search list
(~10 % of sources; keep the few hundred KOI hosts as a built-in completeness check), and match known signals on the
source's own KIC; (2) tighten the KBonus vetter with the flipped passes as negatives and the confirmed-planet set
(`data/lists/kbonus_confirmed_val.txt`) as positives, then validate the cuts on the held-out pilot flipped set. A draft
cut set tuned on the 23 stage-1 flipped passes keeps 0 of them, 6 of the 8 own-KIC known signals (all 5
confirmed planets; it drops the KOI-6009.01 false positive and the KOI-7693.01 candidate), and 2 background sources:
900239328 (P 9.124 d, 4,800 ppm, likely an EB) and 900444223 (contamination); (3) decide the full run on the
measured background yield per dollar, which stage 1 puts near zero.