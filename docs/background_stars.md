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

Updated after the control (2026-12-16):
- Do not build a new extraction: KBonus is the PSF photometry this needed.
- Next, before any full run: a 10,000-source stage, normal + flipped (~$2 on one 3090, ~3 h), vetted on the Oracle
  VM, with two vetter fixes first (single-glitch hole; KBonus version of the SAP/PSF test). Go to the full
  calibrated run (~$55) only if flipped survivors stay ~0 per 10k and the real ones are not all artifacts.
- Offer Betka our leak/systematic lists and TPS results as a cross-check rather than racing his v3.
