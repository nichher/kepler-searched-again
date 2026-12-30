# Kepler, searched again

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25770416-blue)](https://doi.org/10.5281/zenodo.25770416)

**NASA's Kepler planet search (TPS, the code behind DR25), rebuilt for cheap rented GPUs, checked
against NASA's own code, and rerun on about 180,000 of Kepler's ~200,000 target stars to look for what the original
search was not built to find.**

[Results page](https://nichher.github.io/kepler-searched-again/) ·
**[Kepler planet candidates (22 Dec 2026)](planet-candidates/README.md)** · **[TESS planet candidates (23 Dec 2026)](tess-candidates/README.md)** ·
[How the search works, and how far to trust it (6-page paper)](papers/methods/kepler_search_methods.pdf) ·
[Signals and evidence](candidates/README.md) ·
[Rules fixed before results](FREEZE.md) ·
[Reproduce the top signal](https://nichher.github.io/kepler-searched-again/#reproduce)

![KIC 7287677: NASA candidate K04815.01 at 18.37 days and a new 24.25-day signal of interest on the same star](docs/media/hero.png)

> **New (22 Dec 2026):** [seven planet candidates and one on hold](planet-candidates/README.md), each with the chance that it is not a planet
> (8% for the best one, 49% for the weakest). None is confirmed. The odds come from searching 125,144 upside-down light curves. This
> replaces the status of the same signals in the older text below.
>
> **Status (18 Dec 2026):** the top signal of interest is a 24.25-day, about Earth-sized
> signal beside NASA candidate K04815.01 on KIC 7287677, in no NASA list. A false-alarm test on 17,856
> noise-only stars (flipped or season-scrambled light curves) passed no signal under 50 days (a newer, larger check found noise passes at 36-46 days, so that result now holds only below about 30 days), so this one
> and three other short-period signals stay on the list. A newer check on 37,383 flipped stars found noise
> passes at 36-46 days (3 of 96 detections there), so at about 40 days the search cannot tell real signals from noise. A single
> 15-hour transit on KIC 10284655 is the other lead (that test does not cover single transits). **None is a
> confirmed planet or a planet candidate yet.** The K2 and 1-minute-cadence searches have finished (38 K2
> signals of interest; the 1-minute search found no planet); the main side projects, including what did not work, are under
> [Stretch goals](#stretch-goals-what-we-tried). A check against the NASA archive, ExoFOP, SIMBAD, arXiv, OpenAlex and other published
> Kepler searches found no earlier report of any of these signals ([details](docs/literature_check.md)). The vetter, the GPU search and several side searches were improved on 18 Dec (see [Current status](#current-status-2026-12-18)).
> Criticism welcome: [open an issue](https://github.com/nichher/kepler-searched-again/issues).

| | |
|---|---|
| **Much cheaper** | ~$64-170 for all of DR25 on rented GPUs, against at least ~$36,000 for NASA's code unmodified under Octave (a lower bound) or about $9,100 with its slowest parts replaced (estimates; see [the methods paper](papers/methods/kepler_search_methods.pdf)) |
| **161 of 162** | confirmed planets recovered on the 10,000-star pilot (9,982 stars searched), judged by rules written before any result |
| **Bit-identical** | gap filling matches NASA's code bit for bit; noise whitening to better than 1 part in 10^12 (Kepler-7) |
| **11 bugs** | found in NASA's released search code, each with a test (table below) |

A validated rewrite of the transit search (TPS) from NASA's open-source
[Kepler Science Data Processing Pipeline](https://github.com/nasa/kepler-pipeline),
aimed at re-searching the full Kepler DR25 data set on rented GPUs, and at three
blind spots of the original search: single/double transits, transits with timing
wobbles, and signals NASA's vetter rejected.

## Executive summary

**What it is.** NASA's planet search for the Kepler mission (TPS, the code behind the DR25 catalogue),
rebuilt to run on cheap rented GPUs, checked step by step against NASA's own code, so that all of
Kepler can be searched again, with new searches for the planets NASA's search was not built to find.

**How much faster.** A full NASA search of one star takes **more than 6 CPU-hours** under unmodified
Octave (a lower bound, not a measurement): on a rented pod, 10 stars ran 6 hours each and none finished;
the fold log showed about half of the trial periods (53 %) covered after 5.2 CPU-hours, which extrapolates
to roughly 10 CPU-hours but is not a finished run. With a drop-in fast median filter (`KR_FAST_MEX=1`,
identical output), the NASA path measured 167-5,489 s per star on 20 stars. This rewrite searches a star with **about 1 CPU-minute and 9 GPU-seconds**:
one rented GPU pod finishes **about 300 stars an hour**.

![Speed-up per step and cost of a full search](docs/speedup.png)

| | NASA's code (Octave, rented CPUs) | This rewrite (rented GPU pods) |
|---|---|---|
| 1 star | more than 6 CPU-hours, more than $0.18 (fast median filter: 167-5,489 s, $0.001-0.05) | ~12 s of pod time, ~$0.001 |
| 100 stars (one pod) | more than 600 CPU-hours (more than ~22 hours on a 27-CPU pod, more than $18) | ~20 minutes, ~$0.08 |
| 200,000 stars (all of DR25) | more than 1.2 million CPU-hours, more than ~$36,000 (slowest parts replaced: about $9,100) | ~670 pod-hours (~1.5 days on 20 pods), ~$170 (pilot rate: ~$64) |
| 500,000 stars | more than 3 million CPU-hours, more than ~$90,000 (fast median filter: ~$700-23,000) | ~1,700 pod-hours (~3.5 days on 20 pods), ~$425 |

About **2,000x faster** at the transit fold (the expensive step) and 20-100x at the other steps. Overall
cost is lower by a large but uncertain factor: roughly 200x or more against unmodified Octave (a lower
bound), and between about 2x and 140x against NASA's code with the fast median filter. The factor is
uncertain because NASA's per-star time has not been measured to completion; no single "350x" figure is claimed.

**Does it give NASA's answers?** Yes, where checked: the C ports reproduce NASA's calculations
bit for bit (gap filling, including its random numbers, on 110 stars) or to better than 1 part in 10^12
(noise whitening, checked on Kepler-7); on those 110 stars the search recovered 15 of the 31 DR25
TCEs on 14 of them (14 as the star's best detection), including every known planet's primary. The 10,000-star pilot (9,982 stars searched; judged by rules fixed in advance, [FREEZE.md](FREEZE.md))
finished on 2026-12-14 and the main run has since searched almost all of the remaining stars (see
"Current status" below). Along the way, 11 bugs in NASA's code were found (table below).

How the numbers were measured: per-step times on Kepler-7 on one core (this README's results);
NASA's full search from 10 stars run on a 96-core pod on 2026-12-13 (none finished in 6 hours, so
6 CPU-hours per star is a lower bound; the 10-hour figure was an extrapolation from the fold log); this rewrite's throughput from the pilot's first hours on
RTX A4000 pods ($0.17-0.25/hour); CPU cost at $0.03 per vCPU-hour. NASA's run also applies its
vetoes, which this rewrite does not yet; that is about half of NASA's time and would add
little to ours. Pilot numbers will replace the estimates when it finishes.

Status: **gates 1–3a pass** (reference kernels, regression tests, real Kepler-7 folding).
**The C port of NASA's noise whitening matches NASA's TPS on Kepler-7 at all 14 trial durations**
(single-event statistics within 4e-13 sigma) and is about 100 times faster than NASA's code under Octave.
**The C port of NASA's short-gap filling is bit-identical to NASA's m-file on Kepler-7**
(all 70 `fill_short_gaps` calls and all 34 `identify_astrophysical_events` calls, including
the random numbers consumed) **and on 110 stage-2 stars** (all 6,022 checked
`fill_short_gaps` calls bit-identical, none declined).
**Pipeline v2 runs Octave only through quarter stitching:** `tools/kr_search.cu` does the
whitening, pixel-dropout check, de-emphasis weights, and GPU fold, with fold inputs
matching NASA's on Kepler-7. Stage 2 recovered 15 of the 31 DR25 TCEs on its stars,
including every known planet's primary. What the 10,000-star pilot runs, and how it will be judged,
is fixed in [FREEZE.md](FREEZE.md), written before any pilot result.

## Current status (2026-12-18)

- **Pilot (finished 2026-12-14):** 9,982 of 10,000 stars searched (18 failed); 161 of 162 confirmed planets on
  them recovered, and 43% of all DR25 TCEs by the frozen rule (most misses are later TCEs of
  multi-planet systems and signals NASA's own vetoes would reject; see [FREEZE.md](FREEZE.md)).
- **Main run (main01-main09, ~170,000 stars):** done on rented RTX 3090/4090/A4000 machines on
  RunPod and Vast.ai, saving results to GitHub as they go. For main06-09, all 69,938 stars are
  saved (after reruns of machines that failed). Every result batch is vetted as it lands
  (`vet-live` workflow) on free GitHub runners and the project's own machines.
- **Vetter v2.6.1 (merged, [PR #24](https://github.com/nichher/kepler-searched-again/pull/24), 86df82fc):** two
  changes. The secondary-eclipse test is gated, and its mission-half confirmation is measured in empirical
  noise units; the odd/even test is now a Welch t-test (p < 0.0027). On the DR25 held-out set it keeps
  408 of 438 confirmed planets, passes 82 of 590 known false positives, and passes 18 of 2,235 inverted
  (flipped) false alarms; injection completeness is 0.801.
- **Faster GPU search (merged, [PR #25](https://github.com/nichher/kepler-searched-again/pull/25), 8da5852a):** the screen kernel
  skips gaps (about 1.12x on an RTX 3090) and one download per source feeds all passes. Output is bit-identical to the
  previous version on 60 searched stars (real, flipped, scrambled and injected light curves, and the
  fallback for more than 4,096 events); the test cost $0.60 on one Vast RTX 3090.
- **Vetter auto-improvement loop (branch `autovet`, workflow `autovet.yml`):** on free GitHub runners, a language model
  proposes small changes to the vetter. Proposers are tried in order: Gemini free tier, then free OpenRouter
  models, then DeepSeek Flash capped at $1 a day. DR25 stars are split by star into development, validation
  and locked-test sets. A change is kept only if it helps on development and does not hurt validation, and
  nothing is merged without the locked test and an injection check.
- **Background-star runs (aggregate only):** on interruptible Vast GPUs (bid at most $0.15/hour). The B02
  calibrated set is in progress, at about $0.22-0.30 per 1,000 sources. B03 part 1 (21,699 sources brighter than
  G 18) ran; its faint part 2 (131,090 sources, G 18-19) was dropped because background signals there cannot be
  followed up and are mostly eclipsing binaries.
- **Circumbinary search upgraded (branch `cbp-pilot`):** a physics-based search for transit-timing patterns of
  planets around eclipsing binaries, with a check against known systems; it recovers several known
  circumbinary planets.
- **Comparison with NASA's own TPS code:** in progress. One difference so far was traced to NASA's veto loop
  removing quarter-edge events, which our search does not do.
- **Signals of interest** (details, and what would confirm or rule out each one, in
  [candidates/README.md](candidates/README.md) and [FREEZE.md](FREEZE.md)). **None is a planet candidate yet.**
  - KIC 7287677, 24.25 days: the strongest. About 1.1 Earth radii if it is a planet, beside NASA's
    candidate K04815.01 (18.37 days) on the same star. Passes every check so far. A pixel check puts the dip's light centre
    1.2 arcsec from the star, within the normal scatter for signals that are on target, so it neither clears
    nor blames a neighbour.
  - KIC 10284655: one 15-hour transit, on the target star by a pixel-level check; about 3.6 Earth radii if a planet.
  - Kepler-512 (KIC 11259686), 18.52 days: may be an eclipsing binary on a faint star 1.7 arcsec away;
    a telescope observation can decide.
  - KIC 12166755, 22.91 days: weak; the period matches the star's rotation, so more likely the star itself.
  - KIC 11822200, 41.05 days: at about 41 days noise produces comparable passes in the false-alarm test, so it is not a candidate on the search alone.
- **Checks done:** TESS (`tools/analysis/tess_check.py`; the leading signals are too shallow for TESS to see;
  it rules out one weaker signal and marks another as a likely eclipsing binary), NASA's archive tables, a
  literature search, and the false-alarm test: the same search and vetter
  on 17,856 stars whose light curves were flipped or season-scrambled. Under 50 days noise passed nothing in that test
  (at most 11.6 false passes expected in main06–09, against 27 new real ones), but the newer check below shows this holds only below about 30 days; over 50 days about 20 are
  expected, against 19 real ones, so long-period signals are not candidates on the search alone.
  A newer check (vetter v2.6.1, same options) on 37,383 flipped stars found 3 flipped passes at 36-46 days
  out of 96 robust MES >= 7.1 detections there (5 of 235 at 30-60 days); scaled to the ~200,000 searched stars
  that predicts about 16 noise passes at 36-46 days (95% range about 3-47) against 3 real passes, so at about 40 days
  the search cannot tell real signals from noise.
- **Literature and archive check (new stage):** `tools/analysis/lit_check.py` checks every candidate against the
  NASA Exoplanet Archive (KOI, TCE, TOI and planet tables), ExoFOP, SIMBAD, arXiv, OpenAlex and the candidate
  tables of independent Kepler searches, matching by star and period (ADS and Semantic Scholar join when their
  keys are set), and labels each one KNOWN, EB_STAR, IN_PAPERS or NEW. It runs on free GitHub runners (see
  "Literature check" under Run). First run, 245 signals: none of the five signals of interest has an earlier
  report; 5 weaker signals were already reported (KIC 7037405, a known eclipsing binary; KIC 8867434 and 7592165,
  candidates from the ARPS search of 2019; KIC 5566612, a phase-curve hot Jupiter candidate from 2017). It also
  found a bug that hid 2,494 known eclipsing binaries from our earlier cross-matches (fixed).
  [Full results](docs/literature_check.md).
- **Still running:** deep checks of the 38 K2 signals of interest, the calibrated centroid check (PR #13),
  the unusual-transit wobble false-alarm test, all on free
  machines (see [Stretch goals](#stretch-goals-what-we-tried)). The background-stars runs, the NASA-code
  comparison and the vetter auto-improvement loop are described above.

## Timing: Kepler-74 b runs early (preliminary)
TESS sees Kepler-74 b 24, 34 and 43 minutes ahead of the Kepler schedule in 2021, 2022 and 2024. The cause is unknown. Times, limits and code: [`timing/kepler-74b`](timing/kepler-74b/README.md).

## Stretch goals: what we tried

Beyond the main search we tried a number of side projects. Some worked, some did not; the main ones are listed
here, failures included (smaller trials are logged in [FREEZE.md](FREEZE.md)). Costs are rented-machine costs;
"free" means GitHub runners or our own machines, and Oracle and Vultr free credits are not counted. **Nothing here is a confirmed planet.**

| Stretch goal | What we tried | Cost | Result | Status |
|---|---|---|---|---|
| **K2 search** | The same GPU search on every K2 light curve: 430,745 of 431,030 star-campaigns, 10 RTX 3090s on Vast plus two smaller reruns, and a false-alarm run on ~40,000 flipped light curves | Approved up to $11; exact cost not yet totalled from Vast's bill | 172 strong signals not in NASA's K2 table; the flipped run gave 0 pure-noise detections. 79 already catalogued, 49 look like eclipsing binaries, 6 deeper than 1%, leaving **38 signals of interest** ([results/k2](https://github.com/nichher/kepler-searched-again/blob/k2-run/results/k2/README.md)) | Search done; follow-up (Gaia neighbours, community K2 catalogs such as Kruse 2019 and Zink 2021, pixel centroids) not done yet |
| **1-minute-cadence search** | Ultra-short periods (0.06–2 days, 15-minute to 2-hour transits) in the 1-minute light curves: 5,297 stars, 24,254 star-months | About $7 (about 16.7 GPU-hours) | 3,448 detections, 1,498 matching known signals; 46 known ultra-short-period KOIs found, 18 missed. After review fixes 67 rows had no hard flag, almost all pulsating stars; the two left (KIC 9776474 at 0.526 days, and a 0.2815-day signal in the theta Cygni aperture) both look more likely stellar or from a fainter neighbour than a planet | Done; nothing ruled a planet |
| **Glow (phase-curve) search** | Reflected light, Doppler beaming and ellipsoidal modulation of close-in planets, which NASA's pipeline never searched, on many-core rented CPUs and free runners (`tools/analysis/glow_search.py`) | First run $4.86; rerun about $5 on Vast plus Oracle and Vultr credits | First run covered 151,734 of 200,038 stars: 102 survivors, 55 of them known. After review fixes the search was rerun on all 200,038 stars: 158 strong signals after sanity cuts, 51 with no known signal. Most would be 20–80 Jupiter masses if real, so brown dwarfs or small stars rather than planets. The five lowest-mass ones were checked in depth (season-by-season amplitudes, per-pixel maps, Gaia neighbours): four look like starspots, a binary or a neighbouring star, and KIC 8911885 (3.26 days) is still open, though its period matches the star's main brightness variation, so spots are the likelier cause | Rerun and follow-up done; nothing ruled a planet |
| **Background stars** | Searching the fainter stars that fall in the pixel stamps of Kepler's targets, not just the targets themselves (branch `stretch/background-stars`, PR #12; B02 and B03 on `bigrun-launch`) | About $14 for the first stages (stage 2 about $4.70, full-run part A at most about $9); B02 and B03 are paced to available credit | On 10,000 background sources the real sky passed 1 weak signal (19.6 days, 125 ppm) and the flipped control passed 2, so the test **did not beat noise**. 38 of the 50 searchable DR25 KOI hosts had their KOI recovered. After method fixes, full-run part A searched 47,791 of 65,892 sources; the rest go into a retry | B02 calibrated set nearly done; B03 part 1 done (retry pending). B03 part 2 (131,090 faint sources, ~$30-35) **dropped**: an excess of real 3-10 day passes over the noise control is most likely background eclipsing binaries, none can be certified one by one, and G 18-19 sources are too faint to follow up |
| **Centroid check** | Measuring whether the light dip moves on the sky (a sign the signal comes from a neighbour), vetter v2.4 (PR #13) | Free (GitHub runners) | Comparing each star with the same test at random times showed the old (v2.3) centroid score was **miscalibrated**: it flagged noise as offsets. After calibration no star reaches 3 sigma, and the offset errors (1 to 15 arcsec) are too large to clear a star either. So the earlier "blend" calls that rested on this score no longer hold; those stars are now "centroid inconclusive". Where the new per-quarter fit can't give an answer, the old pooled test is used as a fallback. Re-vetting all 11,387 main-run signals with it changes about 10 verdicts (about 7 newly pass, 3 newly fail; an estimate until the re-run finishes) | Calibrated version under review |
| **Short-period signal triage** | Kitty (an AI collaborator) checked the 28 new short-period signals against Gaia neighbours and eclipsing-binary catalogs | Free | From Kitty's notes: 6 planet-like, 2 unclear, the rest blends, eclipsing binaries or the star itself. The blend calls that used the old centroid score no longer hold and need other evidence (Gaia neighbours, depth by season) | Partly reopened |
| **False-alarm test** | The same search and vetter on 17,856 stars with flipped or season-scrambled light curves | Small part of the main-run cost | Under 50 days, 27 real passes against at most 12 from noise in that test; the newer check below limits this to periods under about 30 days. Over 50 days, about as many as noise: not candidates on the search alone. At 36-46 days a newer check on 37,383 flipped stars found 3 noise passes of 96 detections (about 16 expected over the full search, 95% range about 3-47, against 3 real), so the search cannot tell real from noise at about 40 days | Done |
| **TESS and radial-velocity check** | Looked for the leads in TESS data (`tools/analysis/tess_check.py`) and checked for published radial-velocity data | Free | Leading signals are too shallow for TESS; it rules out one weaker signal and marks another as a likely eclipsing binary. We found no radial-velocity data that decides any lead | Done |
| **Literature and catalog check** | Checked every Kepler candidate against NASA's archive tables, ExoFOP, SIMBAD, arXiv, OpenAlex and other published Kepler searches (`tools/analysis/lit_check.py`; the K2 signals are still to check) | Free | None of the five signals of interest has an earlier report; 5 weaker signals were already reported (listed above). It also found a bug that hid 2,494 known eclipsing binaries from earlier cross-matches (fixed) | Done |
| **Self-lensing binaries** | A search for white dwarfs magnifying their companion (upward blips instead of dips) | Small | Worked on the 5 known self-lensing binaries; nothing new in the first 4,349 pilot stars searched | Done; nothing found |
| **ExoMiner cross-check** | Score new signals with NASA's machine-learning vetter | Free | ExoMiner's released weights do not cover Kepler, so it cannot score new Kepler signals; NASA's published DR25 per-TCE scores are used instead | Not usable for new signals |
| **Re-whitening** | A different noise whitening to find the later planets of multi-planet systems | Small | Recovered fewer of NASA's later detections (54 of 129, against 64 without it) | Not adopted |
| **Faster GPU fold** | A rewritten fold kernel | Small | Slower than the existing kernel | Dropped |
| **Wobble-tolerant search** | A fold that lets each transit shift in time, to catch planets whose transits wobble (timing variations) | Free (GitHub runners) | Mixed: in planted-planet tests at a 1 % false-alarm level the tolerant fold recovered slightly more wobbling planets than the plain fold (e.g. 16 vs 15 of 31), but far fewer steady ones (12 vs 24 of 28), and at 5 % it was tied or behind. No clear overall gain | Dropped; not worth a GPU version. The test had limits (the flipped-curve veto was applied to the noise threshold but not to the planted planets) |
| **Faster detrending and TLS** | Ported the `wotan` robust detrending to C and CUDA (checked against wotan to about 1e-15), and profiled the limb-darkened Transit Least Squares search (`transitleastsquares` 2.3) on CPUs and a GPU | About $1.45 | The ports are correct but not faster: wotan already does a 4-year light curve in about 12 ms, and the CUDA version is slower than the C one (consumer GPUs are slow in double precision). TLS already ships a fast GPU backend (about 4 s per 4-year star), so no port was needed | Not adopted for speed; TLS kept for re-scoring candidates ([details](https://github.com/nichher/kepler-searched-again/blob/followup-ports/docs/followup_ports.md)) |
| **Weirdness search** | An anomaly score over every light curve, to find signals that look like neither a planet, a star nor a known glitch, tested on known oddballs | Free | Full run on all 200,038 Kepler targets: 196,982 scored, 3,012 had too little clean data and 44 had no usable light curve. Boyajian's (Tabby's) star ranks 71st of 196,982 (top 0.04%) and 9 of 18 heartbeat binaries land in the top 5%, but the top of the list is mostly instrument problems (79 of the top 100) and known eclipsing binaries. What is left after removing known classes is giant variables with few quarters of data, flare stars and noise changes, plus one probable dwarf nova. Nothing exotic survived. Rare signals (disintegrating planets, exocomets, self-lensing pulses) rank around 19,000th or lower, so this score is not the tool for those | Done; nothing exotic |
| **TESS FFI single-dip pilot** | Looked for single dips in TESS full-frame images for stars in the Kepler field | Free | TESS is too faint and sparse for the Kepler field: 19 of 27 known planets could not be tested at all | Dropped; TESS cannot check single transits here |
| **Planet-host sub-threshold stage** | A search below the normal threshold (MES 6.5-7.1) on about 3,069 KOI host stars, to find extra planets in known systems, with inverted light curves as the false-alarm control | Small | 31 survivors in the real light curves against about 32 expected from the flipped control, so no excess over noise | Stopped; nothing to follow up |
| **Restricted-period false-alarm calibration** | Calibrating false alarms with a cheaper search restricted to 8-65 days | Small | Did not reproduce the full search's false alarms: harmonics and glitch combinations pile into the band, so false alarms were inflated. Calibration has to use the full period grid | Dropped; full-grid control used instead |
| **Plain box single-transit search** | A box-shaped single-transit search over the light curves, with flipped light curves as control | Free | The flipped control matched the real data, so what it found was mostly noise | Replaced by a classifier trained on engineering data (see the next row) |
| **Classifier single-transit catalogue** | A classifier trained on engineering data, scanning for single transits (branch `single-transit`), with a veto for sudden pixel-sensitivity dropouts and flipped light curves as control | Free | No significant excess over the flipped control after the sudden-pixel-sensitivity-dropout veto (34 vs ~27 expected) | Stopped; nothing to follow up |
| **Microlensing search** | Searched 197,000 Kepler stars for brief brightenings from a lens passing in front of a star | Small | No credible event. Completeness is about 43% for Einstein timescales of 0.15-1.5 days at S/N above 20 | Done; nothing found |
| **Wormholes and negative masses** | A pilot on 1,933 Kepler and TESS light curves for the one-time brightness changes such objects would cause | Free | Nothing found. The sample is far too small to rule anything out, and MOA searched for wormholes before us (2013) ([exotic-lensing](exotic-lensing/README.md)) | Stopped for Kepler and TESS. Both shapes will be added to our small Roman search |
| **Self-lensing search in flipped light curves** | The self-lensing search (above) run on 8,733 stars with flipped light curves | Small | None found; the two known self-lensing binaries used as checks (KOI-3278 and KIC 3835482) were recovered | Done; nothing found |
| **Transit-timing search for Gaia DR4 companions** | Light-travel-time shifts in transit times, as a test for companions in Gaia DR4 | Free | The expected signals are about 10 seconds, too small to detect | Dropped |

## New in Dec 2026

Most items are merged into `nasa-gpu` (the results above come from it); the rest live on their own branches.

- **Vetter v2.6.1** (merged, [PR #24](https://github.com/nichher/kepler-searched-again/pull/24)): gated secondary-eclipse test and Welch odd/even test; numbers under "Current status". It replaces v2.5 ([PR #22](https://github.com/nichher/kepler-searched-again/pull/22), 395 of 438 planets kept, 78 of 590 false positives passed, 15 of 2,235 inverted false alarms passed on the same held-out set).
- **Faster GPU search** (merged, [PR #25](https://github.com/nichher/kepler-searched-again/pull/25)): gap-skipping screen kernel, shared downloads, bit-identical to the previous version on 60 searched stars.
- **Vetter auto-improvement loop** (branch `autovet`): free runners, locked test split; see "Current status".
- **Circumbinary-planet search** of Kepler eclipsing binaries (branch `cbp-pilot`): physics-based transit-timing search with a known-system check; see "Current status".
- **Roman Space Telescope blend census** (branch `roman-pilot`, `docs/roman_koi_census.md`): at 0.1 arcsec resolution, about 42% of KOI hosts have a Roman-detected source within 4 arcsec; 66% of the Roman companions are not in Gaia DR3 (22% for F146 < 20.5). The catalogue misses close pairs, so this is a lower bound. Aggregate numbers only.
- **Gaia DR4 cross-match** (branch `ideas/gaia-dr4-xmatch`).

## What's here

| Path | Contents |
|---|---|
| `src/kfold.[ch]` | Reference CPU folding kernels: int64 fixed-point positions (40 fractional bits), float32 data, OpenMP. Same outputs as NASA's three folding modes. |
| `src/kfold_cuda.[ch]` | GPU fold (CUDA), checked against kfold. |
| `src/whiten.[ch]` | C port of NASA's wavelet noise whitening and single-event statistics (quarter extension, overcomplete wavelet transform, moving MAD, bad-band rule, super-resolution pulses, positive-outlier search). Needs FFTW3. |
| `src/gapfill.[ch]` | C port of NASA's short-gap filling: `fill_short_gaps` and everything it calls (`identify_astrophysical_events`, `identify`/`isolate_giant_transits`, `piecewise_robustfit_timeseries`, the robustfit stand-in (bisquare), `fit_trend` with `polyfit`/`polyconf`/`condest`, `choose_fpe_model_order` with `autoregressburg_modified` (Burg), the autocorrelation window size). |
| `src/octnum.[ch]` | Numerical primitives that reproduce what GNU Octave 8.4 computes, operation by operation. |
| `src/mex/median_filter_fast.c` | Drop-in replacement for NASA's `median_filter` mex: identical output, O(n log n) instead of O(n × window) (500x faster at TPS's largest window). Opt in with `KR_FAST_MEX=1`. |
| `tools/kr_search.cu` | Pipeline v2 search: whitening for all 14 trial durations (`src/whiten.c`), the pixel-dropout check, NASA's de-emphasis weights, and the GPU fold over NASA's period grid. Prints the strongest MES, period and epoch per duration and up to 5 MES-vs-period peaks with MES >= 7.1. After a detection with MES >= 7.1, repeats the search with that detection's transits given zero weight (up to `KR_PASSES` times), one `tce` line per pass. |
| `tools/whiten_golden.c`, `scripts/whiten_golden.sh` | Runs NASA's TPS through whitening on a real star (Octave) and compares the C port duration by duration. |
| `tests/octave/pilot/stitch_dump.m` | NASA's TPS (unmodified, under Octave, with the mex files) through quarter stitching and the positive-outlier haircut of the first trial duration; writes the whitening and de-emphasis inputs. Needs `make prefold-shims`. |
| `scripts/search_star.sh` | Per-star v2 search (stitching under Octave, then `kr_search`). |
| `scripts/pilot_pod_run.sh` | Per-pod runner: setup, builds, unit check, one star per CPU of the pod's cgroup quota. Checks the gapfill unit test before every run. |
| `scripts/pilot_star.sh`, `tools/fold_star.cu` | Per-star v1 search: NASA's Octave code up to the fold inputs via `prefold_dump.m`, then the GPU fold. |
| `scripts/launch.sh`, `scripts/pod_batch.sh`, `scripts/collect.sh` | Pod orchestration: launch a stage within budget, batch results, and collect them (see "Pod pipeline" below). |
| `.github/workflows/runpod-pilot.yml`, `pilot.conf` | Push to `pilot-launch` starts one pod per shard of a star list; push to `pilot-collect` prints progress, copies results to branch `pilot-results`, and deletes finished pods. |
| `.github/workflows/dr25-lists.yml` | Downloads DR25 star/TCE/KOI lists from the NASA Exoplanet Archive (TAP) to branch `data`. |
| `llm/` | Jobs run through OpenRouter by `.github/workflows/llm.yml` (independent code review, README drafts); outputs on branch `llm-out`. This README was drafted by a free model from `llm/facts/` and checked by hand. |
| `tools/analysis/lit_check.py`, `.github/workflows/lit-check.yml`, `lit.conf` | Literature and archive check of candidates (see "Literature check" under Run). |
| `FREEZE.md` | What the pilot and later stages run and how they will be judged, written before any pilot result. |
| `tools/analysis/` | `unpack_results.sh` (result batches to flat files), `pilot_recovery.py` (DR25 TCE recovery by FREEZE.md's rules), `recovery.py` (stage 2). |
| `ref/` | NASA's unmodified `fold_time_series_algorithm.h`, compiled three ways for side-by-side comparison. |
| `patches/` | Fixes to NASA's MATLAB, as patches applied to a checkout of NASA's repo (no NASA files are copied into this repo). |
| `tests/c/` | Kernel equivalence against NASA's C code; phase-count regression over 1.8M DR25 periods. |
| `tests/octave/` | MATLAB-side regressions, run in GNU Octave against NASA's original and the patched code; `tests/octave/whiten/` holds the whitening goldens; `tests/octave/gapfill/test_gapfill_units.m` holds the randomized gapfill unit test (via `gapfill_unit.mex`). |
| `tests/asan/` | AddressSanitizer demo of NASA's buffer overrun. |

## Run

```bash
sudo apt install build-essential octave octave-dev octave-statistics octave-signal libfftw3-dev
scripts/get_nasa_code.sh          # sparse clone of NASA's TPS, common, PDC/DV helpers
make test                          # full DR25 grids at stride 60 (~2 min on 2 cores)
make quick                         # stride 600
make gapfill-mex                   # build the gapfill mex files into build/mex_gapfill/
make prefold-shims                 # shims needed by tests/octave/pilot/stitch_dump.m
scripts/whiten_golden.sh 5780885   # whitening port vs NASA's TPS on Kepler-7 (~10 min; KR_FAST_MEX=1: ~5)
make gapfill-mex prefold-shims build/whiten.o
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu build/kfold.o build/whiten.o \
  -o build/kr_search -lgomp -lfftw3   # as scripts/pilot_pod_run.sh builds it
KR_PASSES=4 build/kr_search DUMPDIR   # DUMPDIR from stitch_dump.m; up to 4 search passes
```

### Literature check (before anything is called a new find)

Every vetter pass goes through `tools/analysis/lit_check.py` before it is called new. It reads any CSV with
columns `kic` and `period_d` (empty for a single transit), asks each source about the star, and adds
`lit_status` (KNOWN: a KOI, TCE, TOI, planet, eclipsing binary or independent-search candidate at this period or
x2, /2, x3, /3, x4, /4; EB_STAR: a
catalogued eclipsing binary at another period; IN_PAPERS: papers mention the star but not this period, so
someone reads them; NEW: nothing found), `lit_matches`, `lit_papers` and `lit_sources`. A trailing `?` means a
source failed for that star. It is its own stage, so it does not touch the vetter's code.

```bash
python3 tools/analysis/lit_check.py --offline PASSES.csv --out lit.csv          # local catalogue only
python3 tools/analysis/lit_check.py PASSES.csv --out lit.csv --md lit.md        # all sources (needs internet)
```

On GitHub: list the CSVs in `lit.conf` and push to branch `lit-check-run`, start the workflow by hand
(`gh workflow run lit-check.yml -f inputs=PASSES.csv -f name=NAME`), or call `.github/workflows/lit-check.yml`
from another workflow after a vet run. Results go to branch `lit-check-out` under `NAME/latest/`; answers are
saved there too (`cache/`, kept 30 days), so reruns are fast and stay inside OpenAlex's free limit of about 100
searches a day. Optional repository secrets: `ADS_TOKEN` (free ADS account) turns on ADS full-text search
(without it, ADS papers still come in through SIMBAD's links); `S2_API_KEY` turns on Semantic Scholar;
`OPENALEX_API_KEY` raises the OpenAlex limit. SIMBAD is read through the Harvard mirror, because the CDS host
turns GitHub's runners away. Candidate tables of other searches live in `data/known/independent_searches.csv`.

Environment variables for the gapfill mex files (`fill_short_gaps.mex`,
`identify_astrophysical_events.mex`, built by `make gapfill-mex` into
`build/mex_gapfill/`):

| Variable | Meaning |
|---|---|
| `KR_GAPFILL_MEX=1` | Enable the gapfill mex files. |
| `KR_GAPFILL_MODE=c` (default) | Run the C port; fall back to NASA's m-file for any call it does not cover. |
| `KR_GAPFILL_MODE=m` | Always use the m-file. |
| `KR_GAPFILL_MODE=check` | Run both from the same random-number state, report every difference, and return NASA's result. |
| `KR_FAST_MEX=1` | Use `median_filter_fast` instead of NASA's `median_filter` mex. |
| `KR_PASSES` | Maximum number of repeated-search passes in `kr_search`. |

Pod launcher controls (in `pilot.conf`, read by `scripts/launch.sh`): `MAX_RATE` (delete offers above
it), `BUDGET` and `ledger.csv` on branch `pilot-results` (each pod reserved at
hourly rate × HOURS; no launch beyond `BUDGET`), and `STOP_MARGIN_MIN` (the pod
runner starts no star in the last that many minutes before the pod's stop time).

## Bugs found in NASA's code so far

| # | Bug | Where | Effect | Test |
|---|---|---|---|---|
| 1 | Phase loop advances by repeated float addition and can write past its buffer, or skip the last phase | `fold_time_series_algorithm.h` via `fold_phases.c` | Memory overwrite in the MATLAB process. It hits the shortest trial period of the 2.5 h (overrun) and 3.0 h (skip) searches, because there P/step = 1/(0.16 × 0.05) = 125 exactly and rounding decides the count. | `test_regression_phase_count`, `asan_overflow_demo` |
| 2 | Phase search masks peaks without wrapping around phase 0/P; peak-centering can land on a masked zero | `locate_strongest_statistics.m` | Same transit returned up to 3 times; search stops early and skips real signals at that period | `test_phase_search` |
| 3 | Appending missing required durations concatenates a row with a column | `compute_trial_transit_durations.m` | Crash when 2+ required durations are missing and given as a row (not triggered by DR25 settings) | `test_duration_list` |
| 4 | Single-event path converts a 1-based index to time; the rest of TPS uses 0-based phase | `fold_statistics_and_apply_vetoes.m` | Single-event epochs 9.81 minutes late | `test_epoch_offset` |
| 5 | Transit count and search-loop count stored as `int8` | `collect_results_for_dawg_file.m` | Diagnostics record 127 for any candidate with more transits (periods under ~11 days) or more search loops (up to 1000) | `test_int8_counts` |
| 6 | MES histogram divides by the number of nonzero MES values without checking for zero | `fold_time_series_algorithm.h` | All-NaN histogram for a star with no valid phase at a duration (heavy gaps). Minor; kfold returns zeros | `test_api_edges` |
| 7 | Release skew: `augment_outlier_vectors` calls `fill_outliers` with 6 arguments, but the released `fill_outliers` declares 5 while its body uses the 6th (`fittedTrend`) | `@waveletClass/private/fill_outliers.m` | The released search crashes after its first detection. The released code is not exactly what produced DR25 (also: `local_max`, called by TPS, is missing from the release) | gate 3b runs (patched by `scripts/gate3b_nasa_tps.sh`) |
| 8 | `windowSize = windowSize--;` is undefined behaviour in C; gcc and clang leave the window unchanged, so the intended "make even windows odd" never happens | `tps/search/mex/median_filter.c` | Every noise estimate except the first wavelet band uses an even window: the lower median of an asymmetric window. On Kepler-7 the median noise estimate (CDPP) comes out 1.5% lower than with the intended odd window at 1.5 h (0.04% lower at 15 h), so single-event statistics at short durations are about 1.5% higher; locally, near transits and gaps, whitening coefficients differ by up to 80%. Consistent across stars, so not a missed-planet bug, but it shifts the effective threshold | `whiten_units` (with `WH_ODD_FIX=1` the 24 even-window cases fail); effect: `WH_ODD_FIX=1 build/whiten_golden DIR` |
| 9 | `identify_positive_outliers` reuses `nCadences` for the number of above-threshold cadences, then compares cadence indices with it as if it were the light-curve length | `@tpsClass/compute_cdpp_time_series.m` | Negligible: a positive-outlier spike at the very end of the light curve (or one with no later flux rise) gets no trailing padding | reproduced in `wh_positive_outliers` |
| 10 | Quarter-gap reflection takes the gap's own edge samples as data: the left data window starts at the last sample of the preceding gap and the right one ends at the first sample of the following gap | `fill_missing_quarters_via_reflection.m` | Zeros from the gap leak into the reflected fill: constant data (all ones, 10 samples, then a 54-sample gap) fill 10 of the 54 gap samples with values other than 1 (down to 0). Matters for short quarters padded to a much longer power of two. Found by the GPT-6.3 Astra review, confirmed in Octave; the port reproduces it | `test_reflection_bugs` |
| 11 | The two reflection tapers are mirror images (`flipud`) of a sigmoid whose lengths are rounded separately, so they need not sum to one | `fill_missing_quarters_via_reflection.m` (`narrow_sigmoid`) | Constant data across a 21-sample gap are filled with values down to 0.00009 instead of 1. Same source and status as bug 10 | as bug 10 |

## Results so far

- Kernel equivalence across all 14 DR25 pulse durations (~70,000 trial periods at
  stride 60): zero unexplained differences in best period or phase; MES within 5e-7.
- With identical inputs, the only kernel differences are NASA's phase-count misfires (bug 1).
- **Gate 3a, real data (Kepler-7, Q0-Q17, 71,964 cadences):** NASA's fold kernel and kfold
  agree on all trial periods at 3.0 h, 5.0 h and 6.0 h (857,049 periods; MES within 6e-8 relative,
  zero best-phase differences). Both find Kepler-7b at 4.8855 d (published 4.88549 d), epoch within
  4 minutes of the published one. Inputs from `tools/make_ses.py`, a simple robust whitener, not
  NASA's wavelet whitener (gate 3b). Run: `python3 tools/make_ses.py <fits dir> 5.0 k7 &&
  build/fold_real k7 5.0 71964`.
- Secondary outputs (min-MES lag, mean MES estimate, valid-phase fraction) also match,
  except at periods where NASA's running-sum lag ran a different number of phases.
- kfold rejects bad inputs (period/step <= 0, negative lag, n over 4,194,304 samples, bad
  histogram spec) instead of looping forever or overflowing; checked under ASan + UBSan.
- Fixed-point positions need at least 28 fractional bits to match NASA; 40 are used.
- **Whitening port (gate 3b, part 1), Kepler-7, all 14 DR25 durations:** NASA's TPS run unmodified
  under Octave through `compute_cdpp_time_series`, then `src/whiten.c` on the same stitched inputs.
  Extended flux identical; whitening coefficients within 7e-14 relative; correlation and
  normalization series within 4e-15 of their maxima; single-event statistics within 4e-13 sigma;
  whitened flux and the 41 positive-outlier ("haircut") cadences identical. NASA's code took 279 s for
  the 14 durations (235 s of it in `median_filter`); the C port takes 2.7 s on one core.
- Unit goldens against NASA's code (`whiten_units`): `moving_circular_mad` bit-identical on 79 cases
  (even/odd windows, ties, median subtraction, whole-series branch), quarter extension by
  reflection bit-identical on 55 cases, super-resolution trial pulses within 2e-16 for 43 widths.
- `median_filter_fast` equals NASA's `median_filter` on 197 cases (ties, zeros, signed zeros, tiny
  values); n = 30,000 with a 9,000-sample window takes 5 ms instead of 2.7 s.
- **Gap-filling port, Kepler-7 (one core):** gap filling 160 s -> 7 s; quarter stitching
  186 s -> about 9 s with both mex files. The stitched light curve is byte-identical to NASA's.
- **Pipeline v2, Kepler-7:** `kr_search` fold inputs match NASA's (weighted correlation identical
  in float32, identical zero-weight cadences, single-event statistics within float32 rounding);
  4.2 s of CPU before the fold. First-pass fold at 5 h: MES 2133 at 4.88553 d (DR25 TCE: MES 2252
  at 4.88549 d, 5.23 h).
- **Stage 2 (finished 2026-12-13):** 110 of 110 stars ran in check mode on one community RTX 3090
  pod; all 6,022 checked `fill_short_gaps` calls were bit-identical to NASA's m-file, none declined.
  Against the DR25 TCE table (31 TCEs on 14 of the stars): 15 recovered, 14 of them as the star's
  best detection, including every known planet's primary (Kepler-4, -5, -6, -7, -8, -10, -11,
  -16, -22, -90). Most misses are second and later TCEs of multi-planet systems, which DR25 found
  with DV's repeated search after removing earlier signals; that search did not exist in stage 2.
- **Repeated search, Kepler-7, 15-hour duration only:** pass 1 Kepler-7b (4.885 d, MES 882);
  pass 2 a 3-event detection at 245 d (MES 46.2, but 1.1 without its largest event: one strong
  event, not a planet); pass 3 the secondary eclipse at the planet's period (MES 23.6, 251 events),
  which DR25 lists as Kepler-7's second TCE (4.88546 d, MES 13.6); pass 4 below the threshold.
  NASA's TPS vetoes (chi-square tests and others), which reject detections such as pass 2's, are
  not ported yet.

## Gap-filling port

`src/gapfill.[ch]` ports NASA's `fill_short_gaps` and everything it calls (see "What's here").
Drop-in mex files (`fill_short_gaps.mex`, `identify_astrophysical_events.mex`) are built by
`make gapfill-mex` into `build/mex_gapfill/` and enabled with `KR_GAPFILL_MEX=1`.
`KR_GAPFILL_MODE=c` (default) runs the C port and falls back to NASA's m-file for any call it
does not cover; `m` always uses the m-file; `check` runs both from the same random-number
state, reports every difference, and returns NASA's result.

Random numbers: the C code draws from Octave's own rand/randn streams (through
`mexCallMATLAB`), so the gap noise and `condest`'s random start vectors are the same numbers
NASA's code would draw.

Exactness depends on Octave details reproduced in `src/octnum.[ch]`: with the statistics
package loaded, its "shadow9" median/mad/mean/var/std replace Octave 8's own (median of an
even-length vector is `a + (b - a)/2`); `interp1` 'linear' evaluates
`slope * (x - x_i) + y_i`; `x'*x` goes to BLAS `dsyrk` while `a'*b` goes to `ddot`; 1x1 operands
use scalar arithmetic; `xcorr` of a real vector uses FFTW r2c and an in-place complex inverse
transform; `condest`'s `normest1` draws random start vectors.

A randomized unit test (`tests/octave/gapfill/test_gapfill_units.m`, via `gapfill_unit.mex`)
is bit-identical for: vector statistics, `mldivide`/`mrdivide`, `polyfit`/`polyconf`,
`interp1` (spline, linear, nearest), `sgolayfilt`, `xcorr`, `autoregressburg_modified`,
`robustfit`, `piecewise_robustfit_timeseries`, `condest`, `fit_trend`,
`identify_giant_transits` and `identify_astrophysical_events`. It also passes on a Runpod pod
(different CPU and OpenBLAS kernels), which `scripts/pilot_pod_run.sh` checks before every run.

On Kepler-7 (KIC 5780885), check mode found all 70 `fill_short_gaps` calls and all 34
`identify_astrophysical_events` calls bit-identical, including the random numbers consumed;
the stitched light curve is byte-identical to NASA's.

## Pod pipeline

`.github/workflows/runpod-pilot.yml` with settings in `pilot.conf`: push to branch
`pilot-launch` starts one pod per shard of a star list; push to `pilot-collect` prints
progress, copies results to branch `pilot-results` and deletes finished pods. Guards:
`stopAt`, no restarts, and pods release themselves 2 hours after a successful run (30 minutes
after a failed one).

Per pod: `scripts/pilot_pod_run.sh` (setup, builds, unit check, one star per CPU of the
pod's cgroup quota); per star: `scripts/search_star.sh` (v2) or `scripts/pilot_star.sh`
(v1: NASA's Octave code up to the fold inputs via `prefold_dump.m`, then
`tools/fold_star.cu`). Pods used so far: community RTX 3090 at $0.22/hour with a 27-CPU
cgroup quota.

Pipeline v2 (`search_star.sh`) runs Octave only through stitching:
`tests/octave/pilot/stitch_dump.m` runs NASA's TPS (unmodified, under Octave, with the mex
files) through quarter stitching and the positive-outlier haircut of the first trial
duration, and writes the whitening and de-emphasis inputs; then `tools/kr_search.cu` does
the whitening for all 14 durations, the pixel-dropout check, the de-emphasis weights, and
the GPU fold. NASA's `fold_periods` mex squares the normalization time series before folding
(TPS stores it unsquared); the fold inputs are written the same way. DR25's
`pixelSensitivityDropoutThreshold` is 1e6, so the pixel-dropout and flare detections cannot
trigger on normal data; `kr_search` computes the statistics and flags any star where one
exceeds 1e6 (status "dropout-check") instead of porting the rest of that routine.

Star lists: `.github/workflows/dr25-lists.yml` downloads from the NASA Exoplanet Archive
(TAP) to branch `data`: 200,038 DR25 stellar targets, 34,032 DR25 TCEs, 8,054 DR25 KOIs.
`data/lists/stage2.txt` = 10 known-planet hosts + 100 random targets;
`data/lists/pilot10k.txt` = 10,000 random targets (seed 20261213), of which 860 host 1,696
DR25 TCEs.

An independent review of the pod pipeline (GPT-6.3 Astra via OpenRouter, $0.66) made
20 findings (2 critical, 15 high or medium on orchestration and cost, 3 on scientific
equivalence); all were fixed. The launcher refuses a stage that already has pods, checks
CUDA before uploading, ships the star list inside the checksummed code archive, waits for
the runner to acknowledge, deletes offers above `MAX_RATE`, and keeps a budget ledger
(`ledger.csv` on branch `pilot-results`: each pod reserved at hourly rate × HOURS, no launch
beyond `BUDGET`). Results are one file per star, written whole and renamed into place;
batches that never change (`scripts/pod_batch.sh`); the collector (`scripts/collect.sh`)
reads a pod's state before batching, copies only new batches (each checked by chunk length
and sha256), pushes, and only then releases and deletes finished pods; stars missing from a
finished pod go to `missing.txt` (the retry list). Failed or fallback searches are no longer
counted as successes. The pod runner records every ending (`/root/done` + exit status), stops
when the unit check or a CUDA smoke test fails, starts no star in the last
`STOP_MARGIN_MIN` minutes before the pod's stop time, and puts time limits on every step.
These CUDA checks were added after a second stage-2 pod (RTX 4090) failed every search with
"CUDA unknown error" on its first allocation. In `kr_search`, Octave's `min` against the
all-ones discontinuity vector is now applied also without discontinuities; reaction-wheel
zero-crossing de-weighting (off in DR25) is refused rather than ignored; return codes of the
dropout statistics are checked.

The pilot and the main run have since been done; see "Current status" above and [FREEZE.md](FREEZE.md).

## License

This project's own code: MIT (see `LICENSE`). NASA's Kepler pipeline is under the NASA
Open Source Agreement 1.3 and is fetched from NASA's repository, not redistributed here.
