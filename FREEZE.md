# FREEZE: what the 10,000-star pilot and later stages run, and how they will be judged

Written 2026-12-13, before any pilot result exists. Changes after this point are listed at the end
with their date and reason; results are reported against the plan below, not a plan chosen later.

## Code and data
- This repository at the commit that adds this file, or a later commit listed under "Changes".
  Every pod records the commit it runs (`KR_COMMIT` in its run log; `commit` column of
  `ledger.csv` on branch `pilot-results`).
- NASA kepler-pipeline at f58b21df2c82969d8bd3e26a269bd7f5b9a770e1, run unmodified under GNU Octave
  8.4 (Ubuntu 24.04 packages, with the statistics and signal packages), except: the fill_outliers
  argument fix, the shims listed in the Makefile, and two C mex files (`fill_short_gaps`,
  `identify_astrophysical_events`) that are bit-identical to NASA's m-files, including their use of
  the random number generators (checked on every pod before it searches).
- Light curves: MAST Kepler long-cadence files (PDCSAP flux, the final DR25 processing), cadences
  1105-72531 (Q1-Q17), every file's KEPLERID checked.
- Star lists (branch `data`, seed 20261213): `data/lists/pilot10k.txt` (10,000 random DR25 targets;
  860 host 1,696 DR25 TCEs). Later stages draw further stars from the same shuffled order.

## Pipeline (v2)
1. NASA TPS m-files through quarter stitching and the first trial duration's positive-outlier
   haircut (`tests/octave/pilot/stitch_dump.m`).
2. `tools/kr_search.cu`: NASA's wavelet whitening (C port, `src/whiten.c`), pixel-dropout and flare
   statistics, de-emphasis weights, GPU fold (`src/kfold_cuda.cu`) over DR25's period grid for the
   14 DR25 durations, then repeated search passes.
3. DR25 parameters: durations {1.5, 2, 2.5, 3, 3.5, 4.5, 5, 6, 7.5, 9, 10.5, 12, 12.5, 15} h,
   super-resolution 3, rho 0.95, minSesInMesCount 3, detection threshold 7.1 sigma,
   pixelSensitivityDropoutThreshold 1e6, de-emphasis 12 cadences after tweaks and 2 days after
   safe modes (the full list is in `stitch_dump.m`'s meta output).
4. Search passes: after a detection with MES >= 7.1, every fold input sample whose pulse overlaps a
   window of 1.5 x the detected duration around each of its transits gets zero weight, in every
   duration; then the search repeats. At most 6 passes (`KR_PASSES=6`).
5. Outputs per star: the best MES per duration, peaks with MES >= 7.1, one `tce` line per pass
   (period, epoch, duration, MES, number of events, largest single-event statistic, MES without the
   largest event), and a status: ok, fallback (needs a NASA code path that is not ported) or fail.

## Known differences from DR25 (by design, for now)
- NASA's TPS vetoes (chi-square tests, robust statistic and others) are not ported. Detections that
  DR25 vetoed are therefore reported too.
- DR25 found second and later TCEs of a star with DV's repeated search, which removes the found
  transits from the flux, fills them and whitens again; here the found transits get zero weight in
  the fold inputs instead.
- Stars needing NASA's pixel-dropout path (a dropout or flare statistic above 1e6) are marked
  fallback and not searched further.
- NASA's `local_max` is missing from the release; a stand-in is used.

## How the pilot will be judged (decided now)
- Recovery (goal 2): a DR25 TCE (table q1_q17_dr25_tce) of a pilot star counts as recovered when a
  `tce` line of that star with MES >= 7.1 has a period within 0.1 % of the TCE's and its transit
  window overlaps the TCE's (epoch difference modulo the period, under half the sum of the two
  durations). Matches only at 1/3, 1/2, 2 or 3 times the period, and period-only matches, are
  reported separately and do not count. Reported: overall, for each star's first TCE, for later
  TCEs, and by MES bins (7.1-10, 10-20, > 20).
- Every missed TCE gets one category: star failed or fallback; not detected (no MES >= 7.1 at the
  period); detected only as a harmonic; period found, epoch wrong; passes used up by other
  detections.
- Exactness (goal 1): the pod unit check must pass bit-identically; the number of gap-filling
  calls declined by the C port is reported (expected: 0).
- Throughput and cost (goal 5): stars per pod-hour, dollars per 1,000 stars (from the ledger rates
  and pod run times), peak memory per star, GPU use, failures by stage, and the projection for the
  full ~200,000 stars. The full run starts only if the projection fits the $200 budget.
- Not judged in the pilot: false alarm rates (inverted and scrambled light curves come later),
  occurrence rates, and any planet claim.

## Changes
(none yet)
