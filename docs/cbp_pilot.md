# Circumbinary-planet (CBP) transit pilot on Kepler eclipsing binaries

Circumbinary planets transit at times that shift by hours to days from one crossing to the next, so a
period-folding search (TPS, our GPU rewrite) misses them. This pilot removes each binary's eclipses and
searches the rest of the light curve for individual transit-like dips. Free compute only (the Claude
container, 2 cores). Candidate star lists are kept private; this file has aggregate numbers and the
recovery of published systems only.

## Earlier searches (summary)
- Kepler era: Kostov et al. (2013) ran BLS on duplicated light-curve segments and compared transits against
  "anti-transits". Armstrong et al. (2014) found individual transits, then searched quasi-periodically
  within a maximum timing-variation window. Windemuth et al. (2019) and Martin & Fabrycky (2021) corrected
  the timing variations with Keplerian or N-body models: accurate, but expensive and needing binary
  parameters.
- TESS, 2026 (mono-cbp, arXiv:2604.09435): masks eclipses by ephemeris and width, detrends with several
  cosine/biweight windows, flags single dips (3 cadences below 3 x MAD), and vets by duration, SNR,
  agreement between detrendings, cross-target clustering and model comparison. No grouping step. Known
  CBPs: at least 50% of transits recovered per system; efficiency falls below SNR ~ 8.

## Method (tools/analysis/cbp/)
- `cbp_fetch.py`: every long-cadence quarter from the public STScI S3 mirror.
- `cbp_search.py`:
  - PDCSAP, quality 0, Q0 dropped, quarters normalised.
  - Binary model: fold on the Villanova catalogue period, take 30-min median bins, divide the flux by it.
  - Eclipse windows: bins significantly below the baseline, padded by max(0.5 x width, 3 h) for eclipse
    timing variations. The threshold rises for spotted stars until under 25% of phase is masked.
  - Shared-glitch mask, then wotan biweight (1.5 d) and a 3-point median against single-cadence spikes.
  - Box filter of 2-18 h. SNR is set from the MAD of box depths in about 30-d chunks.
  - The same search runs on the flipped residuals (2 - f) as the false-alarm control.
  - Injection mode (`CBP_INJ=n`): 3 box transits per star, 200-5000 ppm deep, 3-15 h long.
- `cbp_group.py`:
  - Sets thresholds from the flipped control at 2% per star. Flares fill the 2-h flipped boxes, so boxes of
    3 h and longer get their own, lower threshold.
  - Removes dips at known KOI, TCE or Kirk-2016 EB ephemerides.
  - Flags periodic dip strings (blended EBs) and dips clustered at one binary phase (leftover eclipses).
- `cbp_known_check.py`: shows how the published CBPs come out.

## Pilot sample
- 10 published Kepler CBP hosts plus 290 random detached EBs (morphology < 0.5) with P 7-60 d, seed
  20261217 (`data/cbp/sample_seed20261217.csv`).
- 299 of 300 searched. 1 was dropped because its eclipse mask covered too much of the orbit.

## Results
- **Flipped control** (`data/cbp/flipped_control_thresholds.txt`):
  - Rate of 2% per star: SNR 22 for any width; SNR 11.9 for boxes of 3 h or longer.
  - At SNR >= 10 there are 119 dips against 47 flipped events. The excess dips are mostly leftover
    eclipses, blended EBs and known planets.
- **Published CBPs**, at those thresholds:
  - Clearly recovered: Kepler-16 (7 dips, SNR 70-125), Kepler-34 (6 dips, SNR 15-26, spaced at multiples
    of the planet period), Kepler-35 (2), Kepler-453 (2).
  - One dip found: Kepler-1647. Not checked against the published times.
  - Seen only below threshold (SNR 7.5-11.5): Kepler-38, Kepler-64, Kepler-1661.
  - Not seen: Kepler-47, Kepler-413. Their single transits are too shallow on these faint stars.
- **Injections** (100 control EBs, 297 injections):
  - 32% fall in masked time (eclipse windows, glitch intervals, gaps).
  - Of the rest, recovered at threshold: 0% at 200-1000 ppm, 18% at 1-2 ppt, 52% at 2-5 ppt.
  - At SNR >= 7: 17%, 46% and 70%.
  - So the pilot is sensitive to giant-planet transits (Saturn/Jupiter size on Sun-like binaries), as in
    the TESS work.
- **Candidates** after removing known signals, periodic strings and eclipse residuals: a handful of single
  dips. Two still agree between SAP and PDCSAP and carry no quality flags; they need pixel-level checks.
  Details are kept private.
- **Lessons**:
  - The Villanova catalogue includes stars whose "eclipse" is a transiting planet, so known-signal removal
    is essential.
  - Strictly periodic extra dips are blended EBs, and the pipeline finds them.
  - One known triply eclipsing system's tertiary eclipse was recovered at SNR 200.

## Scaling
The whole catalogue (2,920 EBs; about 600 detached with P 7-60 d) is about 3-4 h of downloads plus about
4 h of search on 2 cores, or about 1-2 h split over the free GitHub runners. That is free. Improvements to
make first:
1. Use the multi-window detrending agreement test from the TESS work.
2. Fit the eclipses rather than masking them, to win back the 6-10% of time lost to eclipse windows.
3. Add a QATS/timing-window grouping using the binary's mass and period, so groups of individually
   below-threshold transits can add up.

## Full catalogue, round-2 review fixes (full4, 2026-12-18)
Code: cbp-pilot 82f04244 (hosted runs 50282637707, parts 12-19, and 50283951220, parts 0-11; every star of every
part has a status line in both the real and the injected pass). Fixes since full3b:
- `in_pad` is an exact circular-interval overlap of the box with the padded eclipse windows (the old test sampled
  only the box start, centre and end).
- One event selector (`cbp_select.py`) for candidates, QATS strings, injection recovery and the known-planet check:
  QATS now drops `in_pad` events; injection recovery now also requires |depth| <= 5 %.
- 2-3 cadence flares (> 6 sigma) are clipped from the flipped control, as documented.
- `cbp_known_check.py` matches dips to published transit times (`data/cbp/known_cbp_transits.csv`; Kepler-16, -34,
  -35 have no open per-transit table and are checked by period spacing) and fails when a system falls below
  `data/cbp/known_cbp_expect.csv`; `.github/workflows/cbp-known.yml` runs it on every change to the tools.

Aggregate results (`data/cbp/full4/`, thresholds in `data/cbp/thr.json`):
- 2,920 EBs: 2,274 searched, 617 eclipse-mask, 23 fold-fail, 6 short (unchanged).
- Duration-binned thresholds (0.02 false alarms per star): 26.1 / 21.3 / 20.7 / 16.5 for 0-2.5 / 2.5-5 / 5-10 /
  >= 10 h boxes (full3b: 26.5 / 21.3 / 20.2 / 17.0). Flipped events at SNR >= 10: 487 (full3b 509); dips unchanged.
- The same 32 stars have a dip above threshold (2 of them known CBP hosts). No new candidate.
- QATS: string threshold S 14.7 (full3b 16.3). Dip vs flipped strings: 152 vs 177 at S >= 10, 34 vs 42 at
  S >= 15, 10 vs 8 at S >= 20, 5 vs 2 at S >= 30 (full3b 248 vs 247 at S >= 10): dropping eclipse-edge events
  removed about 40 % of the dip strings, and the dip strings show no excess over the control below S ~ 30.
- Injection recovery (one CBP-like string per star): single transits 0.00 / 0.03 / 0.08 / 0.15, strings 0.09 /
  0.19 / 0.34 / 0.44 for depths < 0.5 / 0.5-1 / 1-2 / >= 2 ppt (full3b 0.00 / 0.03 / 0.08 / 0.16 and 0.09 / 0.18 /
  0.33 / 0.46).
- Published systems (`data/cbp/full4/known_check.txt`; identical with the full3b thresholds):
  - Above threshold: Kepler-16 (7 period-spaced dips), Kepler-34 (3), Kepler-453 (2 of 3 published transits).
  - Matched at SNR 7-20 only: Kepler-35 (3), Kepler-38 (1 of 6), Kepler-64 (2 of 9), Kepler-1647 (1 of 3:
    t_B,2), Kepler-1661 (2 of 3).
  - Not seen: Kepler-47 (0 of 34), Kepler-413 (0 of 8).
  - QATS strings above S: Kepler-16, 34, 35, 38 (3 published transits in the string), 64 (4), 453 (2), 1661
    (2; new: it was at S 15.9 < 16.3 before). Not: Kepler-47, 413, 1647.

## v3: fewer missed planets (full6, 2026-12-18)
Code: cbp-pilot effe77a1 (hosted run 50354527416, 20 parts, every star of every part has a status line in the
real and both injected passes). Aggregates in `data/cbp/full6/`, thresholds in `data/cbp/thr.json`.

Phase 1, cheap fixes (why Kepler-47, -413 and -1647 were missed: the shared-glitch mask hid 13 of their 45
published transits, Kepler-1647's first transit is in SAP_QUALITY 16 data, its second sat exactly at the 0.30 d
gap cut, and the string search ignored events below SNR 5):
- SAP_QUALITY 16 (reaction-wheel zero crossing) is kept.
- Shared glitches: the per-cadence fraction of ~480 EBs dipping below -2.5 sigma
  (`cbp_glitch_profile.py` -> `data/cbp/glitch_profile.csv`) is at its usual 1-2 % at every published transit that
  the old mask hid. First try (full5, 50328710648): mask only the 'active' cadences (>= 3 % of stars dipping): the
  flipped false-alarm rate per day inside the glitch intervals was then 5x the rest (SNR >= 10) and the thresholds
  rose. Kept: mask the strong intervals (n_stars / background >= 3, 185 d; in the search and in `cbp_select`),
  keep the weak ones (22 d) with their active cadences masked. This recovers Kepler-413's transit at BKJD 1386.57.
- Gap cut 0.30 -> 0.25 d: the flipped-event density per 0.1 d of gap distance (full4) is 2-4x higher below
  0.25 d and flat from 0.25 d out.
- Event floor 3.5 in the search; QATS strings use events >= 4 (at 3.5 the flipped string threshold rose and the
  Kepler-38 and -1661 strings fell below it; 4 keeps every system).
- Thresholds (0.02 false alarms per star): singles 33.0 / 21.5 / 19.4 / 19.5 for 0-2.5 / 2.5-5 / 5-10 / >= 10 h
  boxes (full4 26.1 / 21.3 / 20.7 / 16.5); QATS S 14.9 (14.7). Dip vs flipped strings 309 vs 370 at S >= 10,
  40 vs 42 at S >= 15, 9 vs 10 at S >= 20. Injection recovery (full4-style strings): singles 0.00 / 0.03 / 0.08 /
  0.16, strings 0.09 / 0.19 / 0.33 / 0.44 (full4 0.00 / 0.03 / 0.08 / 0.15 and 0.09 / 0.19 / 0.34 / 0.44).
- Published systems by QATS string with >= 2 published transits in the string: Kepler-16, 34, 35, 38, 64, 453,
  1661 (all kept) and now Kepler-413 (S 15.3: its transits at BKJD 1130.15, 1193.15, 1259.40, 1386.57 plus one
  extra event). Single events: Kepler-453 3 of 3 above threshold (was 2).

Phase 2, physics-based transit trains (`cbp_phys.py`, `cbp_physgroup.py`): coplanar, circular, edge-on
circumbinary geometry in units of the binary separation (masses cancel); R1 + R2 from the primary-eclipse width,
surface-brightness ratio J from the eclipse depths, q = J^(1/2.4) searched x 0.6 / 1 / 1.6; the planet's crossings of
both moving stars predicted for every planet period from max(4 P_bin, 10 d) to the data span and every conjunction
phase (0.12 d), and the box SNRs stacked as a matched filter, over the whole mission and over each half
(precessing orbits). Thresholds from the flipped trains per planet-period bin (0.02 per star): 13.3 / 13.9 / 13.4 /
12.4 for 0-100 / 100-300 / 300-700 / >= 700 d. With the published parameters the model reproduces the published
transit times to ~0.1-0.4 d (Kepler-47, -413, -38, -64, -453, -1661), but not Kepler-1647 (eccentric binary,
4 d off for one transit).
- Published systems: Kepler-38 (6 of 6 published transits in the train) and Kepler-64 (8 of 9) recovered;
  Kepler-453 (S 13.8 vs 13.9) and Kepler-1661 (11.4) just below; Kepler-47, -413, -1647 not.
- Injections with physical timing (both stars, perturbed geometry, impact parameter, 0.05 d jitter, 30 % in one
  half only): trains 0.07 / 0.15 / 0.31 / 0.40 for primary depths < 0.5 / 0.5-1 / 1-2 / >= 2 ppt; QATS strings on
  the same injections 0.05 / 0.12 / 0.26 / 0.34.
- Dip trains above threshold 97 (46 stars) vs flipped 44 (26 stars); 37 of the 46 stars' trains sit on known
  KOI / TCE / EB ephemerides; the rest (21 trains on <= 15 stars) do not exceed the flipped count.
- The published-planet gate (`cbp-known.yml`) now also checks the physics trains (min_phys) and the QATS strings
  (min_str) in `data/cbp/known_cbp_expect.csv`.
Still missed: Kepler-47 (transits 0.6-1.5 ppt on a Kp 15.2 star; stacked SNR ~7 even with perfect timing) and
Kepler-1647 (one usable transit per conjunction, one inside a primary eclipse, eccentric binary).
