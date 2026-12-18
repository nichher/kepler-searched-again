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
