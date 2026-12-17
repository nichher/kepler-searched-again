# Shared-glitch time mask (catalogue-wide, from the weirdness run)

`weird_full_intervals.csv`: made with `tools/analysis/glitch_mask.py` from the weirdness-run features of 200,038
Kepler stars (run 49955650749; each star's 5 strongest dips and 5 strongest brightenings: 258,219 events on 50,127
stars). An interval is masked when more stars than chance have an event of at least 8, 15, 30, 100 or 300 sigma in
the same 0.5-day window (local Poisson background from the windows within 15 days, Bonferroni p < 0.01 over all
29,410 window tests), merged and padded by 0.1 day.

Result (2026-12-17): 146 intervals, 222 days of the 1,469-day mission (15%, ~10,900 long cadences). Most of it is
data-gap edges: 114 intervals lie within a day of a data gap (thermal settling after downlinks, safe modes and
quarter rolls), which most searches already treat as edges. `near_gap = 0` marks the 32 mid-data intervals:
36 days (2.5%, ~1,770 cadences). These are the new part and the ones to mask before single-event searches.

Checks: the BKJD 1104.6 event the anomaly review found by eye (nine stars at 50-9,000 sigma) is masked (68 stars at
>= 8 sigma); 1469.6 is masked. 996.3 and 1446.1 are not: two to a few stars only, which no rate test can separate
from chance without CCD-channel information. A synthetic test (tests/py/test_glitch_mask.py) finds a 40-star event
among 20,000 stars and flags nothing in random data.

Limits: only each star's five strongest events are seen (weak shared events are missed); no CCD channel
stratification (a single-module glitch needs more stars); eclipsing binaries raise the background slightly.
The older tools/analysis/shared_glitches.py (run on the 8,803-star pilot: 88 intervals, 4.9%) works from search
SES peaks instead; this mask covers the whole catalogue and needs no rerun of the search.

## Reviewed epochs (2026-12-17): `reviewed_epochs.csv`

The anomaly review called BKJD 996.3 and 1446.1 instrumental by eye and asked for them to be masked. They were
checked: at >= 30 sigma each has 5 stars in a 0.25-0.3 d window against a local background of 2.3-2.7 (local
Poisson p = 0.13 and 0.08), and the partner events are on-ephemeris eclipses or transits of known eclipsing
binaries and KOIs (predicted times within 0.03 d), plus flares. They are chance coincidences, so they are NOT
added to the mask: masking them would hide real eclipses and two real single-event stars. BKJD 1104.6 is already
covered (1104.24-1105.19). Lesson for shared-event tests: leave out events that fall on a known ephemeris
before counting coincidences.
