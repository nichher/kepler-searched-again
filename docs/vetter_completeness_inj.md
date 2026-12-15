# Vetter v2.2 completeness on injected signals (injB3, injC3), 2026-12-15

Oracle runs 49636342060 (vo4b: detected ephemeris) and 49636967029 (vo4c: true ephemeris), branch vet-oracle-run.
Input: candidates/inj_b3c3_recovered.csv (every injection the search recovered, matched to the injected truth
as in injection_recovery.py; injB3 254 incl. 1 at an alias, injC3 253), built by `tools/analysis/vet_inject.py build`
from pilot-results results/injB3, results/injC3. Vetter: vet_periodic v2.2 unchanged, VET_ARGS of vo3
(`--min-events 3 --known data/known/dr25_koi_ephem.csv`), on the MAST light curve with the same trapezoid
re-applied by `vet_inject.py` (PDCSAP x depth, SAP x depth x CROWDSAP, centroids untouched). The vetter is given
the detected TCE's period, epoch and duration, as a real candidate would be. Injections: P 0.2-1.0 d,
100-3,000 ppm, durations 0.4-2.5 h. MES = detected MES (no injected-MES target in these runs).
Per-row columns: the `row,` lines of each run's log (artifacts: vet-merged, vet-shards).

## Detected ephemeris (the operational number)
### injB3: 168 of 254 recovered injections pass v2.2 (66.1 %)

- by inj_P: 0.2-0.3: 22/67 (33 %); 0.3-0.4: 32/49 (65 %); 0.4-0.5: 24/30 (80 %); 0.5-0.7: 41/54 (76 %); 0.7-1.0001: 49/54 (91 %)
- by inj_depth_ppm: 100-200: 40/48 (83 %); 200-400: 26/38 (68 %); 400-800: 31/52 (60 %); 800-1600: 33/61 (54 %); 1600-3001: 38/55 (69 %)
- by det_mes: 7.1-10: 8/16 (50 %); 10-15: 18/28 (64 %); 15-30: 55/80 (69 %); 30-100: 36/54 (67 %); 100-1e+09: 51/76 (67 %)
- failing tests (86 failures; a row can fail several): inconsistent-depths 49 (alone 26), secondary 44 (alone 31), half-mission 12 (alone 0), snr 5 (alone 4), sap-pdc 2 (alone 0), half-period 1 (alone 0), odd-even 1 (alone 0), one-event 1 (alone 0), depth 1 (alone 0)

### injC3: 157 of 253 recovered injections pass v2.2 (62.1 %)

- by inj_P: 0.2-0.3: 16/66 (24 %); 0.3-0.4: 32/48 (67 %); 0.4-0.5: 22/30 (73 %); 0.5-0.7: 40/54 (74 %); 0.7-1.0001: 47/55 (85 %)
- by inj_depth_ppm: 100-200: 38/48 (79 %); 200-400: 26/38 (68 %); 400-800: 34/52 (65 %); 800-1600: 29/62 (47 %); 1600-3001: 30/53 (57 %)
- by det_mes: 7.1-10: 7/17 (41 %); 10-15: 19/27 (70 %); 15-30: 54/79 (68 %); 30-100: 36/57 (63 %); 100-1e+09: 41/73 (56 %)
- failing tests (96 failures; a row can fail several): inconsistent-depths 57 (alone 30), secondary 45 (alone 31), half-mission 14 (alone 2), snr 5 (alone 4), sap-pdc 3 (alone 1), odd-even 2 (alone 0), one-event 1 (alone 0), depth 1 (alone 0)

Where the failures come from (injB3):
- `inconsistent-depths` sits in the shortest transits: durations < 0.75 h (1-1.5 cadences) fail it 39 of 98
  times, 0.75-1 h 6/56, 1-1.5 h 4/89, >= 1.5 h 0/11. Per-transit depths of a 1-2 cadence transit depend on
  where the cadences fall; the injection is sampled at cadence centres (no 29.4-min integration), which makes
  this worse than for a real transit, so these numbers are a pessimistic bound for < 1 h durations.
- `secondary` follows the duty cycle (duration / period): 2/128 below 0.08, 6/71 at 0.08-0.12, 35/54 at
  0.12-0.2. The secondary search runs over phases 0.1-0.9 with a box of the transit's duration, which then
  overlaps the transit's own wings. A vetter limit for ultra-short periods, not for the main run's P >= 0.5 d
  grid (duty > 0.12 needs > 1.4 h at 0.5 d).
- Transits >= 1 h with duty < 0.12: 64 of 70 pass (91 %), close to the 93 % of confirmed DR25 planets (main01+02).

## True ephemeris (diagnostic)
### injB3_truth: 116 of 254 recovered injections pass v2.2 (45.7 %)

- by inj_P: 0.2-0.3: 14/67 (21 %); 0.3-0.4: 20/49 (41 %); 0.4-0.5: 14/30 (47 %); 0.5-0.7: 31/54 (57 %); 0.7-1.0001: 37/54 (69 %)
- by inj_depth_ppm: 100-200: 40/48 (83 %); 200-400: 22/38 (58 %); 400-800: 24/52 (46 %); 800-1600: 12/61 (20 %); 1600-3001: 18/55 (33 %)
- by det_mes: 7.1-10: 8/16 (50 %); 10-15: 16/28 (57 %); 15-30: 43/80 (54 %); 30-100: 30/54 (56 %); 100-1e+09: 19/76 (25 %)
- failing tests (138 failures; a row can fail several): inconsistent-depths 106 (alone 69), secondary 61 (alone 26), snr 4 (alone 3), antiphase 2 (alone 0), sap-pdc 2 (alone 0), odd-even 2 (alone 0), half-mission 2 (alone 0), one-event 1 (alone 0), depth 1 (alone 0)

Giving the vetter the injected period, epoch and duration does not help: the box then equals the full
trapezoid, its edge cadences are partly in transit, and inconsistent-depths rises (106 fails). So the
failures above are the vetter's handling of short, high-duty transits, not the search's ephemeris error.

Use: before any ultra-short-period stage, the secondary window should exclude +-1 duration around the transit
instead of fixed phases 0.1-0.9, and the depth-consistency test needs a floor that allows for cadence
sampling when the duration is under ~2 cadences. Both untested; no vetter change made here.
