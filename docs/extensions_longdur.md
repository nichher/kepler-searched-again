# Stretch goal 4b: trial durations longer than 15 h (pilot, 2026-12-17)

The USP extension (P < 0.5 d) is already in place and measured (docs/extensions.md, FREEZE.md uspk1). This note
covers the remaining gap: the DR25 grid stops at a 15 h trial duration.

Pilot (tools/analysis/pilot_longdur.py, CPU search kr_search_cpu, synthetic 12-quarter red-noise stars with
stand-in stitching): grid A = DR25 14 durations; grid B = A + 18, 21, 24, 30 h (KR_DURATIONS).
40 injections, P 60-300 d, durations 6-36 h, 1000 ppm, +-2 % period window: all 40 found by both grids.

| true duration | n | median MES A / MES B |
|---|---|---|
| 6-15 h | 11 | 1.00 |
| 15-20 h | 10 | 1.00 (min 0.69) |
| 20-26 h | 6 | 0.63 |
| 26-36 h | 13 | 0.62 (min 0.52) |

The loss above 20 h is larger than the sqrt(15/T) box estimate (0.70-0.84): the whitener eats part of a
transit longer than the longest trial. For signals with grid-B MES uniform in 7.1-20, grid A misses 24 %
of those with T > 15 h and 32 % of those with T > 20 h. In the catalogues, 5.8 % of KOIs and 14 % of DR25 TCEs
have reported durations above 15 h.

False alarms (inverted synthetic curves, P >= 50 d, 3 stars only): top MES unchanged on 2, 6.67 -> 6.96 on 1
(a 21 h box, still below 7.1). Too few to measure the rate; the full inverted run would.

Cost: per-trial fold cost is ~constant, so cost scales with the number of (period, duration) trials. For a
17-quarter star the four extra durations add 4.6e5 trials to 3.8e6 (+12 %; +10 % if limited to P >= 50 d).
CPU wall times in the pilot were too noisy (shared machine) to use.

Caveats: synthetic stars and stand-in stitching, not NASA stitching on real quiet stars; injections at
fixed depth with ratios applied to an assumed MES distribution.
