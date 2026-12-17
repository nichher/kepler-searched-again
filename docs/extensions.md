# Stretch goals 4 and 5: beyond the DR25 search

## 4a. Ultra-short periods (P < 0.5 d) — injection test
300 quiet pilot stars, one random injected transit each (seeded by KIC; P 0.2–1.0 d log-uniform, depth
100–3000 ppm, duration from a circular orbit around a Sun-like star x U(0.3,1)).
Tally: tools/analysis/injection_recovery.py (period within 0.1% of P, P/2, 2P, P/3 or 3P; epoch within
half a duration).

| run | grid | recovered | P 0.2–0.3 d | 0.3–0.4 | 0.4–0.5 | 0.5–0.7 | 0.7–1.0 |
|---|---|---|---|---|---|---|---|
| injA | DR25 (P >= 0.5 d, durations 1.5–15 h) | 222/300 (74%) | 52/85 | 37/62 | 27/33 | 52/59 | 54/61 |
| injB | P >= 0.2 d, durations from 0.5 h | 254/300 (85%) | 67/85 | 49/62 | 30/33 | 54/59 | 54/61 |
| injC | injB + single-cadence clipping | 253/299 (85%) | 66/85 | 48/61 | 30/33 | 54/59 | 55/61 |

injA: every recovery below 0.5 d is at 2x or 3x the true period (86 at 2x, 30 at 3x). DR25's grid does
see most ultra-short-period planets but reports a wrong period, i.e. a different planet. injB should
report the true period.

injB/injC result (runs 49502790246 / 49502703540, 2026-12-15, commit d3b748e, KR_PASSES=3): 253 of
injB's 254 recoveries are at the true period (1 at 2x); below 0.5 d, 145 of 180 at the true period vs
none for injA. Clipping changes nothing for this test: two stars flip, one each way, and one injC star
timed out (10609565, exit 124), so 253/299. Decision: no clipping in the USP pass either. Cost: the
injB grid (6.8M periods, 18 durations) takes about 5x the DR25 grid's search time per star (median
242 s vs 46 s), so a USP pass needs the cheaper grid (KR_MAX_PERIOD=2, KR_DUTY_MAX=0.35, durations
0.5–2 h, 2.9M periods) and a timing pilot first.

## Single-cadence outlier clipping (improvement over DR25 for single events)
KR_CLIP_SINGLE=6 (export_tps.py) on 500 searched stars vs the same stars and code without it:
SES >= 7.1 events 7,100 vs 7,409 (-4%), SES >= 8 5,412 vs 5,687 (-5%); pass-1 detection changed on 111
stars (mostly marginal long-period detections, MES 7–17); DR25 first-TCE matches lost: none, gained: 1
(KIC 10356840, 400 d). A small, safe gain; recommended on for the single-event search, pending injC.

## 5. Anomaly list (tools/analysis/anomalies.py), first 4,849 stars
dipper 86, deep_single 33, wide_dip 253, busy 60. Looked at:
- deep_single top 6: all single-cadence outliers or a gap-edge spike (vet_events rejects them).
- dipper top 10 (plots/dippers_top10_p10ks.png): all variable stars — pulsators, spotted stars, one
  eclipsing binary (6153219). No Boyajian-like irregular deep dimming.
- Fix needed: score dips against the star's own variability (depth / rolling scatter on the dip's
  timescale), not absolute SES, before a dipper can be listed.
- After scoring against each star's own noise floor (--contrast 2.5): dipper 4, deep_single 38,
  wide_dip 136, busy 25. The 4 dippers: early-mission/quarter-edge systematics (4989869, 9017538) and
  strongly variable stars (5641933, 11068340). Still no real dipper; deep_single/wide_dip vetting running.
