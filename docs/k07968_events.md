# K07968.01 (KIC 9839062) per-event check, 2026-12-15

Oracle runs 49636342060 and 49637329394 (branch vet-oracle-run), `scripts/analysis/k07968_events.sh` ->
`tools/analysis/event_systematics.py`. DR25 ephemeris: P 424.623345 d, epoch MJD 55050.75955 (BKJD 218.26),
9.666 h. The star has data in Q4-Q17 (BKJD 352-1591), so the observed events are n = 1, 2, 3.

## The three events

| event | BKJD | Q | channel (mod.out) | PDC depth, SNR | SAP depth, SNR | random times same Q: max dip SNR | aperture background | 30 same-channel neighbours |
|---|---|---|---|---|---|---|---|---|
| 1 | 642.88 | 7 | 23 (8.3) | 3,794 +- 100 ppm, 37.8 | 3,814, 22.5 | 3.2 (of 269) | +133 ppm equiv. (5.7 sigma) | median SNR 0.16, 0 at >= 3 |
| 2 | 1067.51 | 11 | 23 (8.3) | 4,137 +- 96 ppm, 43.3 | 3,970, 5.8 (noisy SAP) | 3.5 (of 257) | -72 ppm (-2.2 sigma) | median 0.03, 0 at >= 3 |
| 3 | 1492.13 | 16 | 39 (12.3) | 3,576 +- 116 ppm, 31.0 | 3,587, 26.8 | 3.3 (of 238) | -522 ppm (-8.2 sigma) | median 0.01, 1 at >= 3 (random rate 1.4 %) |

- No cadence in transit carries a rolling-band bit (131072 rolling band in optimal aperture, 262144 in full mask)
  for the target or for any of the 90 neighbour light curves; none within +-3 d for the target. Event 3 has one
  cosmic-ray cadence (128, 8192).
- Same depth (3.6-4.1 ppt) in PDC and SAP, and on two different CCD modules (8 in Q7/Q11, 12 in Q16).
  Rolling band is a common-mode signal on one output; the neighbours on the same output show nothing.
- Background: in event 3 the aperture background dips, which would raise the background-subtracted flux, not
  lower it; event 1's +133 ppm is 3.5 % of the depth.
- INDIV_TRANS_SKYE: the DR25 Robovetter's Skye metric marks individual transits whose times coincide with an
  excess of other TCEs' transits on the same part of the focal plane ("transit time is correlated with other
  TCE transits"; "whether the individual transits are likely due to rolling band noise", Thompson et al. 2018,
  ApJS 235, 38, Table 3 and Sec. 4.2). Flagged events are dropped; fewer than 3 left gives the not-transit-like
  flag. With exactly 3 events, one Skye hit is enough. Our per-event data show no rolling band at these times.

## Verdict: astrophysical, but an eclipsing binary, not a planet

The same light curve has two ~9 % deep (minimum 0.909), ~21 h dips at BKJD 764.95 (Q8, channel 39) and 1189.58
(Q13, channel 63), 424.63 d apart, also flat in 30 same-channel neighbours each and seen in PDC and SAP
(62-64 ppt mean over 22 h, SNR 343 and 814). That is the star's primary eclipse: the Kirk et al. (2016) Kepler
EB catalogue lists KIC 9839062 with P 424.615 d (morph 0.01). K07968.01 sits at phase 0.71 of that ephemeris,
so it is the secondary eclipse of an eccentric binary (different phase and duration from the primary). TPS
found the secondary because the primary has only 2 events in the data. The DR25 false-positive disposition is
right, for a different reason than its flag. Not a lead; off the research list. Unchecked: whether the deep
eclipse is on the target pixels (the 3.8 ppt events were on target in the earlier difference image).
