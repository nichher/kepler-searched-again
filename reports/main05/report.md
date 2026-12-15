# Verification report: stage `main05`

Generated 2026-12-15 18:26 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 20,000 stars. missing: 9,998, ok: 9,980, fail: 22.

Not ok, by stage or reason: `export` 14, `octave` 5, `download-list` 3.

Retry list: 10,020 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 20000 stars: missing 9998, ok 9980, fail 22; 1733 host 3444 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     3444        719     20.9%      724  21.0%
  first TCE of the star   1733        559     32.3%      562  32.4%
  later TCEs              1711        160      9.4%      162   9.5%
  DR25 MES [7.1,10)       1420        231     16.3%      232  16.3%
  DR25 MES [10,20)        1362        251     18.4%      254  18.6%
  DR25 MES >=20            662        237     35.8%      238  36.0%
  outcomes: missing 1672, recovered 719, no matching detection 532, pass limit reached without match 326, ephemeris wrong 126, harmonic only 69
  later-pass recoveries whose MES without earlier masks is below the threshold: 2
```

2725 TCEs not recovered: `misses.txt`.
Among stars searched so far: 719 of 1772 TCEs recovered (40.6 %).

| DR25 disposition of the TCE (searched stars) | recovered | of | % |
|---|---|---|---|
| confirmed | 138 | 141 | 97.9 |
| candidate | 77 | 87 | 88.5 |
| false positive | 204 | 250 | 81.6 |
| not a koi | 300 | 1294 | 23.2 |

Missed confirmed planets and candidates:

- 10812541 TCE 4 P=4.8485 d MES 12.8 (CANDIDATE): pass limit reached without match
- 9278575 TCE 1 P=502.2840 d MES 7.2 (CANDIDATE): no matching detection
- 5972334 TCE 3 P=0.7086 d MES 21.1 (CANDIDATE): pass limit reached without match
- 9410930 TCE 2 P=1.8556 d MES 8.7 (CONFIRMED): ephemeris wrong
- 10844823 TCE 1 P=362.1420 d MES 7.4 (CANDIDATE): no matching detection
- 2984990 TCE 1 P=3.7943 d MES 7.2 (CANDIDATE): no matching detection
- 4139816 TCE 4 P=7.8250 d MES 12.6 (CONFIRMED): pass limit reached without match
- 10665228 TCE 1 P=11.3258 d MES 7.5 (CANDIDATE): no matching detection
- 9513168 TCE 1 P=6.8537 d MES 7.5 (CANDIDATE): no matching detection
- 8677057 TCE 1 P=0.6946 d MES 7.3 (CANDIDATE): no matching detection
- 6029239 TCE 2 P=5.5183 d MES 7.6 (CANDIDATE): no matching detection
- 10790401 TCE 1 P=254.3410 d MES 7.3 (CANDIDATE): no matching detection
- 7303287 TCE 3 P=330.0660 d MES 8.5 (CONFIRMED): pass limit reached without match

## 3. Exactness checks

| pod | unit check (bit-exact gap filling) | GPU fold vs CPU | stars |
|---|---|---|---|
| kr49572943218-main05-rtx-3090-1-66039945 | pass | pass | 1667 |
| kr49572943218-main05-rtx-3090-2-66039999 | pass | pass | 1667 |
| kr49572943218-main05-rtx-3090-3-66040047 | pass | pass | 1667 |
| kr49572943218-main05-rtx-3090-4-66040081 | pass | pass | 1667 |
| kr49572943218-main05-rtx-3090-6-66040159 | pass | pass | 1667 |
| kr49572943218-main05-rtx-3090-7-66040201 | pass | pass | 1667 |

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 15.9 | 19.3 |
| Octave stitching, s (wall, shared CPUs) | 15.3 | 27.3 |
| kr_search, s (wall, incl. GPU wait) | 52.8 | 218.8 |
| whitening CPU, s | 4.0 | 5.1 |
| GPU fold, s (all passes) | 2.7 | 10.2 |
| wait for a GPU slot, s | 44.7 | 210.4 |
| search passes | 1.0 | 5.0 |
| Octave peak memory, MB | 139.0 | 144.0 |
| kr_search peak memory, MB | 264.0 | 336.0 |

GPU fold per pass: 2.21 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kr49572943218-main05-rtx-3090-1-66039945 | RTX_3090 | 0.216 | 1667 | 2.76 | 604 | 2.87 | 0.62 |
| kr49572943218-main05-rtx-3090-2-66039999 | RTX_3090 | 0.257 | 1667 | 2.4 | 695 | 2.57 | 0.66 |
| kr49572943218-main05-rtx-3090-3-66040047 | RTX_3090 | 0.281 | 1667 | 2.4 | 694 | 2.56 | 0.72 |
| kr49572943218-main05-rtx-3090-4-66040081 | RTX_3090 | 0.282 | 1667 | 2.25 | 742 | 2.36 | 0.67 |
| kr49572943218-main05-rtx-3090-6-66040159 | RTX_3090 | 0.298 | 1667 | 2.47 | 674 | 2.59 | 0.77 |
| kr49572943218-main05-rtx-3090-7-66040201 | RTX_3090 | 0.298 | 1667 | 2.54 | 655 | 2.66 | 0.79 |

Finished pods: 10,002 stars for $4.23 in 15.6 pod-hours: **$0.42 per 1,000 stars**, 641 stars per pod-hour.
Projection, one search pass: 200,000 stars $85 (312 pod-hours); 500,000 stars $211. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).

## 5. Detection statistics

Best MES >= 7.1: 43.5 % of 9,104 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 97.6 % of 876 stars with one.
Stars by number of detections (det 1): 0: 5,168, 1: 2,256, 2: 1,018, 3: 451, 4: 238, 5: 126, 6: 723.
Detections carried by a single event (MES without the largest event below 7.1): 8,599.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 1,188; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

10,377 detections; 1,882 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 6791604 | 0.52881 | 1.5 | 6890.5 | 2292 | 6841.6 |
| 3644542 | 478.75925 | 15.0 | 3119.9 | 3 | 1621.4 |
| 7222362 | 348.14087 | 10.5 | 1959.2 | 3 | 334.9 |
| 12257908 | 2.61598 | 6.0 | 1830.1 | 423 | 1809.7 |
| 9639265 | 0.50636 | 1.5 | 1801.3 | 2529 | 1787.5 |
| 9639265 | 0.50636 | 1.5 | 1673.0 | 2525 | 1665.7 |
| 11175495 | 2.19091 | 2.5 | 1616.3 | 584 | 1609.5 |
| 6522750 | 619.40372 | 3.5 | 1595.1 | 3 | 715.0 |
| 6522750 | 497.19036 | 3.5 | 1136.8 | 3 | 359.0 |
| 6522750 | 339.40210 | 12.0 | 903.4 | 3 | 611.9 |
| 6522750 | 105.09581 | 6.0 | 855.2 | 9 | 604.2 |
| 8479386 | 148.04491 | 2.5 | 845.3 | 5 | 508.4 |
| 8479386 | 384.83280 | 3.5 | 731.6 | 3 | 485.6 |
| 6521542 | 37.34274 | 2.5 | 699.3 | 3 | 501.4 |
| 10274244 | 218.85444 | 2.5 | 631.6 | 3 | 392.7 |
| 3449540 | 86.38385 | 2.0 | 616.2 | 3 | 358.9 |
| 10274244 | 396.84095 | 3.5 | 565.0 | 3 | 251.4 |
| 12257908 | 2.61598 | 6.0 | 562.0 | 396 | 550.6 |
| 5017058 | 5.80876 | 3.0 | 546.9 | 7 | 344.7 |
| 6449358 | 358.22311 | 3.5 | 448.4 | 3 | 307.7 |
