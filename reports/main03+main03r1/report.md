# Verification report: stage `main03+main03r1`

Generated 2026-12-15 18:25 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 20,000 stars. ok: 17,825, missing: 2,123, fail: 52.

Not ok, by stage or reason: `export` 26, `search` 11, `octave` 9, `download-list` 6.

Retry list: 2,175 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 20000 stars: ok 17825, missing 2123, fail 52; 1725 host 3276 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     3276       1337     40.8%     1355  41.4%
  first TCE of the star   1725       1045     60.6%     1059  61.4%
  later TCEs              1551        292     18.8%      296  19.1%
  DR25 MES [7.1,10)       1357        443     32.6%      454  33.5%
  DR25 MES [10,20)        1242        443     35.7%      448  36.1%
  DR25 MES >=20            677        451     66.6%      453  66.9%
  outcomes: recovered 1337, no matching detection 806, pass limit reached without match 526, missing 336, ephemeris wrong 172, harmonic only 95, fail 4
  later-pass recoveries whose MES without earlier masks is below the threshold: 5
```

1939 TCEs not recovered: `misses.txt`.
Among stars searched so far: 1337 of 2936 TCEs recovered (45.5 %).

| DR25 disposition of the TCE (searched stars) | recovered | of | % |
|---|---|---|---|
| confirmed | 237 | 238 | 99.6 |
| candidate | 110 | 118 | 93.2 |
| false positive | 382 | 436 | 87.6 |
| not a koi | 608 | 2144 | 28.4 |

Missed confirmed planets and candidates:

- 10515564 TCE 1 P=5.0487 d MES 7.1 (CANDIDATE): no matching detection
- 9532603 TCE 1 P=14.5556 d MES 7.6 (CANDIDATE): no matching detection
- 8527297 TCE 3 P=0.5873 d MES 9.2 (CANDIDATE): ephemeris wrong
- 9579641 TCE 3 P=3.4359 d MES 7.4 (CANDIDATE): no matching detection
- 11187972 TCE 1 P=37.4651 d MES 7.4 (CANDIDATE): no matching detection
- 6278670 TCE 2 P=89.9457 d MES 8.6 (CANDIDATE): pass limit reached without match
- 9084569 TCE 2 P=395.1200 d MES 10.0 (CANDIDATE): no matching detection
- 11350634 TCE 1 P=278.3900 d MES 7.1 (CANDIDATE): no matching detection
- 9941662 TCE 2 P=1.7636 d MES 28.4 (CONFIRMED): ephemeris wrong

## 3. Exactness checks

| pod | unit check (bit-exact gap filling) | GPU fold vs CPU | stars |
|---|---|---|---|
| kr49528594372-main03-rtx-3080-0-66005648 | pass | pass | 2000 |
| kr49528594372-main03-rtx-3080-1-66005689 | pass | pass | 2000 |
| kr49528594372-main03-rtx-3090-0-66005560 | pass | pass | 2000 |
| kr49528594372-main03-rtx-3090-1-66005594 | pass | pass | 2000 |
| kr49528594372-main03-rtx-4080-0-66005869 | pass | pass | 2000 |
| kr49528594372-main03-rtx-a4000-0-66005742 | pass | pass | 2000 |
| kr49528594372-main03-rtx-a4000-1-66005960 | pass | pass | 2000 |
| kr49577392639-main03r1-rtx-3090-1-66040805 | pass | pass | 1069 |
| kr49577392639-main03r1-rtx-3090-2-66040841 | pass | pass | 1069 |
| kr49577392639-main03r1-rtx-3090-3-66040897 | pass | pass | 1069 |
| kr49577392639-main03r1-rtx-3090-4-66040958 | pass | pass | 1069 |
| kr49577392639-main03r1-rtx-3090-5-66041007 | pass | pass | 1068 |
| kr49577392639-main03r1-rtx-a4000-0-66041048 | pass | pass | 1068 |

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 9.7 | 56.3 |
| Octave stitching, s (wall, shared CPUs) | 18.7 | 44.7 |
| kr_search, s (wall, incl. GPU wait) | 60.8 | 289.5 |
| whitening CPU, s | 4.2 | 7.8 |
| GPU fold, s (all passes) | 4.1 | 12.5 |
| wait for a GPU slot, s | 49.2 | 279.2 |
| search passes | 1.0 | 5.0 |
| Octave peak memory, MB | 140.0 | 146.0 |
| kr_search peak memory, MB | 255.0 | 333.0 |

GPU fold per pass: 2.83 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kr49528594372-main03-rtx-3080-0-66005648 | RTX_3080 | 0.116 | 1886 | 3.62 | 521 | 3.77 | 0.44 |
| kr49528594372-main03-rtx-3080-1-66005689 | RTX_3080 | 0.151 | 1482 | 3.62 | 410 | 3.73 | 0.56 |
| kr49528594372-main03-rtx-3090-0-66005560 | RTX_3090 | 0.153 | 2000 | 3.03 | 660 | 3.17 | 0.48 |
| kr49528594372-main03-rtx-3090-1-66005594 | RTX_3090 | 0.202 | 2000 | 3.55 | 563 | 3.67 | 0.74 |
| kr49528594372-main03-rtx-4080-0-66005869 | RTX_4080 | 0.254 | 2000 | 2.22 | 900 | 2.35 | 0.6 |
| kr49528594372-main03-rtx-a4000-0-66005742 | RTX_A4000 | 0.095 | 625 | 3.69 | 169 | 3.81 | 0.36 |
| kr49528594372-main03-rtx-a4000-1-66005960 | RTX_A4000 | 0.295 | 1507 | 3.64 | 414 | 3.84 | 1.13 |
| kr49577392639-main03r1-rtx-3090-1-66040805 | RTX_3090 | 0.201 | 1069 | 1.62 | 662 | 1.79 | 0.36 |
| kr49577392639-main03r1-rtx-3090-2-66040841 | RTX_3090 | 0.215 | 1069 | 1.69 | 632 | 1.8 | 0.39 |
| kr49577392639-main03r1-rtx-3090-3-66040897 | RTX_3090 | 0.281 | 1069 | 1.39 | 769 | 1.5 | 0.42 |
| kr49577392639-main03r1-rtx-3090-4-66040958 | RTX_3090 | 0.245 | 1069 | 1.49 | 718 | 1.63 | 0.4 |
| kr49577392639-main03r1-rtx-3090-5-66041007 | RTX_3090 | 0.298 | 1068 | 1.53 | 698 | 1.64 | 0.49 |
| kr49577392639-main03r1-rtx-a4000-0-66041048 | RTX_A4000 | 0.295 | 1068 | 2.51 | 425 | 2.62 | 0.77 |

Finished pods: 17,912 stars for $7.15 in 35.3 pod-hours: **$0.40 per 1,000 stars**, 507 stars per pod-hour.
Projection, one search pass: 200,000 stars $80 (395 pod-hours); 500,000 stars $200. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).

## 5. Detection statistics

Best MES >= 7.1: 45.4 % of 16,286 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 98.2 % of 1,539 stars with one.
Stars by number of detections (det 1): 0: 8,926, 1: 4,164, 2: 1,805, 3: 915, 4: 451, 5: 253, 6: 1,311.
Detections carried by a single event (MES without the largest event below 7.1): 15,764.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 2,147; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

19,307 detections; 3,770 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 10550657 | 227.57467 | 2.5 | 2113.1 | 3 | 13.0 |
| 5282464 | 0.99280 | 1.5 | 2101.1 | 924 | 2055.2 |
| 5282464 | 0.99279 | 1.5 | 2074.9 | 914 | 2043.0 |
| 5632781 | 121.27739 | 9.0 | 1443.0 | 3 | 1087.4 |
| 10550657 | 28.30860 | 2.0 | 1308.6 | 3 | 61.7 |
| 6213131 | 0.56142 | 1.5 | 1228.7 | 1857 | 1190.3 |
| 6864859 | 163.62136 | 4.5 | 1087.0 | 3 | 441.4 |
| 6864859 | 163.40701 | 3.5 | 1083.2 | 3 | 916.9 |
| 11154110 | 0.52966 | 1.5 | 909.2 | 1526 | 893.9 |
| 2577756 | 0.87036 | 2.0 | 789.7 | 1455 | 781.9 |
| 11923819 | 475.63291 | 15.0 | 656.5 | 3 | 435.9 |
| 5785551 | 0.53337 | 1.5 | 651.1 | 1748 | 649.1 |
| 5785551 | 0.53337 | 1.5 | 649.8 | 1749 | 645.5 |
| 11923819 | 475.04033 | 15.0 | 637.1 | 3 | 433.4 |
| 8868650 | 4.44765 | 12.0 | 635.1 | 268 | 628.2 |
| 9489411 | 3.34504 | 4.5 | 627.7 | 360 | 611.6 |
| 5785551 | 0.53337 | 1.5 | 627.3 | 1745 | 621.2 |
| 5785551 | 0.53337 | 1.5 | 616.6 | 1757 | 614.0 |
| 9489411 | 3.34349 | 3.5 | 571.6 | 146 | 517.2 |
| 6836140 | 0.97545 | 1.5 | 557.9 | 1297 | 546.8 |
