# Verification report: stage `main03`

Generated 2026-12-15 15:27 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 20,000 stars. ok: 11,451, missing: 8,500, fail: 49.

Not ok, by stage or reason: `search` 25, `export` 17, `octave` 6, `download-list` 1.

Retry list: 8,549 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 20000 stars: ok 11451, missing 8500, fail 49; 1725 host 3276 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     3276        877     26.8%      887  27.1%
  first TCE of the star   1725        687     39.8%      693  40.2%
  later TCEs              1551        190     12.3%      194  12.5%
  DR25 MES [7.1,10)       1357        300     22.1%      304  22.4%
  DR25 MES [10,20)        1242        294     23.7%      298  24.0%
  DR25 MES >=20            677        283     41.8%      285  42.1%
  outcomes: missing 1356, recovered 877, no matching detection 517, pass limit reached without match 346, ephemeris wrong 114, harmonic only 61, fail 5
  later-pass recoveries whose MES without earlier masks is below the threshold: 4
```

2399 TCEs not recovered: `misses.txt`.
Among stars searched so far: 877 of 1915 TCEs recovered (45.8 %).

| DR25 disposition of the TCE (searched stars) | recovered | of | % |
|---|---|---|---|
| confirmed | 153 | 154 | 99.4 |
| candidate | 66 | 70 | 94.3 |
| false positive | 239 | 278 | 86.0 |
| not a koi | 419 | 1413 | 29.7 |

Missed confirmed planets and candidates:

- 10515564 TCE 1 P=5.0487 d MES 7.1 (CANDIDATE): no matching detection
- 9532603 TCE 1 P=14.5556 d MES 7.6 (CANDIDATE): no matching detection
- 8527297 TCE 3 P=0.5873 d MES 9.2 (CANDIDATE): ephemeris wrong
- 9579641 TCE 3 P=3.4359 d MES 7.4 (CANDIDATE): no matching detection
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

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 9.6 | 64.4 |
| Octave stitching, s (wall, shared CPUs) | 21.3 | 54.1 |
| kr_search, s (wall, incl. GPU wait) | 57.7 | 286.7 |
| whitening CPU, s | 5.5 | 9.4 |
| GPU fold, s (all passes) | 4.1 | 13.1 |
| wait for a GPU slot, s | 44.4 | 273.2 |
| search passes | 1.0 | 5.0 |
| Octave peak memory, MB | 140.0 | 146.0 |
| kr_search peak memory, MB | 254.0 | 316.0 |

GPU fold per pass: 3.01 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kr49528594372-main03-rtx-3080-0-66005648 | RTX_3080 | 0.116 | 1886 | 3.62 | 521 | 3.77 | 0.44 |
| kr49528594372-main03-rtx-3080-1-66005689 | RTX_3080 | 0.151 | 1482 | 3.62 | 410 | 3.73 | 0.56 |
| kr49528594372-main03-rtx-3090-0-66005560 | RTX_3090 | 0.153 | 2000 | 3.03 | 660 | 3.17 | 0.48 |
| kr49528594372-main03-rtx-3090-1-66005594 | RTX_3090 | 0.202 | 2000 | 3.55 | 563 | 3.67 | 0.74 |
| kr49528594372-main03-rtx-4080-0-66005869 | RTX_4080 | 0.254 | 2000 | 2.22 | 900 | 2.35 | 0.6 |
| kr49528594372-main03-rtx-a4000-0-66005742 | RTX_A4000 | 0.095 | 625 | 3.69 | 169 | 3.81 | 0.36 |
| kr49528594372-main03-rtx-a4000-1-66005960 | RTX_A4000 | 0.295 | 1507 | 3.64 | 414 | 3.84 | 1.13 |

Finished pods: 11,500 stars for $4.32 in 24.3 pod-hours: **$0.38 per 1,000 stars**, 472 stars per pod-hour.
Projection, one search pass: 200,000 stars $75 (423 pod-hours); 500,000 stars $188. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).

## 5. Detection statistics

Best MES >= 7.1: 45.2 % of 10,450 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 98.5 % of 1,001 stars with one.
Stars by number of detections (det 1): 0: 5,739, 1: 2,614, 2: 1,168, 3: 584, 4: 305, 5: 171, 6: 870.
Detections carried by a single event (MES without the largest event below 7.1): 10,293.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 1,375; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

12,622 detections; 2,477 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 5282464 | 0.99280 | 1.5 | 2101.1 | 924 | 2055.2 |
| 5282464 | 0.99279 | 1.5 | 2074.9 | 914 | 2043.0 |
| 6213131 | 0.56142 | 1.5 | 1228.7 | 1857 | 1190.3 |
| 2577756 | 0.87036 | 2.0 | 789.7 | 1455 | 781.9 |
| 11923819 | 475.63291 | 15.0 | 656.5 | 3 | 435.9 |
| 11923819 | 475.04033 | 15.0 | 637.1 | 3 | 433.4 |
| 9489411 | 3.34504 | 4.5 | 627.7 | 360 | 611.6 |
| 9489411 | 3.34349 | 3.5 | 571.6 | 146 | 517.2 |
| 6213131 | 0.56148 | 1.5 | 554.0 | 1941 | 530.2 |
| 9489411 | 3.34229 | 3.5 | 514.6 | 160 | 495.7 |
| 9392331 | 0.52352 | 1.5 | 472.2 | 1802 | 466.7 |
| 9392331 | 0.52352 | 1.5 | 472.0 | 1792 | 467.5 |
| 5983351 | 0.64237 | 1.5 | 444.3 | 1163 | 440.7 |
| 5983351 | 0.64237 | 1.5 | 441.4 | 1168 | 437.0 |
| 10711646 | 0.73765 | 1.5 | 424.7 | 1720 | 421.4 |
| 10817620 | 202.92218 | 3.5 | 413.1 | 3 | 32.1 |
| 7871200 | 0.72871 | 1.5 | 397.1 | 1756 | 394.4 |
| 7871200 | 0.72872 | 1.5 | 389.7 | 1762 | 388.0 |
| 9392331 | 0.52352 | 1.5 | 388.6 | 1812 | 384.4 |
| 9392331 | 0.52352 | 1.5 | 387.0 | 1801 | 382.5 |
