# Verification report: stage `s20k`

Generated 2026-12-15 13:52 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 20,000 stars. ok: 18,343, missing: 1,072, fail: 585.

Not ok, by stage or reason: `download-list` 512, `export` 32, `download` 28, `octave` 9, `search` 4.

Retry list: 1,657 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 20000 stars: ok 18343, missing 1072, fail 585; 1708 host 3450 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     3450       1366     39.6%     1373  39.8%
  first TCE of the star   1708       1044     61.1%     1049  61.4%
  later TCEs              1742        322     18.5%      324  18.6%
  DR25 MES [7.1,10)       1424        468     32.9%      472  33.1%
  DR25 MES [10,20)        1358        435     32.0%      438  32.3%
  DR25 MES >=20            668        463     69.3%      463  69.3%
  outcomes: recovered 1366, no matching detection 898, pass limit reached without match 606, ephemeris wrong 213, missing 163, harmonic only 114, fail 90
  later-pass recoveries whose MES without earlier masks is below the threshold: 5
```

2084 TCEs not recovered: `misses.txt`.
Among stars searched so far: 1366 of 3197 TCEs recovered (42.7 %).

## 3. Exactness checks

| pod | unit check (bit-exact gap filling) | GPU fold vs CPU | stars |
|---|---|---|---|
| kr49480458932-s20k-rtx-3090-0-65967277 | pass | pass | 2000 |
| kr49480458932-s20k-rtx-3090-1-65967307 | pass | pass | 2000 |
| kr49480458932-s20k-rtx-3090-2-65967335 | pass | pass | 2000 |
| kr49480458932-s20k-rtx-3090-3-65967363 | pass | pass | 2000 |
| kr49480458932-s20k-rtx-3090-4-65967393 | pass | pass | 2000 |
| kr49480458932-s20k-rtx-3090-5-65967434 | pass | pass | 2000 |
| kr49480458932-s20k-rtx-3090-6-65967458 | pass | pass | 2000 |
| kr49518817206-s20k-rtx-3090-0-65998288 | pass | pass | 1000 |
| kr49518817206-s20k-rtx-3090-1-65998329 | pass | pass | 1000 |
| kr49518817206-s20k-rtx-3090-2-65998450 | pass | pass | 1000 |
| kr49518817206-s20k-rtx-a4000-0-65998413 | pass | pass | 1000 |
| kr49518817206-s20k-rtx-a4000-1-65998502 | pass | pass | 1000 |

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 6.5 | 38.5 |
| Octave stitching, s (wall, shared CPUs) | 19.3 | 38.1 |
| kr_search, s (wall, incl. GPU wait) | 68.4 | 293.3 |
| whitening CPU, s | 5.1 | 7.5 |
| GPU fold, s (all passes) | 4.4 | 12.2 |
| wait for a GPU slot, s | 57.6 | 282.2 |
| search passes | 1.0 | 5.0 |
| Octave peak memory, MB | 140.0 | 145.0 |
| kr_search peak memory, MB | 256.0 | 334.0 |

GPU fold per pass: 2.68 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kr49480458932-s20k-rtx-3090-0-65967277 | RTX_3090 | 0.153 | 2000 | 3.03 | 661 | 3.15 | 0.48 |
| kr49480458932-s20k-rtx-3090-1-65967307 | RTX_3090 | 0.183 | 1928 | 3.64 | 529 | 3.81 | 0.7 |
| kr49480458932-s20k-rtx-3090-2-65967335 | RTX_3090 | 0.223 | 2000 | 3.28 | 609 | 3.42 | 0.76 |
| kr49480458932-s20k-rtx-3090-3-65967363 | RTX_3090 | 0.215 | 2000 | 2.76 | 724 | 2.87 | 0.62 |
| kr49480458932-s20k-rtx-3090-4-65967393 | RTX_3090 | 0.269 | 2000 | 2.6 | 768 | 2.72 | 0.73 |
| kr49480458932-s20k-rtx-3090-5-65967434 | RTX_3090 | 0.294 | 2000 | 3.63 | 551 | 3.76 | 1.11 |
| kr49480458932-s20k-rtx-3090-6-65967458 | RTX_3090 | 0.296 | 2000 | 3.2 | 625 | 3.35 | 0.99 |
| kr49518817206-s20k-rtx-3090-0-65998288 | RTX_3090 | 0.187 | 1000 | 0.65 | 1550 | 0.79 | 0.15 |
| kr49518817206-s20k-rtx-3090-1-65998329 | RTX_3090 | 0.201 | 1000 | 1.56 | 641 | 1.68 | 0.34 |
| kr49518817206-s20k-rtx-3090-2-65998450 | RTX_3090 | 0.223 | 1000 | 1.68 | 595 | 1.79 | 0.4 |
| kr49518817206-s20k-rtx-a4000-0-65998413 | RTX_A4000 | 0.113 | 1000 | 2.83 | 353 | 2.96 | 0.33 |
| kr49518817206-s20k-rtx-a4000-1-65998502 | RTX_A4000 | 0.175 | 1000 | 2.98 | 336 | 3.13 | 0.55 |

Finished pods: 18,928 stars for $7.16 in 33.4 pod-hours: **$0.38 per 1,000 stars**, 566 stars per pod-hour.
Projection, one search pass: 200,000 stars $76 (353 pod-hours); 500,000 stars $189. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).

## 5. Detection statistics

Best MES >= 7.1: 44.9 % of 16,751 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 98.2 % of 1,592 stars with one.
Stars by number of detections (det 1): 0: 9,260, 1: 4,226, 2: 1,923, 3: 902, 4: 457, 5: 214, 6: 1,361.
Detections carried by a single event (MES without the largest event below 7.1): 15,940.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 2,207; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

19,635 detections; 3,875 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 7743464 | 663.13162 | 12.5 | 6461.0 | 3 | 692.3 |
| 8895336 | 1.43569 | 2.5 | 5713.1 | 809 | 5585.1 |
| 9083523 | 0.91843 | 3.0 | 5453.8 | 682 | 5313.1 |
| 9517991 | 358.50751 | 10.5 | 4871.2 | 3 | 1008.1 |
| 9851944 | 1.08196 | 3.5 | 3746.8 | 952 | 3734.0 |
| 7766185 | 0.83546 | 2.5 | 3262.0 | 1532 | 3227.7 |
| 9164561 | 1.26704 | 2.0 | 3173.6 | 1003 | 3166.7 |
| 7766185 | 0.83546 | 2.0 | 2978.5 | 1500 | 2943.7 |
| 12785282 | 0.78875 | 1.5 | 2398.7 | 1491 | 2388.7 |
| 2447893 | 0.66162 | 1.5 | 2235.9 | 1867 | 2225.8 |
| 5792093 | 0.60059 | 1.5 | 1979.9 | 1814 | 1972.3 |
| 9517991 | 358.51432 | 15.0 | 1700.8 | 3 | 986.9 |
| 12785282 | 0.78875 | 1.5 | 1513.8 | 1434 | 1507.1 |
| 6191574 | 361.20353 | 3.0 | 1506.6 | 3 | 7.2 |
| 3730067 | 0.58816 | 1.5 | 1475.4 | 2162 | 1469.3 |
| 3730067 | 0.58816 | 1.5 | 1470.7 | 2166 | 1464.1 |
| 5606644 | 0.86197 | 1.5 | 1345.6 | 202 | 1332.9 |
| 4247023 | 47.19044 | 6.0 | 1232.6 | 3 | 259.1 |
| 6191574 | 378.85978 | 3.0 | 1139.1 | 3 | 10.6 |
| 2447893 | 0.66162 | 1.5 | 1124.3 | 1916 | 1117.1 |
