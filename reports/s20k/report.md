# Verification report: stage `s20k`

Generated 2026-12-15 10:29 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 20,000 stars. ok: 13,890, missing: 6,072, fail: 38.

Not ok, by stage or reason: `export` 27, `octave` 6, `download-list` 4, `download` 1.

Retry list: 6,110 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 20000 stars: ok 13890, missing 6072, fail 38; 1708 host 3450 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     3450       1064     30.8%     1068  31.0%
  first TCE of the star   1708        814     47.7%      815  47.7%
  later TCEs              1742        250     14.4%      253  14.5%
  DR25 MES [7.1,10)       1424        365     25.6%      369  25.9%
  DR25 MES [10,20)        1358        347     25.6%      350  25.8%
  DR25 MES >=20            668        352     52.7%      349  52.2%
  outcomes: recovered 1064, missing 994, no matching detection 688, pass limit reached without match 454, ephemeris wrong 156, harmonic only 92, fail 2
  later-pass recoveries whose MES without earlier masks is below the threshold: 4
```

2386 TCEs not recovered: `misses.txt`.
Among stars searched so far: 1064 of 2454 TCEs recovered (43.4 %).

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

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 10.6 | 39.8 |
| Octave stitching, s (wall, shared CPUs) | 19.1 | 38.3 |
| kr_search, s (wall, incl. GPU wait) | 64.9 | 266.6 |
| whitening CPU, s | 4.6 | 7.7 |
| GPU fold, s (all passes) | 3.5 | 11.4 |
| wait for a GPU slot, s | 54.4 | 256.3 |
| search passes | 2.0 | 5.0 |
| Octave peak memory, MB | 140.0 | 145.0 |
| kr_search peak memory, MB | 256.0 | 335.0 |

GPU fold per pass: 2.47 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kr49480458932-s20k-rtx-3090-0-65967277 | RTX_3090 | 0.153 | 2000 | 3.03 | 661 | 3.15 | 0.48 |
| kr49480458932-s20k-rtx-3090-1-65967307 | RTX_3090 | 0.183 | 1928 | 3.64 | 529 | 3.81 | 0.7 |
| kr49480458932-s20k-rtx-3090-2-65967335 | RTX_3090 | 0.223 | 2000 | 3.28 | 609 | 3.42 | 0.76 |
| kr49480458932-s20k-rtx-3090-3-65967363 | RTX_3090 | 0.215 | 2000 | 2.76 | 724 | 2.87 | 0.62 |
| kr49480458932-s20k-rtx-3090-4-65967393 | RTX_3090 | 0.269 | 2000 | 2.6 | 768 | 2.72 | 0.73 |
| kr49480458932-s20k-rtx-3090-5-65967434 | RTX_3090 | 0.294 | 2000 | 3.63 | 551 | 3.76 | 1.11 |
| kr49480458932-s20k-rtx-3090-6-65967458 | RTX_3090 | 0.296 | 2000 | 3.2 | 625 | 3.35 | 0.99 |

Finished pods: 13,928 stars for $5.39 in 23.1 pod-hours: **$0.39 per 1,000 stars**, 603 stars per pod-hour.
Projection, one search pass: 200,000 stars $77 (331 pod-hours); 500,000 stars $193. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).

## 5. Detection statistics

Best MES >= 7.1: 45.3 % of 12,666 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 98.4 % of 1,224 stars with one.
Stars by number of detections (det 1): 0: 6,942, 1: 3,252, 2: 1,450, 3: 689, 4: 352, 5: 163, 6: 1,042.
Detections carried by a single event (MES without the largest event below 7.1): 12,173.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 1,697; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

14,997 detections; 2,968 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 7743464 | 663.13162 | 12.5 | 6461.0 | 3 | 692.3 |
| 9083523 | 0.91843 | 3.0 | 5453.8 | 682 | 5313.1 |
| 9517991 | 358.50751 | 10.5 | 4871.2 | 3 | 1008.1 |
| 9164561 | 1.26704 | 2.0 | 3173.6 | 1003 | 3166.7 |
| 2447893 | 0.66162 | 1.5 | 2235.9 | 1867 | 2225.8 |
| 5792093 | 0.60059 | 1.5 | 1979.9 | 1814 | 1972.3 |
| 9517991 | 358.51432 | 15.0 | 1700.8 | 3 | 986.9 |
| 6191574 | 361.20353 | 3.0 | 1506.6 | 3 | 7.2 |
| 3730067 | 0.58816 | 1.5 | 1475.4 | 2162 | 1469.3 |
| 3730067 | 0.58816 | 1.5 | 1470.7 | 2166 | 1464.1 |
| 5606644 | 0.86197 | 1.5 | 1345.6 | 202 | 1332.9 |
| 4247023 | 47.19044 | 6.0 | 1232.6 | 3 | 259.1 |
| 6191574 | 378.85978 | 3.0 | 1139.1 | 3 | 10.6 |
| 2447893 | 0.66162 | 1.5 | 1124.3 | 1916 | 1117.1 |
| 10480952 | 370.32494 | 5.0 | 939.1 | 3 | 393.6 |
| 7339345 | 0.51933 | 1.5 | 888.3 | 2470 | 875.0 |
| 7339345 | 0.51933 | 1.5 | 886.4 | 2486 | 876.2 |
| 9083523 | 0.91890 | 3.0 | 875.1 | 323 | 827.1 |
| 7339345 | 0.51933 | 1.5 | 859.5 | 2474 | 850.8 |
| 7339345 | 0.51933 | 1.5 | 858.9 | 2477 | 848.2 |
