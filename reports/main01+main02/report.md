# Verification report: stage `main01+main02`

Generated 2026-12-15 14:47 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 40,000 stars. missing: 22,584, ok: 17,386, fail: 30.

Not ok, by stage or reason: `export` 26, `octave` 3, `download-list` 1.

Retry list: 22,614 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 40000 stars: missing 22584, ok 17386, fail 30; 3433 host 6865 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     6865       1274     18.6%     1286  18.7%
  first TCE of the star   3433        993     28.9%     1002  29.2%
  later TCEs              3432        281      8.2%      284   8.3%
  DR25 MES [7.1,10)       2852        424     14.9%      431  15.1%
  DR25 MES [10,20)        2660        437     16.4%      441  16.6%
  DR25 MES >=20           1353        413     30.5%      414  30.6%
  outcomes: missing 3949, recovered 1274, no matching detection 784, pass limit reached without match 556, ephemeris wrong 194, harmonic only 108
  later-pass recoveries whose MES without earlier masks is below the threshold: 6
```

5591 TCEs not recovered: `misses.txt`.
Among stars searched so far: 1274 of 2916 TCEs recovered (43.7 %).

| DR25 disposition of the TCE (searched stars) | recovered | of | % |
|---|---|---|---|
| confirmed | 207 | 207 | 100.0 |
| candidate | 97 | 99 | 98.0 |
| false positive | 390 | 460 | 84.8 |
| not a koi | 580 | 2150 | 27.0 |

Missed confirmed planets and candidates:

- 11296205 TCE 1 P=379.6740 d MES 7.2 (CANDIDATE): no matching detection
- 3110177 TCE 1 P=3.3990 d MES 7.7 (CANDIDATE): no matching detection

## 3. Exactness checks

| pod | unit check (bit-exact gap filling) | GPU fold vs CPU | stars |
|---|---|---|---|
| kr49519746721-main01-rtx-3090-1-65999012 | pass | pass | 2000 |
| kr49519746721-main01-rtx-3090-3-65999100 | pass | pass | 2000 |
| kr49519746721-main01-rtx-3090-5-65999197 | pass | pass | 2000 |
| kr49519746721-main01-rtx-a4000-0-65999239 | pass | pass | 2000 |
| kr49519746721-main01-rtx-a4000-1-65999270 | not run | not run | ? |
| kr49521440782-main02-rtx-3090-0-66000202 | pass | pass | 2000 |
| kr49521440782-main02-rtx-3090-2-66000286 | pass | pass | 2000 |
| kr49521440782-main02-rtx-3090-3-66000322 | pass | pass | 2000 |
| kr49521440782-main02-rtx-3090-4-66000583 | pass | pass | 2000 |
| kr49521440782-main02-rtx-4070-ti-0-66000546 | pass | pass | 2000 |
| kr49521440782-main02-rtx-a4000-0-66000347 | not run | not run | ? |
| kr49521440782-main02-rtx-a4000-1-66000392 | not run | not run | ? |

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 11.3 | 19.4 |
| Octave stitching, s (wall, shared CPUs) | 16.8 | 31.5 |
| kr_search, s (wall, incl. GPU wait) | 60.3 | 259.7 |
| whitening CPU, s | 4.3 | 6.0 |
| GPU fold, s (all passes) | 4.0 | 11.2 |
| wait for a GPU slot, s | 50.6 | 249.8 |
| search passes | 1.0 | 5.0 |
| Octave peak memory, MB | 139.0 | 144.0 |
| kr_search peak memory, MB | 305.0 | 335.0 |

GPU fold per pass: 2.33 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kr49519746721-main01-rtx-3090-1-65999012 | RTX_3090 | 0.215 | 2000 | 2.88 | 695 | 2.99 | 0.64 |
| kr49519746721-main01-rtx-3090-3-65999100 | RTX_3090 | 0.257 | 2000 | 2.98 | 672 | 3.11 | 0.8 |
| kr49519746721-main01-rtx-3090-5-65999197 | RTX_3090 | 0.281 | 2000 | 2.45 | 818 | 2.59 | 0.73 |
| kr49519746721-main01-rtx-a4000-0-65999239 | RTX_A4000 | 0.175 | 1416 | 3.64 | 389 | 3.75 | 0.66 |
| kr49519746721-main01-rtx-a4000-1-65999270 | RTX_A4000 | 0.228 | 0 | running | - | - | - |
| kr49521440782-main02-rtx-3090-0-66000202 | RTX_3090 | 0.214 | 2000 | 3.39 | 589 | 3.51 | 0.75 |
| kr49521440782-main02-rtx-3090-2-66000286 | RTX_3090 | 0.216 | 2000 | 3.13 | 639 | 3.25 | 0.7 |
| kr49521440782-main02-rtx-3090-3-66000322 | RTX_3090 | 0.282 | 2000 | 2.56 | 781 | 2.7 | 0.76 |
| kr49521440782-main02-rtx-3090-4-66000583 | RTX_3090 | 0.281 | 2000 | 2.81 | 711 | 2.98 | 0.84 |
| kr49521440782-main02-rtx-4070-ti-0-66000546 | RTX_4070_Ti | 0.161 | 2000 | 2.61 | 765 | 2.78 | 0.45 |
| kr49521440782-main02-rtx-a4000-0-66000347 | RTX_A4000 | 0.228 | 0 | running | - | - | - |
| kr49521440782-main02-rtx-a4000-1-66000392 | RTX_A4000 | 0.228 | 0 | running | - | - | - |

Finished pods: 17,416 stars for $6.32 in 27.6 pod-hours: **$0.36 per 1,000 stars**, 630 stars per pod-hour.
Projection, one search pass: 200,000 stars $73 (317 pod-hours); 500,000 stars $182. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).

## 5. Detection statistics

Best MES >= 7.1: 45.0 % of 15,932 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 98.2 % of 1,454 stars with one.
Stars by number of detections (det 1): 0: 8,786, 1: 4,012, 2: 1,807, 3: 864, 4: 414, 5: 229, 6: 1,274.
Detections carried by a single event (MES without the largest event below 7.1): 15,341.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 2,018; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

18,645 detections; 3,503 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 10661783 | 1.23135 | 3.5 | 5040.6 | 906 | 5001.6 |
| 4647652 | 1.06483 | 3.0 | 4999.3 | 997 | 4987.6 |
| 5475624 | 1.06984 | 3.5 | 4306.7 | 1009 | 4280.2 |
| 8311255 | 0.57911 | 1.5 | 3967.5 | 2102 | 3945.6 |
| 3439031 | 47.62578 | 3.5 | 2651.6 | 13 | 1889.5 |
| 3439031 | 71.43601 | 2.0 | 2478.6 | 8 | 1646.1 |
| 10661783 | 1.23135 | 3.5 | 2087.2 | 1011 | 2069.9 |
| 8311255 | 0.57912 | 1.5 | 1298.5 | 1917 | 1273.5 |
| 5878081 | 0.59116 | 1.5 | 1280.2 | 286 | 1255.2 |
| 4554004 | 0.74259 | 1.5 | 1174.8 | 220 | 1160.6 |
| 8242493 | 0.56657 | 1.5 | 1028.6 | 2271 | 1020.2 |
| 8242493 | 0.56657 | 1.5 | 1020.1 | 2266 | 1012.4 |
| 7257373 | 36.67799 | 5.0 | 902.4 | 3 | 16.2 |
| 6606591 | 378.42228 | 3.0 | 889.5 | 3 | 134.3 |
| 11913071 | 71.23453 | 2.5 | 863.1 | 4 | 451.8 |
| 11913071 | 71.20873 | 2.5 | 847.1 | 14 | 428.9 |
| 6128248 | 0.58348 | 1.5 | 752.8 | 2195 | 748.0 |
| 6128248 | 0.58349 | 1.5 | 741.6 | 2200 | 736.9 |
| 5394544 | 0.86395 | 1.5 | 738.0 | 1421 | 736.4 |
| 7697065 | 0.54553 | 1.5 | 735.0 | 2336 | 729.9 |
