# Verification report: stage `p10kb+vbench+p10kd`

Generated 2026-12-14 10:06 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 10,000 stars. ok: 5,799, fail: 3,649, missing: 552.

Not ok, by stage or reason: `download-list` 2097, `download` 1545, `export` 6, `octave` 1.

Retry list: 4,201 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 10000 stars: ok 5799, fail 3649, missing 552; 860 host 1696 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     1696        426     25.1%      434  25.6%
  first TCE of the star    860        321     37.3%      325  37.8%
  later TCEs               836        105     12.6%      109  13.0%
  DR25 MES [7.1,10)        674        135     20.0%      138  20.5%
  DR25 MES [10,20)         688        136     19.8%      139  20.2%
  DR25 MES >=20            334        155     46.4%      157  47.0%
  outcomes: fail 596, recovered 426, no matching detection 310, pass limit reached without match 190, missing 76, ephemeris wrong 70, harmonic only 28
  later-pass recoveries whose MES without earlier masks is below the threshold: 2
```

1270 TCEs not recovered: `misses.txt`.
Among stars searched so far: 426 of 1024 TCEs recovered (41.6 %).

## 3. Exactness checks

| pod | unit check (bit-exact gap filling) | GPU fold vs CPU | stars |
|---|---|---|---|
| kepler-pilot-p10kb-0-f1gdhqio21w51z | pass | pass | 1000 |
| kepler-pilot-p10kb-1-xg9h7womn41i78 | pass | pass | 1000 |
| kepler-pilot-p10kb-2-g7hacdxfdgwy5j | pass | pass | 1000 |
| kepler-pilot-p10kb-3-rmn52ffnzzcngm | not run | pass | ? |
| kepler-pilot-p10kb-6-haik8r970wqaal | pass | pass | 1000 |
| kepler-pilot-p10kb-7-a54n4c1dyvgzx7 | pass | pass | 1000 |
| kepler-p10kd-rtx-3090-0-65764438 | pass | pass | 1905 |
| kepler-p10kd-rtx-3090-1-65764474 | pass | pass | 1904 |
| kepler-p10kd-rtx-3090-2-65764514 | pass | pass | 1904 |
| kepler-p10kd-rtx-3090-3-65764561 | pass | pass | 1904 |
| kepler-vbench-rtx-3090-65733676 | pass | pass | 667 |
| kepler-vbench-rtx-4090-65733712 | pass | pass | 666 |
| kepler-vbench-rtx-a4000-65733616 | pass | pass | 667 |

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

Comparison with `in/compare` (best detection per star; MES within 1e-4, period within 1e-6): **105 identical, 1 different**.

| KIC | MES | period | MES (reference) | period (reference) |
|---|---|---|---|---|
| 8823426 | 33.2473 | 1.506515 | 33.2976 | 1.506515 |

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 26.2 | 67.2 |
| Octave stitching, s (wall, shared CPUs) | 46.5 | 111.3 |
| kr_search, s (wall, incl. GPU wait) | 28.6 | 176.9 |
| whitening CPU, s | 4.4 | 6.6 |
| GPU fold, s (all passes) | 6.1 | 25.2 |
| wait for a GPU slot, s | 13.2 | 154.7 |
| search passes | 1.0 | 5.0 |
| Octave peak memory, MB | 134.0 | 142.0 |
| kr_search peak memory, MB | 288.0 | 331.0 |

GPU fold per pass: 5.33 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kepler-pilot-p10kb-0-f1gdhqio21w51z | NVIDIA RTX A4000 | 0.17 | 20 | running | - | - | - |
| kepler-pilot-p10kb-1-xg9h7womn41i78 | NVIDIA GeForce RTX 3090 | 0.5 | 19 | running | - | - | - |
| kepler-pilot-p10kb-2-g7hacdxfdgwy5j | NVIDIA RTX A4000 | 0.17 | 6 | running | - | - | - |
| kepler-pilot-p10kb-3-rmn52ffnzzcngm | NVIDIA GeForce RTX 3090 | 0.22 | 0 | running | - | - | - |
| kepler-pilot-p10kb-6-haik8r970wqaal | NVIDIA RTX A4000 | 0.25 | 877 | 3.39 | 259 | 3.48 | 0.87 |
| kepler-pilot-p10kb-7-a54n4c1dyvgzx7 | NVIDIA RTX A4000 | 0.25 | 601 | 3.29 | 182 | 3.39 | 0.85 |
| kepler-p10kd-rtx-3090-0-65764438 | RTX_3090 | 0.139 | 1415 | 3.13 | 453 | 3.25 | 0.45 |
| kepler-p10kd-rtx-3090-1-65764474 | RTX_3090 | 0.166 | 1904 | 0.47 | 4070 | 0.65 | 0.11 |
| kepler-p10kd-rtx-3090-2-65764514 | RTX_3090 | 0.166 | 1904 | 0.4 | 4757 | 0.67 | 0.11 |
| kepler-p10kd-rtx-3090-3-65764561 | RTX_3090 | 0.216 | 1842 | 3.12 | 591 | 3.23 | 0.7 |
| kepler-vbench-rtx-3090-65733676 | RTX_3090 | 0.153 | 365 | 0.78 | 465 | 1.0 | 0.15 |
| kepler-vbench-rtx-4090-65733712 | RTX_4090 | 0.31 | 324 | 0.8 | 404 | 0.96 | 0.3 |
| kepler-vbench-rtx-a4000-65733616 | RTX_A4000 | 0.109 | 177 | 0.79 | 223 | 0.92 | 0.1 |

Finished pods: 9,409 stars for $3.64 in 17.6 pod-hours: **$0.39 per 1,000 stars**, 536 stars per pod-hour.
Projection, one search pass: 200,000 stars $77 (373 pod-hours); 500,000 stars $193. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).

## 5. Detection statistics

Best MES >= 7.1: 44.2 % of 5,292 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 98.4 % of 507 stars with one.
Stars by number of detections (det 1): 0: 2,961, 1: 1,320, 2: 563, 3: 254, 4: 152, 5: 89, 6: 460.
Detections carried by a single event (MES without the largest event below 7.1): 5,121.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 693; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

6,328 detections; 1,254 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 5785586 | 0.91925 | 1.5 | 1124.9 | 1314 | 1118.7 |
| 5785586 | 0.91925 | 1.5 | 1111.1 | 1310 | 1103.9 |
| 4241946 | 0.56877 | 1.5 | 726.0 | 2198 | 722.7 |
| 4241946 | 0.56877 | 1.5 | 725.1 | 2198 | 722.5 |
| 4544587 | 237.86754 | 7.5 | 684.3 | 3 | 368.4 |
| 10389982 | 0.88800 | 1.5 | 658.7 | 585 | 642.5 |
| 10389982 | 0.88801 | 1.5 | 656.9 | 591 | 645.2 |
| 9652632 | 224.51813 | 2.5 | 627.9 | 4 | 130.3 |
| 9652632 | 194.17512 | 2.5 | 610.8 | 3 | 56.0 |
| 4241946 | 0.56877 | 1.5 | 597.1 | 2209 | 594.7 |
| 4241946 | 0.56877 | 1.5 | 590.7 | 2195 | 588.2 |
| 3954227 | 0.59444 | 1.5 | 587.7 | 1735 | 576.7 |
| 4544587 | 123.94801 | 2.5 | 493.3 | 3 | 309.9 |
| 4544587 | 121.97752 | 2.5 | 444.8 | 5 | 251.9 |
| 9652632 | 134.26949 | 3.0 | 393.7 | 3 | 254.6 |
| 5215999 | 2.53116 | 4.5 | 389.7 | 490 | 386.2 |
| 5473826 | 365.09728 | 3.0 | 381.9 | 3 | 150.5 |
| 7130044 | 0.59533 | 1.5 | 374.3 | 2157 | 373.0 |
| 7130044 | 0.59533 | 1.5 | 373.6 | 2156 | 371.0 |
| 9658118 | 71.15183 | 10.5 | 373.4 | 4 | 169.4 |
