# Verification report: stage `p10kb`

Generated 2026-12-14 00:12 UTC by `tools/analysis/pilot_report.py`. Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.

## 1. Accounting

Frozen list: 10,000 stars. missing: 9,955, ok: 45.

Retry list: 9,955 stars (`retry.txt`).

## 2. Recovery of DR25 TCEs (FREEZE.md rules)

```
frozen list 10000 stars: missing 9955, ok 45; 860 host 1696 DR25 TCEs
                          TCEs  recovered (primary)  secondary rule
  all                     1696          2      0.1%        2   0.1%
  first TCE of the star    860          1      0.1%        1   0.1%
  later TCEs               836          1      0.1%        1   0.1%
  DR25 MES [7.1,10)        674          1      0.1%        1   0.1%
  DR25 MES [10,20)         688          1      0.1%        1   0.1%
  DR25 MES >=20            334          0      0.0%        0   0.0%
  outcomes: missing 1693, recovered 2, ephemeris wrong 1
  later-pass recoveries whose MES without earlier masks is below the threshold: 0
```

1694 TCEs not recovered: `misses.txt`.
Among stars searched so far: 2 of 3 TCEs recovered (66.7 %).

## 3. Exactness checks

| pod | unit check (bit-exact gap filling) | GPU fold vs CPU | stars |
|---|---|---|---|
| kepler-pilot-p10kb-0-f1gdhqio21w51z | pass | pass | 1000 |
| kepler-pilot-p10kb-1-xg9h7womn41i78 | pass | pass | 1000 |
| kepler-pilot-p10kb-2-g7hacdxfdgwy5j | pass | pass | 1000 |
| kepler-pilot-p10kb-3-rmn52ffnzzcngm | not run | pass | ? |

Gap-filling calls declined by the C port or mismatched (check mode): 0 (calls checked: 0; in mode c only declines are counted).

## 4. Throughput and cost

| per star (ok stars) | median | 90th percentile |
|---|---|---|
| MAST download, s | 18.4 | 23.9 |
| Octave stitching, s (wall, shared CPUs) | 45.7 | 80.4 |
| kr_search, s (wall, incl. GPU wait) | 36.6 | 112.8 |
| whitening CPU, s | 4.0 | 4.5 |
| GPU fold, s (all passes) | 12.9 | 36.9 |
| wait for a GPU slot, s | 16.4 | 74.3 |
| search passes | 1.0 | 3.0 |
| Octave peak memory, MB | 123.0 | 140.0 |
| kr_search peak memory, MB | 239.0 | 292.0 |

GPU fold per pass: 10.85 s on average (with 2 searches sharing the GPU).

| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |
|---|---|---|---|---|---|---|---|
| kepler-pilot-p10kb-0-f1gdhqio21w51z | NVIDIA RTX A4000 | 0.17 | 20 | running | - | - | - |
| kepler-pilot-p10kb-1-xg9h7womn41i78 | NVIDIA GeForce RTX 3090 | 0.5 | 19 | running | - | - | - |
| kepler-pilot-p10kb-2-g7hacdxfdgwy5j | NVIDIA RTX A4000 | 0.17 | 6 | running | - | - | - |
| kepler-pilot-p10kb-3-rmn52ffnzzcngm | NVIDIA GeForce RTX 3090 | 0.22 | 0 | running | - | - | - |

No finished pods yet: cost per star not available.

## 5. Detection statistics

Best MES >= 7.1: 34.1 % of 44 stars without a DR25 TCE (an upper bound on false alarms per star, no vetoes applied); 100.0 % of 1 stars with one.
Stars by number of detections (det 1): 0: 29, 1: 9, 2: 3, 4: 1, 5: 1, 6: 2.
Detections carried by a single event (MES without the largest event below 7.1): 31.

![best MES](figs/best_mes.png)

## 6. Detections matching no DR25 TCE or KOI (unvetted)

Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: 4; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).

32 detections; 3 pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest event and without earlier masks). Without NASA's vetoes most are expected to be noise or systematics: this list is the input to vetting, not a result (`candidates.csv`).

| KIC | period (d) | duration (h) | MES | events | MES w/o largest |
|---|---|---|---|---|---|
| 5653072 | 480.38031 | 12.5 | 14.0 | 3 | 9.2 |
| 5653072 | 371.39430 | 12.5 | 12.1 | 3 | 7.6 |
| 5653072 | 249.82020 | 3.0 | 10.9 | 5 | 8.5 |
