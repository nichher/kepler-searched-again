# False-alarm calibration plan (drafts; nothing here is read by any workflow)

These files are DRAFTS. Pushing branch `calib-plan` runs only the free test workflows. To run a stage, copy its
config to `vast.conf` on branch `vast-run` (a push there rents paid Vast machines) — only after Nick approves the spend.

## Why

A 24 d, SNR ~9 signal needs its survey reliability measured: how often our pipeline + vetter produce a signal this
strong from noise. Current noise sample (fainv10k inverted, 8,733 stars; fascr10k season-scrambled, 9,135 stars)
gives only 35 vetted noise detections at 10-30 d, MES >= 7.75: 29 inverted (3.3e-3 per star) and 6 scrambled
(0.66e-3 per star). About 10x more (~250-300) is needed before a pass rate near zero means anything.

## Measured costs (inputs)

- Kepler long-cadence light curves: ~7.2 MB per star (18 quarters).
- fainv10k (8 x RTX 3090, MAX_RATE 0.45, 24-64 CPUs, uncapped bandwidth): 1,250 stars per machine in 113-129 min;
  ~$5.2 GPU time for 8,733 stars = ~$0.60 per 1,000 (one slow machine included). FREEZE: main run $0.32-0.39 per
  1,000 on cheap community 3090s. The search is GPU-fold-bound (~600 stars per pod-hour).
- KBonus Part B invoices: download fees ~= GPU time when hosts are not filtered; `inet_down_cost<=0.003` ($3/TB)
  caps Kepler downloads at <= $0.02 per 1,000 stars.
- CPU fold (no GPU, `-DFOLD_CPU`): 15-20 min per star on a 4-core free runner (full grid) -> free runners and
  Oracle are only good for small top-ups.

## Cheapening lever: restrict the period grid

`kr_search` reads `KR_MIN_PERIOD` / `KR_MAX_PERIOD` (days). The DR25 grid spacing grows with period, so the number
of trial periods scales ~ ln(Pmax/Pmin): 8-65 d is ~3.4x fewer periods than 0.5 d - ~700 d, so the GPU fold
(the bottleneck) is ~3x cheaper. Caveat: with fewer periods each of the 6 passes is spent in range, which may
change how many 10-30 d peaks get reported. VALIDATE FIRST (stage favr1 below): rerun 1,250 fa10k stars inverted
with the restricted grid and compare their 10-30 d, MES >= 7.75 detections with fainv10k's full-grid results.

## Stages (drafts in this folder)

| Stage | Config | Stars | Variants | Est. cost incl. downloads | Expected 10-30 d noise detections |
|---|---|---|---|---|---|
| favr1 (validation) | vast_favr1.conf | 1,250 (fa_val1250) | inverted, 8-65 d | ~$0.3 | ~4 (compare with fainv10k) |
| faB | vast_fa80k_inv_r.conf | 80,000 (fa80k) | inverted, 8-65 d | ~$9-18 | ~260 |
| faC | vast_fa80k_inv_r.conf + vast_fa66k_scr_r.conf | 66,000 | inverted + scrambled, 8-65 d | ~$14-29 | ~260 (215 + 45) |
| faA | (faB with no KR_MIN/MAX_PERIOD) | 80,000 | inverted, full grid | ~$25-50 | ~260 |

Vetting of the detections afterwards runs on free GitHub runners (vet.yml / kbonus-vet.yml path), $0.
