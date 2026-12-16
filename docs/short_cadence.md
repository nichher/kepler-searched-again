# Short-cadence (1-minute) search

Goal: ultra-short-period signals (P 0.1-2 d) with short transits (15 min to 2 h) that Kepler's 29.4-minute
long cadence smears. Research stage, separate from the frozen main run; nothing here changes it.

## Data (S3 listing of s3://stpubdata/kepler/public/lightcurves, 2026-12-16)
- 24,254 short-cadence files (one per month), 5,297 stars, 102 GB. `data/sc/sc_stars.csv` lists each star.
- 3,636 stars have one month only; 640 have 10 months or more; 347 span more than 1,000 days.

## Pipeline
`scripts/sc_star.sh` (PIPELINE=sc in vast.conf, branch sc-run):
1. Download the star's `_slc.fits` files.
2. `tools/sc/sc_dump.py`: PDCSAP flux, anomaly-flagged cadences dropped, 2-cadence bins (~2 min), per month
   flux/median - 1 minus a 0.5-day running median trend, flares (> 5 robust sigma, +-2 bins) and gaps
   filled with noise and de-emphasised; each month is its own whitening segment. NASA never ran TPS on short
   cadence, so this replaces NASA's quarter stitching (like the stand-in in tests/py/test_inj_mes_e2e.py).
   Months are split into blocks of at most SC_MAX_SPAN_D days, because the fold's work grows with the
   square of the span.
3. `tools/kr_search.cu` on each block, unchanged, with KR_MIN_PERIOD=0.1 KR_MAX_PERIOD=2 KR_DUTY_MAX=0.35
   KR_DURATIONS=0.25-2 h, KR_PASSES=3.

## Checks so far
- Kepler-42 (KIC 8561063), one month on the CPU fold: 0.45327 d MES 26.7 (Kepler-42 c), 1.21376 d MES 18.0
  (Kepler-42 b), 1.86526 d MES 6.5 (Kepler-42 d, below threshold in one month). 10 s on 4 CPU cores.

## GPU tests (2026-12-16, one RTX 3090 on Vast, 20 stars: 13 with known short planets, 7 random)

Scored with `tools/sc/sc_report.py` (matches known signals at the period, simple aliases, and P/n for n up to 40,
because a longer planet folds into the 0.06-2 d range as a subharmonic).

| test | blocks | GPU fold | known short planets found | unexplained detections |
|---|---|---|---|---|
| sctest1: 200-day blocks, P 0.1-2 d | 55 | 45 s | 9 of 13 | 0 |
| sctest2: whole mission per star, P 0.06-2 d | 20 | 1,519 s | 11 of 13 | 0 |

sctest2 adds Kepler-32 f (K00952.05, 0.743 d) and K01202.01 (0.928 d), which are too faint within 200 days. Still
missed: K00191.03 (0.709 d) and K00787.03 (0.589 d). Fold time grows as span^2.76; fit over all 5,297 stars: about
60 RTX 3090 GPU-hours, 80% of it in the ~400 stars observed for more than 1,000 days.
