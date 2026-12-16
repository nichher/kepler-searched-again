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

## Full run (2026-12-16, Vast, RTX 3090s, stages scall + screst + screst2)

- All 5,297 stars with 1-minute data, 24,254 star-months, each star's whole mission searched at once,
  P 0.06-2 d, durations 0.25-2 h. GPU fold 56,823 s (15.8 GPU-hours, about a quarter of the sctest2 fit).
- scall used 20 machines; 17 finished their share in about 50 minutes. One never started (no DNS during
  setup) and two had GPUs about 6x slower than the rest (fold 9.1 s per file against 1.6 s), so screst
  (8 machines) and screst2 (4 machines) searched the 768 and then 182 stars left. scall and screst were then
  cancelled, and ACTION=destroy runs confirmed none of their machines were left.
- Cost: about $7 by rate x time from ledger.csv and run.log (scall about $5.9, screst about $0.9, screst2
  about $0.3); Vast's own bill has the exact figure.
- 3,448 detections (det 1), 1,754 matched to known signals (period, simple aliases, P/n up to 40).
- Known confirmed or candidate KOIs with 0.1-2 d periods on these stars: 46 found at their period, 18 missed
  (5 of the 18 below threshold at MES 5.9-6.9; the rest have no detection at that period, including K00191.03
  and K00787.03 as in the tests).
- Vetting (`tools/sc/sc_vet_batch.py`, `tools/sc/sc_vet.py`): 1,333 unexplained detections on 879 stars.
  Flags, most common first: wave out of transit, weak (SNR < 7), other dips, secondary eclipse, one event,
  V shape, sinusoid. Most are pulsating stars and eclipsing binaries, which short cadence targets often are.
- Two passed every automatic check, and both are explained:
  - KIC 5988566, 0.0636 d: one month of data, and 205 unexplained detections pile up at 0.060-0.066 d, the
    lower edge of the period grid. A search artefact.
  - KIC 100004030 and KIC 100003910, 0.28150 d, 36 ppm, coherent over Q12, Q13 and Q17: two custom apertures
    of about 9,000 pixels at RA 294.16, Dec +50.24 (the position of theta Cygni, V 4.5). The column centroid
    moves during the dips in both quarters (2.6 and 3.5 sigma, about -0.001 to -0.003 px), placing the source
    tens of pixels away, and a 0.45 h dip is far too short for a transit at 0.28 d around a 1.5 R_sun star
    (expected 1.5-2 h). A faint eclipsing binary in the aperture.
- Result: no signal of interest from the 1-minute data.
- The pile-up at the lower period edge suggests KR_MIN_PERIOD=0.06 sits inside a noise region; a rerun should
  start at 0.07 d or treat the first 10% of the grid separately.
- Checked against the vet_periodic.py notes from stretch/background-stars (2026-12-16): sc_vet.py does not
  share them (no clipped SNR, no centroid veto), but it has a cousin of the first one: when the duration is
  more than about a tenth of the period, the off-transit dip search excludes the whole curve (max_offtransit
  reads 0) and the phase-0.5 secondary window touches the primary. Only 4 rows failed on the secondary or
  other-dip flags alone; all 4 sit in the 0.062-0.063 d grid-edge pile-up with a secondary about as deep as the
  primary, so the result does not change. A fix would narrow both windows to dur/P.
