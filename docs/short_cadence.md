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
- 3,448 detections (det 1). The first report matched 1,754 of them to known signals on period alone; after
  the review below, 1,498 match a known signal in period and epoch.
- Known confirmed or candidate KOIs with 0.1-2 d periods on these stars: 46 found at their period and epoch,
  18 missed (5 of the 18 below threshold at MES 5.9-6.9; the rest have no detection at that period, including
  K00191.03 and K00787.03 as in the tests). Requiring the epoch did not lose any of the 46.
- The first vetting pass (1,333 rows) and its two "explained" survivors are superseded by the review fixes
  below; that pass had no cadence-noise or red-noise floor in its depth error (the scatter of the event depths
  over sqrt(N-1), already the error of the mean, but unstable with few events and blind to red noise inside
  each event), hard-excluded on flags that ordinary planets can raise, and skipped every period-only match.

## Review fixes (2026-12-16 evening, MAI-2 review of sc-dev)

- Matching (`sc_report.py`): a known match now needs the epoch as well as the period or alias. Folded at the
  shorter of the two trains, the detected box must overlap the known transit (centres within half the sum of
  the two durations, plus 0.25 h and the drift of a 1e-5 fractional period error); an EB can match on its
  secondary. Period-only matches (256 rows) are now vetted. The leak check (another star's known signal at
  the same period and epoch) uses half the duration as its epoch window, is skipped where that window is half
  the period or more, and is only a warning: there is no sky-position check.
- Coverage counts only blocks whose search finished (5,297 of 5,297 here, 24,254 months); a star found in
  several result files is merged instead of the last file winning (some stars were in two stages; this moved
  the GPU fold total from 56,823 s to 60,223 s, nothing else).
- Vetting (`sc_vet.py`): the depth error is the inverse-variance error of the mean of the event depths
  (cadence noise propagated, so it falls as 1/sqrt(N)), times the larger of the red-noise factor at the
  transit duration and, with 6 or more events, sqrt(reduced chi2) of the event depths. The weak cut (SNR < 7)
  uses the search's own duration and epoch; the refit of width and epoch is only for the shape tests.
  Off-transit windows keep a duration away from the primary and stop at half the period (the dur/P > 0.1
  overlap). Hard flags: weak, too_few_events, too_deep, odd_even, secondary (> 5 sigma and over 30% of the
  depth), one_event (one event above twice its fair share 1/N and above 30%), half_only, fetch or vet failure.
  Warnings, which ordinary planets can raise: occultation?, sinusoid, other_dip (now against the expected
  best of N noise phases), period_xk, halves_differ, v_shape, wave_out_of_transit (each phase bin's error now
  from its scatter between six stretches of the data), wave_fits_better (a two-harmonic sine fits the whole
  phase curve at least as well as a box, by BIC), leak?, no_room_for_secondary_test.
- Checked on known ultra-short-period planets: KOI-1843.03 (0.177 d, SNR 16) and KOI-1169.01 (0.689 d,
  SNR 14) pass with no flag and no warning; the box beats the sine by more than 100 in BIC.
- Rerun on every detection without an epoch-confirmed match: 1,950 rows, 1,553 after merging rows of one star
  within 0.1% in period, on 1,037 stars. Hard flags: weak 1,298, secondary 287, one_event 238, too_deep 42,
  odd_even 42, half_only 27. 67 rows have no hard flag:
  - 53 carry wave_fits_better and 13 more carry sinusoid, other_dip and wave_out_of_transit together
    (periods 0.06-0.14 d, durations 0.1-0.25 h): pulsating or spotted stars. Ten were read by eye as text
    phase curves (KIC 5466537, 11038312, 9655470, 6153201, 3440495, 8016304, 9852295, 10963731, 9761199,
    11135880): all broad waves or many-dip pulsations, none a transit.
  - 1 row has no warning at all: KIC 9776474, 0.52582 d, 3.0 h, 181 ppm, SNR 10.7, steady over three
    90-day stretches. The box beats the sine only narrowly (BIC 7), the phase curve has a slow ramp outside
    the dip, and the long-cadence pipeline found three unrelated periods on this star (0.68, 0.86 and 1.91 d,
    one 23 h long), which points to stellar variability. Left for a look by eye.
- theta Cygni (custom apertures KIC 100004030 and 100003910, RA 294.16, Dec +50.24): each aperture alone is
  now just under the weak cut (search SNR 7.0 and 6.1), but the two together (8 months, Q12-Q17) give
  0.28150 d, 39 ppm, 0.3 h, SNR 9.9, no hard flag, no warning, box far better than sine. Earlier this was
  called a faint eclipsing binary in the aperture; that was too strong. What the data show: the column
  centroid moves during the dips (2.6 and 3.5 sigma with white-noise errors, so less with red noise), and a
  0.28 d orbit around theta Cyg itself would graze the star's surface and last about 1.8 h, not 0.3 h. So the
  source is most likely a fainter star in or near the aperture, where the true depth would be far larger
  (likely an eclipsing binary). Not settled: a pixel-level difference image would decide it. Left for a look.
- The pile-up near the lower period edge is not a grid-edge effect. Of the 243 unexplained detections below
  0.0665 d, 63 sit at one period, 0.06245-0.06248 d (16.0 cycles per day), on 63 different stars, and all 63
  come from quarter 4 data (890 of the 5,297 stars were searched on Q4 alone, so about 7% of those show it):
  an instrumental signal in that quarter. The other 180 are spread over 0.060-0.0665 d and are mostly
  pulsators; whether a shifted lower edge would move them was not tested.
- Result: two signals of interest left for a look by eye (KIC 9776474 and the theta Cygni aperture signal),
  both more likely stellar or a fainter neighbour than a planet. Nothing has been ruled a planet.

