Findings ranked by severity. “High” means likely to change the pilot result or break a full run.

**High**

1. **Quality bitmask is wrong/misaligned** — `weird_features.py:52` vs doc `:9-10`. Kepler `SAP_QUALITY` Argabrightening is 64 and Manual exclude is 256 (128 is cosmic ray); `HARD` includes 128 but omits 64 and 256. Manual-exclude/Argabrightening cadences survive, and the doc labels the bits incorrectly. This weakens the whole glitch filter.

2. **Long dips (days) are systematically removed before event finding** — `weird_features.py:277-282`. `rr = res - running_median(...,3.0)` follows/absorbs any dip longer than roughly 1.5 d; the event finder then sees only edges or residual fragments. Combined with pointwise `>5*sr` and `minlen=3` (`:151-153`), multi-day Boyajian-like dimming is likely missed or broken into short edge events.

3. **NaN/inf handling in scoring is unsafe** — `weird_features.py:270,276` can produce NaN/inf when `s == 0` or flat light curves; `weird_score.py:55,61-66` feeds `X` directly into `searchsorted`/`IsolationForest`. A single flat/constant star can crash or poison the ranking for 200k stars.

4. **Full run is impractical as written** — `weird_fetch.py:65-68` caches ~1 MB/star, so ~200 GB for 200k stars, after downloading millions of FITS files and one S3 listing per star. `weird_features.py:125-127` runs a ~4× oversampled LS frequency grid per star; `:151-177` uses Python per-cadence loops; `:354-370` accumulates all rows in memory. `weird_score.py:66` fits 1000 isolation trees. Full run will be disk/memory/CPU bound, not just slow.

**Medium**

5. **`events()` split/merge logic is fragile** — `weird_features.py:161-174`. It allows only one non-threshold cadence inside an event, so a noisy multi-day dip splits; merging uses midpoint distance `<0.5 d`, so separate dips can merge and fragments >0.5 d apart do not. Merged duration is summed and time is a sequential average, which is not the event mean after >2 merges. This can both miss long dips and create false long/double-counted durations.

6. **Event threshold is conservative in a way that can hide real events on variable stars** — `weird_features.py:281`. `max(noise(rr), robust_MAD(rr))` is sensible for white noise, but `MAD(rr)` includes leftover astrophysical/quasi-periodic variability; on active stars the threshold can be far above white noise, so only very large events survive. Also `noise(rr)` is computed across gaps because `np.diff` is not restricted to adjacent cadences.

7. **“Three strongest Lomb-Scargle peaks” are not distinct peaks** — `weird_features.py:130`. `argsort(pw)[-3:]` can select adjacent oversampled frequency-grid points of one broad peak, so the model may test effectively one period plus its double, not three independent peaks. Also the LS is run on 2-hour binned data (`:120-127`) but searched to 24 d⁻¹, above the binned Nyquist (~6 d⁻¹), so high-frequency aliases can be selected.

8. **Periodic model can absorb real aperiodic events and is not robust** — `weird_features.py:130-144`. Binned phase means are used, not medians/robust fits; on short data, long periods, or sparse phase coverage, phase bins can fit a one-off dip/brightening. Empty phase bins are left as zero and can corrupt `fold_skew` (`:135-148`). It only removes one period/2P, not multi-periodic variability, so `per_frac` is not a reliable ordinary-variability remover.

9. **`sap_ratio` is unreliable for long or edge events** — `weird_features.py:220-241`. It measures at the event’s mean time, not deepest time; core is only ±0.3 d and baseline fit is ±0.6–2 d. A dip lasting >~1.2 d contaminates the “side” line fit, and a long asymmetric event can peak outside the core. The 3-point convolution also averages across gaps. The SAP/PDC ratio logic is directionally sound only for short isolated events.

10. **Shared-event test does not implement `--shared-min`** — `weird_score.py:46,91-106`. The argument is defined but never used; the “at least N other stars” rule is absent. Also `events_of` returns up to 5 dips + 5 brightenings (`:33-39`), not the “five strongest events” described, and the loop averages over up to 10. `near` counts unique other stars, while `wide` counts event entries and includes multiple events per star; that mismatch can bias `lam`.

11. **Shared test can miss spacecraft events or falsely flag depending on top-event selection** — `weird_score.py:82-101`. Because `allev` contains only each star’s top 5 per type, a spacecraft event that is not a top event in enough stars never enters the count. Conversely, `wide` can be inflated by clustered stellar events and dilute significance. The local-rate window ratio itself is correct: near total width 0.5 d, wide width 30 d, so factor `0.5/30`; self is excluded and near stars are counted once.

12. **Percentiles are slightly wrong for ties/above-max values** — `weird_score.py:71-74`. `searchsorted(..., side='left') + 0.5` gives 100.5% for a value above all reference stars and treats all below-min identically; it is not clipped. The rank-normal transform and isolation forest are correctly fitted on the reference-only rows (`:58-66`), but `pr()` should use midrank/right logic and clip to [0,100].

13. **`running_median()` bridges gaps** — `weird_features.py:109-114`. It removes empty 0.25-d bins with `bm[good]`, then runs a median filter over filled bins as if they were consecutive. Across a multi-day gap the baseline mixes pre- and post-gap data; this can create residual edge artifacts that interact with `near_gap`.

**Low**

14. **`fits_period()` tests only divisors 1,2,3 of the minimum gap** — `weird_features.py:249-254`. If the shortest event spacing is 4× the true period, it will not recognize the period and can mark a periodic event train as aperiodic.

15. **`near_gap()` checks only ±0.15 d around the event midpoint, not the event duration/edges** — `weird_features.py:180-184`. Long events touching a gap can be missed by the edge flag.

16. **No-model period is written as 1 day** — `weird_features.py:146,274` sets `per_p=0.0` when P is NaN; `weird_score.py:149` and `weird_plot.py:67-74` then treat it as 1.0 d and fold/plot at 1 d. Misleading review output, not scoring.

17. **No sign/unit/array-alignment bug found in the main event/SAP paths** — `weird_features.py:153,165,238` handle dip sign correctly; durations are days; `s` is fraction; `*1e6` ppm conversion is right; masked arrays stay aligned. The issue is the bitmask and long-event geometry, not sign.

18. **`slow_sap` is directionally sound** — `weird_features.py:187-217`: SAP/PDC ratio after quadratic removal in the quarter with largest PDC slow variation. It is coarse (1-day bins, quadratic can remove real slow structure) but sensible as a PDC-cotrending check.
