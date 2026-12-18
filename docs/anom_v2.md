# Weirdness scan v2 rescoring and single-brightening (microlensing) search

This note covers the full weirdness run: 196,982 stars, run 49955650749, features unchanged and nothing downloaded again. The rescoring uses `tools/analysis/weird_score.py` v2 together with the shared-glitch mask from branch `glitch-mask` (e8cdcfc3, `data/glitch_mask/weird_full_intervals.csv`). The new single-event search is in `tools/analysis/single_event/`.

## 1. Scorer fixes (the three weaknesses in docs/weird_full_review.md)

| problem | fix in v2 | check on the full run |
|---|---|---|
| Rare big spacecraft events slip through the same-day glitch test | Events inside the 146 mask intervals are removed from each star's top-5 event list before scoring. `*_max` is recomputed from the events that remain, and `n_*` is reduced by the number removed. A new `masked_frac` column holds the weighted share of a star's top events that fell inside the mask. A star with `masked_frac >= 0.5` gets the category `glitch?_masked`. | The BKJD 1104.6 stars from the review moved out of the unexplained list: 8379898 went from rank 453 to 1758 and 10618875 from 555 to 1294, and both are now `glitch?_masked`. The 996.3 star 3346436 is also now `glitch?_masked`. The mask does not contain 996.3 or 1446.1. A 1446.1 event still reached the by-eye top 24, so these two epochs should be added to the mask. |
| Short data sets rank too high | Each feature is rank-normalized against reference stars with a similar amount of data. There are 60 n_good quantile bins, merged so that each holds at least 1500 reference stars; the smallest has 3,236. Short-data stars have heavier tails: the p99 of slow_brt is 1.64 at n_good 14–15.5k against 1.38 at full length. A mean/MAD re-centring, tried first, did not remove this. `per_frac` is now one-sided: 3.7k stars have per_frac < 0 from noise, and that had put "per_frac −6" at the top. | Short-data stars (bottom 12% of n_good) now make up 12.3% of the top 3000 (population: 12%) and 14.7% of the top 300. The unexplained list is still 51% short-data stars, and the cause is the labelling: among top-3000 stars the glitch flags fire on 67% of full-length stars but only 43% of short ones, so the full-length extremes get explained and the short ones do not. The next fix belongs in the glitch labels, for example per-quarter normalization of the ramp, q01 and pdconly tests. |
| The extreme-score cap saturated (about 20 ties per feature) | The clip is now 0.5/(N_bin+1) instead of a fixed 1e-4. Final ordering breaks percentile ties with the raw isolation-forest and extreme scores. | The only features tied at the top are `dip_aper` (24) and `brt_aper` (16), whose ties are real equal values (a 0/1 flag), not clipping. The top 50 weirdness values are all distinct. |

`tests/py/test_weird_score_v2.py` is a synthetic test. It checks that an event inside the mask is labelled `glitch?_masked` with masked_frac 1, that short-data stars stay below 25% of the top 200, and that the top 50 has no block of ties. The old scorer fails it: 85% of its top 200 are short-data stars and its top 50 holds only 35 distinct values.

Some limits remain. The mask only sees each star's top-5 events, so the corrected counts are lower bounds. Whole-light-curve features such as tail, amp_snr and skew cannot be corrected without re-running the features with the mask applied. The answer-key stars mostly rank about the same as before (median of the first 15 is similar), but Boyajian's star fell from 71 to 378. Its extremes now compete against a 4.3σ cap for full-length stars instead of the old saturated 3.7σ, and its dip features are shared with many deep EBs.

### New top 300 (all categories)

| | v1 (old) | v2 |
|---|---|---|
| glitch (all flags) | 195 | 144 |
| known signal (KOI/TCE) | 96 | 144 |
| periodic variable | 4 | 2 |
| answer key | 1 | 0 (first at 378) |
| unexplained | 4 | 10 |

The top-300 unexplained list (`data/weird_full/v2_unexplained_top300.csv`) runs from rank 14 to 4919. Only 6 of those stars match Kirk EBs, KOIs or TCEs. The top 24 were checked by eye:

| by-eye class | count |
|---|---|
| semi-regular / long-period red-giant or spotted variable | 13 |
| instrumental (smear artifact, Q1–2 settling, quarter-start ramp, Q17 noise jump, 1446.1 shared epoch) | 6 |
| known dwarf nova (9071514) | 1 |
| big single flare | 1 |
| unexplained, with pixel follow-up needed (kept in the private leads list) | 3 |

## 2. Single-brightening / microlensing search on all 196,982 stars

No new download of the whole sample was needed. Stage 1 reuses the brightening events from the weirdness features, and stages 2 and 3 download only the one quarter that contains each candidate event (`qfetch.py`).

* **Stage 1** (`stage1.py`, features only). The strongest brightening must be outside the mask, at least 8σ and at least 0.1 d long. The next brightening must be under 40% as strong, with at most 4 brightenings in all. The event must not be rollband, must not be shared in time with other stars (Poisson p ≥ 1e-3 against the local background) and must not sit on a periodic star (per_frac < 0.8). 521 stars pass.
* **Stage 2** (`stage2.py`). Within ±3 d, the light curve is fitted with a Paczyński curve on a line, a flare (FRED) on a line and an asymmetric Gaussian. An event passes with Δχ² > 100 over a line, Paczyński at least as good as a flare, rise/decay between 0.5 and 2, a good fit (reduced χ² < 3, or < 3% of the event's χ² left unexplained), SAP/PDC between 0.5 and 2, and the event not at a data gap. 34 stars pass.
* **Stage 3** (`stage3.py`). The peak must be more than 2× the star's own 5–95% range in the rest of the quarter, which removes rotational maxima of spotted stars. The time from half maximum to peak must be at least 0.1 d, which removes flares. Without that rise-time cut, 9 of the 12 events left after the contrast cut were flares by eye, and the cut removes exactly those 9. **3 events remain.**
* **Flipped-curve control.** The identical pipeline was run on the dip lists with the light curve negated: 452 → 38 → 22 → **19**. These are mostly real single eclipses and transits, including 3 KOIs and 5 more TCE stars. So the pipeline does find symmetric events, and the control is an upper bound on the false-positive rate.
* **Injection recovery** (`inject.py`, v2.3: production feature extraction on full-mission light curves). There were 1,002 Paczyński injections into the complete 17-quarter light curves of 167 random stars (6 each, at cadences drawn from the cadences production `clean()` keeps, including quality flag 16 and rolling-band cadences), with tE 0.05-3 d (log-uniform), u0 0.05-1 and peak S/N 5-300 (log-uniform, relative to the star's full-mission white noise). Each injected full-mission light curve went through the real `weird_features.features()` (on an uninjected file it reproduces the production row exactly), then production `star_select()` against the production event population, then stages 2 and 3 on the quarter slice that `qfetch.py` would download. Nothing is rescaled or synthesised: the earlier version built the production row from a quarter-level detection by rescaling the event significance with `noise_ppm` and adding 1 to `n_brt`, but production divides by the full-mission residual scatter, so it did not measure the production search. An injection counts as `in-mask` when its detected event centroid, the time production masks, lies in the mask (10.4% of injections); it counts as lost in the "all" figure. Injections that are not detected are `not-detected` wherever they fell. The raw table is `data/anom_v2/injection_fullmission.csv` (injection parameters and outcome, no candidate stars; the 167 are random stars) and its summary is `injection_fullmission_summary.txt`. Recovery outside the mask is shown below as end-to-end / stage 1 only:

| tE (d) | S/N 5-20 | S/N 20-60 | S/N 60-300 |
|---|---|---|---|
| 0.05-0.15 | 0.00 / 0.23 | 0.04 / 0.65 | 0.11 / 0.89 |
| 0.15-0.5 | 0.23 / 0.45 | 0.60 / 0.85 | 0.52 / 0.76 |
| 0.5-1.5 | 0.27 / 0.42 | 0.75 / 0.86 | 0.73 / 0.79 |
| 1.5-3 | 0.04 / 0.06 | 0.40 / 0.40 | 0.69 / 0.72 |

**Measured completeness** (the share of injected events that the whole production chain of stage 1, 2 and 3 keeps): **56.0% (216/386, 95% Wilson interval 51-61%) for tE 0.15-1.5 d and S/N > 20, counting events inside the mask as lost; 64.9% (216/333, 60-70%) outside the mask; 33% over the whole injected range.** This is conditional on the event being a single, isolated Paczyński-like brightening on a star the production run measured. It is a sampled estimate on 167 stars, not an exhaustive one. (The v2.2 "43% end-to-end" and the older "about 50%" came from the quarter-level approximation and should not be quoted.)

The search is sensitive to events with tE 0.15-1.5 d and S/N > 20, recovering about 56-65% of them. It is blind to tE < 0.15 d, because at 30-minute cadence those events look like flares and the rise-time cut removes them. It is weak above tE ~ 1.5 d, because the 3-day running median inside the feature code flattens longer events.

**Result: no credible microlensing event.** None of the 3 surviving brightenings has a Paczyński shape; they are flat-topped or boxy, and their fits sit at the low-magnification bound (u0 = 3). The brightening side yields 3 events against 19 in the dip control, so there is no excess of symmetric brightenings. The 3 events are kept in the private leads list for pixel-level checks. One of them looks like a single self-lensing pulse.

## Reproduce

```
python3 tools/analysis/weird_score.py features.csv --koi koi.csv --tce tce.csv --known known.csv \
    --mask weird_full_intervals.csv --out ranked_v2.csv   # mask CSV: data/glitch_mask/ on branch glitch-mask
python3 tools/analysis/single_event/stage1.py features.csv weird_full_intervals.csv s1    # s1_brt.csv, s1_dip.csv
# lists kic,t from s1_*.csv -> qfetch.py LIST.csv LCDIR (one quarter per star; use a separate LCDIR for the dip list)
python3 tools/analysis/single_event/stage2.py q_brt.csv LCDIR 1 s2_brt.csv
python3 tools/analysis/single_event/stage2.py q_dip.csv LCDIR_DIP -1 s2_dip.csv
python3 tools/analysis/single_event/stage3.py s2_brt.csv LCDIR s2_dip.csv LCDIR_DIP
python3 tools/analysis/single_event/inject.py FULLDIR weird_full_intervals.csv 6 SEED inj.csv features.csv   # FULLDIR: <kic>.npz full-mission caches (weird_fetch.py)
python3 tools/analysis/single_event/injsum.py inj.csv
```

## v2.1 follow-up (2026-12-17)

* **Short-data labelling bias.** The glitch labels (mostly `_masked`: 61% of top-3000 full-length stars against 33% of short ones) fire more on full-length stars, because the strongest events in 17 quarters are mostly instrumental. With those stars still in the reference sample, clean full-length stars looked tame. `--two-pass` (or `--clean-ref PASS1.csv`) now ranks every star against a reference that leaves out the stars pass 1 labelled `glitch?` (155,790 of 196,952 reference stars remain). Stars beyond every reference value keep their order instead of tying at the clip. The short-data share of the top-300 unexplained list falls from 51% to 29%; among all unexplained stars it is 15.5%. Boyajian's star moves from rank 378 to 34.
* **`masked_frac` bug.** The masked share was weighted by event rank (1/(k+1)), so a 24σ gap-edge event could outweigh a 1,700σ real event and mislabel the star. It is now weighted by event strength.
* **BKJD 996.3 and 1446.1 are not spacecraft events.** The "shared" partners are on-ephemeris eclipses of known EBs and KOIs (see `data/glitch_mask/reviewed_epochs.csv` on branch glitch-mask), so the stars the review called instrumental because of them are unexplained again.
* New top-20 unexplained stars checked by eye: mostly red-giant semi-regular variables and pulsators with seasonal noise. Two odd cases go to the private leads list.
* Gemini review fixes (2026-12-17): stage1 `nshared` now counts unique other stars, so a star's own second event no longer counts as another star. This adds 2 stage-1 brightenings, and both fail stage 2. Mask intervals are now merged on load; the current mask has no overlapping intervals, so nothing changed. Bin merging now repeats until every bin holds at least `minbin` reference stars, empty bins included, which removes a possible IndexError. The rescore gives an identical top-300 unexplained list.

## v2.3 review fixes (2026-12-18)

* **Bin-size dependence of the cap.** v2.2 clipped at 0.5/(minbin+1) but then added a tail term that depends on the star's percentile in its own bin, so a unique maximum scored about 0.25 Z higher in a 3,000-star bin than in a 1,500-star bin. Now the cap is 1/(minbin+1) for every bin: a star at or beyond the largest reference value gets the identical Z (norm.ppf(1 - 1/(minbin+1)) = 3.2) in any bin of at least `minbin` reference stars, and below the cap Z is the plain rank percentile. Stars tied at the cap are ordered by their raw excess over the bin's reference range (`tail_excess`, the last sort key only; it does not enter any score). Regression test: `test_cap_is_independent_of_bin_size`. The top-|Z| tie counts per feature are now larger (median 195; they are the stars beyond the reference range, tied by construction).
* **Injection completeness** is now measured with production full-mission feature extraction (section 2). `merged_row` and its test are gone; `test_injection_uses_production_full_mission_significance` checks that a 30-sigma injection measures ~29 sigma on a quiet star and under 12 on a star with 5x red-noise scatter.
* **Re-ranking** (`--two-pass`): 295 of the top-300 unexplained stars are unchanged; the top-20 unexplained list changes by 3 stars (leaving 8357820, 6948783, 8916411; entering 7957374, 8427273, 11350954, all short or seasonal-noise stars, none a candidate lead). The private leads keep their places.

* **Injection sampling (second review).** Injection times are now drawn from the cadences production `clean()` keeps (the first version required quality flag 0, which excluded flag 16 and others that production keeps), and the mask is applied to the detected event centroid, not the injected t0. Completeness moved from 58.5%/67.1% to 56.0%/64.9% (in-mask counted as lost / outside the mask).
