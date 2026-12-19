# NASA TPS veto loop in the GPU search (`KR_TPS_VETO=1`)

Branch `tps-veto` (from `nasa-gpu`). Default **off**: without `KR_TPS_VETO=1` the search is unchanged
(bit-identical stdout and `KR_DUMP` records against `nasa-gpu` 95197c4a on two synthetic stars; the veto code
only runs behind the switch).

Why: the NASA-vs-GPU comparison (n01, 51 stars) found that most real differences are NASA's veto loop
(robust statistic, chi-square vetoes and the removal of dominant single events), which the GPU search did not
have (docs/n01_kic12459858.md, docs/n01_explanations.txt on `n01-nasa-resumable`; research idea #5).

## What NASA does (DR25, SOC 9.3)

Source: `tps/search/mfiles/fold_statistics_and_apply_vetoes.m` and the functions it calls (paths under
`source-code/matlab`), parameters from `parameters/tps_dv/Q01-to-Q17_TPS_PID_12605_pipeline_report.txt`;
Twicken et al. 2016, AJ 152, 158 (doi:10.3847/0004-6256/152/6/158), Seader et al. 2015 (chi-square).

Per trial duration (independently), `search_for_valid_detections`:

1. **Candidate list** (`locate_strongest_statistics`): from the per-period maximum MES, repeatedly take the
   strongest period, fold it over all phases (lags up to n - (minSes-1) P - 1), take every phase peak with
   MES >= 7.1 (at least the strongest), zeroing each phase peak's range (`determine_range_of_asymmetric_peak`,
   limited by one transit length), then zero the period peak's range and continue while periods have
   MES >= 7.1. Up to `maxFoldingLoopCount` = 1000 periods / phases; sorted by MES, those >= 7.1 are kept
   (or the single strongest if none).
2. While `removedFeatureCount < maxRemovedFeatureCount` (= 2) only the first entry is examined; afterwards all.
3. **Per detection** (`set_transit_candidate_status` -> `compute_and_apply_vetoes`):
   * SES combined into the MES (`find_ses_in_mes`, de-emphasized); fewer than `minSesInMesCount` = 3 nonzero:
     not a candidate;
   * `assess_pulse_train_validity`: exactly 3 transits and one of them >= 50 % de-emphasized (weight != 1):
     no vetoes computed, not a candidate;
   * `maxSesInMes` veto: off in DR25 (threshold -1); bootstrap: off (-1);
   * **robust statistic**: the in-transit cadences of all SES positions, padded by min(ceil(width/2), 4), are
     added to the outliers and gap-filled (`augment_outlier_vectors` -> `fill_outliers`: `fill_short_gaps` per
     quarter with a zero trend), the per-quarter median is removed and the whitening coefficients re-estimated
     on the outlier-free flux (`adjust_wavelet_object_for_transits`). The whitened transit model (valid SES
     only, zero-padded) and the whitened flux, both times the de-emphasis weights, inside the model's nonzero
     cadences (and |flux| > sqrt(eps)): `robustfit(model, flux, [], [], 'off')` (bisquare, no constant);
     RS = sum(m f w) / sqrt(sum(m^2 w)) >= `robustStatisticThreshold` = 6.8;
   * **chi-square** (`compute_chisquare_veto`, time-domain part of `compute_hires_statistics_components`):
     per transit j, x = whitening of the flux with the other transits replaced by their fill values,
     s = whitening of this transit's pulse alone (zero-padded), both over the transit's cadences, weighted
     (corr = x s w, norm = s^2, 0 where w = 0). chi2 = sum_j (z_j - q_j Z)^2 / q_j with z_j = C_j / sqrt(N),
     q_j = N_j / N; dof2 = nT - 1 + eps (2 - eps) / (1 - eps)^2 Z^2 (eps = 0.04);
     **MES / sqrt(chi2 / dof2) >= 7.0** (`chiSquare2Threshold`);
     chiGof = x'x - (x's)^2 / s's over all in-transit cadences, dof = (#weights != 0) - 1;
     **MES / sqrt(chiGof / dof) >= 6.8** (`chiSquareGofThreshold`).
4. The first detection that passes and has the largest MES so far is latched; the loop ends when the latched
   MES is >= the next one on the list.
5. If nothing on the list passed and fewer than 2 features were removed: **feature removal** (`remove_feature`):
   the largest SES of the first detection, if >= 7.1 sqrt(3) = 12.3, and the cadences around it where the
   (normal-resolution, unweighted) SES stays >= 7.1 (inclusive of the first sample below on each side) get
   de-emphasis weight 0; refold, repeat. If no feature qualifies, the loop goes on with the full list
   (no further removals).
6. If nothing ever passed, TPS reports the last detection of the last list (with the vetoes forced): when the
   list's best is below 7.1, that is the refolded best MES after the removals. This is why NASA reports e.g.
   MES 4.66 where the plain fold has 8.15 (KIC 10651320, 2.5 h).

TPS's detection (TCE) is the largest-MES duration among the candidates.

## Port

* `src/tpsveto.c` (`tv_evaluate`): step 3 for one detection, on the C whitening port (`src/whiten.c`, new
  `wh_whiten_quarter` for whitening an arbitrary series per quarter, zero-padded or reflected) and the C
  `fill_short_gaps` port (`src/gapfill.c`).
* `tools/kr_search.cu` (`veto_duration`, `vlocate`; build flag `-DKR_TPSVETO`, which `make kr_search_cpu`
  sets): steps 1, 2, 4-6 after each duration's fold, in every search pass. Feature removals zero the fold
  inputs and cadence weights of that duration and persist for the later passes. The pass winner is the
  largest-MES duration that passes; if none passes, the raw winner is reported with `det 0` and the search
  stops (no detection).
* Options: `KR_TPS_VETO=1`; `KR_VETO_MAXLOOP` (default 1000), `KR_VETO_MAX_S` (seconds per duration and pass,
  default 1800; NASA's own limit is effectively unlimited), `KR_VETO_RS` / `KR_VETO_CHI2` / `KR_VETO_GOF`
  (6.8 / 7.0 / 6.8).
* `KR_VETO_CHECK=<file>` (with or without the search; `KR_NO_FOLD=1` skips it): step 3 at given ephemerides
  (`<dur_h|0> <period_d> <epoch_mjd> [tag]`, best lag within one cadence; dur 0 = every duration, largest MES).
* Output: `vfold <kic> <pass> <dur> <mes> <P> <epoch> <cand> rs .. chi2 .. gof .. ntr .. stage .. evals ..
  removed .. exit .. s .. chi2raw .. dof2 .. gofraw .. gofdof ..` per duration and pass (the value TPS would
  report for that duration); `tce` lines get `veto <0|1> rs chi2 gof`; `vbest` = TPS's TCE (first pass);
  `vcheck` lines for `KR_VETO_CHECK`. The raw `fold` / `peak` / `best` lines are unchanged.
* GPU build: add `-DKR_TPSVETO src/tpsveto.c src/gapfill.c src/octnum.c` objects and `-llapack -lblas` to the nvcc
  line (`.github/workflows/cuda-build.yml` compiles it).

### Differences from NASA (known)

* `locate_center_of_asymmetric_peak` (robust polynomial fit across a peak) is replaced by the arg max; the
  period/phase picked inside a peak can differ by a step, and NASA's MES is the value at its fitted centre.
* `fill_short_gaps` adds random noise to fills; NASA uses MATLAB's global `randn` state, we a seeded generator,
  so fills (and through the re-estimated whitening RS and chi-square) differ slightly; NASA's own value
  depends on its RNG state too.
* The normal-resolution SES used to size a removed feature is taken from the super-resolution series at
  sub-sample 1 (the same pulse as NASA's normal-resolution one, without de-emphasis).
* Not ported: the additional-periods search at 2P, 3P, ... after a candidate (it can only swap to a longer
  period with an identical MES), the weak-secondary diagnostics (do not veto), the bootstrap and maxSesInMes
  vetoes (off in DR25), single-event TCEs (minSes = 3).

## Validation

Free GitHub runners, workflow `.github/workflows/tps-veto.yml` (branch `tps-veto-run`), shards in
`data/tps_veto/shards.txt`, CPU build (`kr_search_cpu`): see the results section below.

* comparison sample (51 stars of `docs/n01_nasa_vs_gpu_table.md`, 36 agree + 15 differ): full search, first
  pass, veto on; the raw `fold` lines are the veto-off result and the `vfold` lines the veto-on one, both
  compared with NASA's per-duration results with the n01 rules;
* known planets: 100 confirmed DR25 planets with DR25 MES 7.1-12 (`data/tps_veto/checks_planets.txt`):
  vetoes at the catalogue ephemeris (`KR_VETO_CHECK`, all durations);
* injections: the 182 hostJ injections our search recovered at MES >= 7.1 (`checks_inj.txt`), re-injected,
  vetoes at the recovered ephemeris;
* flipped controls: the 715 robust inverted-flux detections (5-100 d) behind the false-alarm count
  (`checks_flip.txt`), vetoes at each detection's ephemeris.

### Results so far (2026-12-19; partial, runs continuing)

* **Statistics vs NASA's own values**: at NASA's per-duration ephemerides on three comparison stars
  (`KR_VETO_CHECK`, `KR_VETO_FORCE=1`), MES is identical to 4 decimals at most durations; on the 19 rows with equal
  MES the robust statistic differs from NASA's printed value by a median 0.08 (max 1.8, where NASA's weights had
  removed features) and the raw chi-square by a median 5 %.
* **Known planets**: 100 confirmed DR25 planets with DR25 MES 7.1-12: **98 pass** every veto at the catalogue
  ephemeris; 2 fail the robust statistic (RS 6.6 and 5.0).
* **Injections** (14 of 182 so far): 9 pass; the failures are the chi-square vetoes at MES 7.3-7.6 (chi2/dof
  1.06-1.25), i.e. the veto acts like a raised threshold for marginal signals, as in DR25.
* **Flipped controls** (92 of 715 rows so far): 14 survive (15.6 %). Of the 11 rows that passed vetter v2.6.1,
  9 survive the TPS vetoes: they are 12-15 h, 20-45 d signals with tens of transits (inverted stellar
  variability), so the vetoes remove mostly detections the vetter already rejects.
* **Comparison sample**: full searches queued (run 50447170958).
