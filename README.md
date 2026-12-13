# Kepler TPS rewrite

A validated rewrite of the transit search (TPS) from NASA's open-source
[Kepler Science Data Processing Pipeline](https://github.com/nasa/kepler-pipeline),
aimed at re-searching the full Kepler DR25 data set on rented GPUs, and at three
blind spots of the original search: single/double transits, transits with timing
wobbles, and signals NASA's vetter rejected.

Status: **gates 1–3a pass** (reference kernels, regression tests, real Kepler-7 folding).
**The C port of NASA's noise whitening matches NASA's TPS on Kepler-7 at all 14 trial durations**
(single-event statistics within 4e-13 sigma) and is about 100 times faster than NASA's code under Octave.

## What's here

| Path | Contents |
|---|---|
| `src/kfold.[ch]` | Reference CPU folding kernels: int64 fixed-point positions (40 fractional bits), float32 data, OpenMP. Same outputs as NASA's three folding modes. |
| `src/kfold_cuda.[ch]` | GPU fold (CUDA), checked against kfold. |
| `src/whiten.[ch]` | C port of NASA's wavelet noise whitening and single-event statistics (quarter extension, overcomplete wavelet transform, moving MAD, bad-band rule, super-resolution pulses, positive-outlier search). Needs FFTW3. |
| `src/mex/median_filter_fast.c` | Drop-in replacement for NASA's `median_filter` mex: identical output, O(n log n) instead of O(n × window) (500x faster at TPS's largest window). Opt in with `KR_FAST_MEX=1`. |
| `tools/whiten_golden.c`, `scripts/whiten_golden.sh` | Runs NASA's TPS through whitening on a real star (Octave) and compares the C port duration by duration. |
| `ref/` | NASA's unmodified `fold_time_series_algorithm.h`, compiled three ways for side-by-side comparison. |
| `patches/` | Fixes to NASA's MATLAB, as patches applied to a checkout of NASA's repo (no NASA files are copied into this repo). |
| `tests/c/` | Kernel equivalence against NASA's C code; phase-count regression over 1.8M DR25 periods. |
| `tests/octave/` | MATLAB-side regressions, run in GNU Octave against NASA's original and the patched code; `tests/octave/whiten/` holds the whitening goldens. |
| `tests/asan/` | AddressSanitizer demo of NASA's buffer overrun. |

## Run

```bash
sudo apt install build-essential octave octave-dev octave-statistics octave-signal libfftw3-dev
scripts/get_nasa_code.sh          # sparse clone of NASA's TPS, common, PDC/DV helpers
make test                          # full DR25 grids at stride 60 (~2 min on 2 cores)
make quick                         # stride 600
scripts/whiten_golden.sh 5780885   # whitening port vs NASA's TPS on Kepler-7 (~10 min; KR_FAST_MEX=1: ~5)
```

## Bugs found in NASA's code so far

| # | Bug | Where | Effect | Test |
|---|---|---|---|---|
| 1 | Phase loop advances by repeated float addition and can write past its buffer, or skip the last phase | `fold_time_series_algorithm.h` via `fold_phases.c` | Memory overwrite in the MATLAB process. It hits the shortest trial period of the 2.5 h (overrun) and 3.0 h (skip) searches, because there P/step = 1/(0.16 × 0.05) = 125 exactly and rounding decides the count. | `test_regression_phase_count`, `asan_overflow_demo` |
| 2 | Phase search masks peaks without wrapping around phase 0/P; peak-centering can land on a masked zero | `locate_strongest_statistics.m` | Same transit returned up to 3 times; search stops early and skips real signals at that period | `test_phase_search` |
| 3 | Appending missing required durations concatenates a row with a column | `compute_trial_transit_durations.m` | Crash when 2+ required durations are missing and given as a row (not triggered by DR25 settings) | `test_duration_list` |
| 4 | Single-event path converts a 1-based index to time; the rest of TPS uses 0-based phase | `fold_statistics_and_apply_vetoes.m` | Single-event epochs 9.81 minutes late | `test_epoch_offset` |
| 5 | Transit count and search-loop count stored as `int8` | `collect_results_for_dawg_file.m` | Diagnostics record 127 for any candidate with more transits (periods under ~11 days) or more search loops (up to 1000) | `test_int8_counts` |
| 6 | MES histogram divides by the number of nonzero MES values without checking for zero | `fold_time_series_algorithm.h` | All-NaN histogram for a star with no valid phase at a duration (heavy gaps). Minor; kfold returns zeros | `test_api_edges` |
| 7 | Release skew: `augment_outlier_vectors` calls `fill_outliers` with 6 arguments, but the released `fill_outliers` declares 5 while its body uses the 6th (`fittedTrend`) | `@waveletClass/private/fill_outliers.m` | The released search crashes after its first detection. The released code is not exactly what produced DR25 (also: `local_max`, called by TPS, is missing from the release) | gate 3b runs (patched by `scripts/gate3b_nasa_tps.sh`) |
| 8 | `windowSize = windowSize--;` is undefined behaviour in C; gcc and clang leave the window unchanged, so the intended "make even windows odd" never happens | `tps/search/mex/median_filter.c` | Every noise estimate except the first wavelet band uses an even window: the lower median of an asymmetric window. On Kepler-7 the median noise estimate (CDPP) comes out 1.5% lower than with the intended odd window at 1.5 h (0.04% lower at 15 h), so single-event statistics at short durations are about 1.5% higher; locally, near transits and gaps, whitening coefficients differ by up to 80%. Consistent across stars, so not a missed-planet bug, but it shifts the effective threshold | `whiten_units` (with `WH_ODD_FIX=1` the 24 even-window cases fail); effect: `WH_ODD_FIX=1 build/whiten_golden DIR` |
| 9 | `identify_positive_outliers` reuses `nCadences` for the number of above-threshold cadences, then compares cadence indices with it as if it were the light-curve length | `@tpsClass/compute_cdpp_time_series.m` | Negligible: a positive-outlier spike at the very end of the light curve (or one with no later flux rise) gets no trailing padding | reproduced in `wh_positive_outliers` |

## Results so far

- Kernel equivalence across all 14 DR25 pulse durations (~70,000 trial periods at
  stride 60): zero unexplained differences in best period or phase; MES within 5e-7.
- With identical inputs, the only kernel differences are NASA's phase-count misfires (bug 1).
- **Gate 3a, real data (Kepler-7, Q0-Q17, 71,964 cadences):** NASA's fold kernel and kfold
  agree on all trial periods at 3.0 h, 5.0 h and 6.0 h (857,049 periods; MES within 6e-8 relative,
  zero best-phase differences). Both find Kepler-7b at 4.8855 d (published 4.88549 d), epoch within
  4 minutes of the published one. Inputs from `tools/make_ses.py`, a simple robust whitener, not
  NASA's wavelet whitener (gate 3b). Run: `python3 tools/make_ses.py <fits dir> 5.0 k7 &&
  build/fold_real k7 5.0 71964`.
- Secondary outputs (min-MES lag, mean MES estimate, valid-phase fraction) also match,
  except at periods where NASA's running-sum lag ran a different number of phases.
- kfold rejects bad inputs (period/step <= 0, negative lag, n over 4,194,304 samples, bad
  histogram spec) instead of looping forever or overflowing; checked under ASan + UBSan.
- Fixed-point positions need at least 28 fractional bits to match NASA; 40 are used.
- **Whitening port (gate 3b, part 1), Kepler-7, all 14 DR25 durations:** NASA's TPS run unmodified
  under Octave through `compute_cdpp_time_series`, then `src/whiten.c` on the same stitched inputs.
  Extended flux identical; whitening coefficients within 7e-14 relative; correlation and
  normalization series within 4e-15 of their maxima; single-event statistics within 4e-13 sigma;
  whitened flux and the 41 positive-outlier ("haircut") cadences identical. NASA's code took 279 s for
  the 14 durations (235 s of it in `median_filter`); the C port takes 2.7 s on one core.
- Unit goldens against NASA's code (`whiten_units`): `moving_circular_mad` bit-identical on 79 cases
  (even/odd windows, ties, median subtraction, whole-series branch), quarter extension by
  reflection bit-identical on 55 cases, super-resolution trial pulses within 2e-16 for 43 widths.
- `median_filter_fast` equals NASA's `median_filter` on 197 cases (ties, zeros, signed zeros, tiny
  values); n = 30,000 with a 9,000-sample window takes 5 ms instead of 2.7 s.

## License

This project's own code: MIT (see `LICENSE`). NASA's Kepler pipeline is under the NASA
Open Source Agreement 1.3 and is fetched from NASA's repository, not redistributed here.
