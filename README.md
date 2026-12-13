# Kepler TPS rewrite

A validated rewrite of the transit search (TPS) from NASA's open-source
[Kepler Science Data Processing Pipeline](https://github.com/nasa/kepler-pipeline),
aimed at re-searching the full Kepler DR25 data set on rented GPUs, and at three
blind spots of the original search: single/double transits, transits with timing
wobbles, and signals NASA's vetter rejected.

Status: **gates 1–2 of the test plan pass** (reference kernels and regression tests,
synthetic data). No real light curves yet.

## What's here

| Path | Contents |
|---|---|
| `src/kfold.[ch]` | Reference CPU folding kernels: int64 fixed-point positions (40 fractional bits), float32 data, OpenMP. Same outputs as NASA's three folding modes. |
| `ref/` | NASA's unmodified `fold_time_series_algorithm.h`, compiled three ways for side-by-side comparison. |
| `patches/` | Fixes to NASA's MATLAB, as patches applied to a checkout of NASA's repo (no NASA files are copied into this repo). |
| `tests/c/` | Kernel equivalence against NASA's C code; phase-count regression over 1.8M DR25 periods. |
| `tests/octave/` | MATLAB-side regressions, run in GNU Octave against NASA's original and the patched code. |
| `tests/asan/` | AddressSanitizer demo of NASA's buffer overrun. |

## Run

```bash
sudo apt install build-essential octave octave-dev octave-statistics
scripts/get_nasa_code.sh          # sparse clone of NASA's TPS + common MATLAB
make test                          # full DR25 grids at stride 60 (~2 min on 2 cores)
make quick                         # stride 600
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

## License

This project's own code: MIT (see `LICENSE`). NASA's Kepler pipeline is under the NASA
Open Source Agreement 1.3 and is fetched from NASA's repository, not redistributed here.
