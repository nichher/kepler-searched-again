- **HIGH / sure** — `src/gapfill.c:955,1077-1078,1103`
  - Code: `ALLOC(fpe, 64);` ... `for (int k = 0; k < nk; k++) fpe[k] = sq_el(unc[ar[keep[k]] - 1], nk); nfpe = nk;` ... `sqrt(vmin_nan(fpe, nfpe))`
  - Failure: in the AR fallback path (`useFallback`, e.g. singular `Ri` or NaN coefficients), `nk` can exceed 64. `nk` counts lags from both sides of the gap and can be up to `2*mo` or more (up to the correlation-window length). Writing `fpe[0..nk-1]` overflows the 64-double heap allocation, and line 1103 reads past it.
  - Fix: allocate `fpe` with at least `max(64, n)` elements (or `nk` when needed), or cap/track the fallback values without indexing past 64.

- **HIGH / likely** — `src/gapfill.c:549-556` (`gf_identify_astrophysical_events`)
  - Code: `gf_identify_giant_transits(flux_in, gaps, ...);` ... `for (int i = 0; i < n; i++) if (!gaps[i]) { s += flux[i]; m++; }` ... `flux[i] = 2 * meanFlux - flux[i];`
  - Failure: if `flux_in[i]` is NaN while `gaps[i] == 0`, the first call internally treats that cadence as a gap (`gf_identify_giant_transits` copies `gaps` and sets it for NaN), but the caller still uses the original `gaps`. `meanFlux` then becomes NaN, and line 556 turns every non-gap `flux[i]` into NaN. The second call then marks all points as gaps and finds no micro-lensing/positive events.
  - Fix: construct an effective gaps mask `gaps_eff = gaps || isnan(flux_in)` and use it for the first call, `meanFlux`, the flip, and the second call.

- **MED / likely** — `src/gapfill.c:490-496,518` (`gf_identify_giant_transits`)
  - Code: `int have_trend = trend_in != NULL; ... isolate_giant_transits(..., trend_out, &have_trend, ...); ... chunkLen = round(chunkLen / 2);`
  - Failure: when `trend_in == NULL`, the first `isolate_giant_transits` fits `trend_out` and sets `have_trend = 1`. `isolate_giant_transits` only refits the trend when `!*have_trend` (`src/gapfill.c:415`). Therefore, on the next iteration after `chunkLen` is halved, the trend is not recomputed and `gt` is recomputed from the same trend, so the duty cycle does not decrease; the loop just halves `chunkLen` until exit. High-duty giant-transit cases end with the same untrimmed mask instead of retrying with the smaller chunk length.
  - Fix: keep a separate per-iteration flag: use `1` when `trend_in != NULL`, otherwise set it to `0` before each `isolate_giant_transits` call so the new `chunkLen` is actually used.

- **MED / sure** — `src/kfold.c:99-102` (`kf_fold_periods`)
  - Code: `double x = (mes - hs->hist_min) / hs->hist_bin; ... if (x > -1.0 && x < (double)nb) { int hi = (int)x; if (hi >= 0) local[hi]++; }`
  - Failure: a value just below `hist_min`, e.g. `mes = hist_min - 0.2*hist_bin`, gives `x = -0.2`. It passes `x > -1.0`; C truncation gives `(int)x == 0`, so `hi >= 0` passes and the value is wrongly counted in histogram bin 0. Values in `(-1,0)` should not be in the histogram.
  - Fix: require `x >= 0.0 && x < (double)nb` before casting (or use `floor(x)` with the corresponding check).

- **MED / likely** — `scripts/whiten_golden.sh:28`
  - Code: `octave-cli -q "$OUT/run.m" 2>&1 | grep --line-buffered -v -E '^warning|shadows a core|^    /usr|load_packages|pkg at line|called from|^$'`
  - Failure: with `set -euo pipefail`, if Octave succeeds but prints no line that survives the filter (common for this quiet script), `grep -v` exits 1. The pipeline therefore fails and the script aborts before `build/whiten_golden` runs.
  - Fix: make the grep stage return success when it has no output while still preserving Octave failures, e.g. pipe through `{ grep ... || true; }` (under `pipefail`, a nonzero Octave status still fails the pipeline).
