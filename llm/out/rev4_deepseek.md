## Findings

### `second_vetter.diff`

- **File:** `scripts/analysis/sv_oracle.sh`, **lines 12–19**, **severity: high**  
  The script never creates `$OUT`. Running with `OUT=/tmp/sv_art` before that directory exists makes `head -1 ... > "$OUT/views_labeled.csv"` fail; because there is no `set -e`, the script continues and the final `wc`/`grep` report errors instead of producing outputs.  
  **Fix:** add `mkdir -p "$OUT"` after `set -o pipefail`.

- **File:** `scripts/analysis/sv_oracle.sh`, **lines 16–19**, **severity: high**  
  Fixed staging paths `/tmp/sv_in$i.csv` and `/tmp/sv_out$i.csv` are reused across both `fold` calls and across runs, with no cleanup or shard-completion check. Concrete scenario: `views_labeled.csv` succeeds, then in the `views_main.csv` pass shard 7 crashes before writing; the stale `/tmp/sv_out7.csv` from `views_labeled` is appended into `views_main.csv`. Even without a crash, a rerun can mix old shard output into new output.  
  **Fix:** use a fresh `mktemp -d` per `fold`, and verify every `/tmp/.../sv_out$i.csv` exists and every shard exit status is successful before concatenating.

- **File:** `scripts/analysis/sv_oracle.sh`, **line 28**, **severity: medium**  
  `find "$OUT/.." -name '*.png' -delete` deletes every PNG under the parent subtree, not only this step’s vetting plots. With `OUT=/run/steps/fold`, an unrelated `/run/steps/other/plot.png` is deleted.  
  **Fix:** restrict deletion to the known vetting output directory/path(s), or delete only under the specific directory that contains those diagnostic plots.

- **File:** `tools/analysis/fold_views.py`, **lines 94–95**, **severity: medium**  
  The `sec` view includes the primary transit for short periods. For `P=0.6 d`, `dur_h=5.5 h`, the primary sits only `0.5*P/dur = 1.31` durations from phase 0.5, inside the `±LOCAL_SPAN=2` window, so `v_sec_*` contains the primary dip at `x≈±1.31`. This corrupts the secondary feature for ultra-short-period candidates.  
  **Fix:** exclude primary-transit cadences when building `sec`, e.g. `ok & (np.abs(dt) >= dur)`, or set `sec` to NaN when the phase-0.5 window overlaps phase 0.

- **File:** `tools/analysis/second_vetter.py`, **lines 239–244 and 314**, **severity: low/medium**  
  `--labels` has `default=''` for `train`, but `train()` unconditionally uses `m['disposition']` after the optional merge. Running `second_vetter.py train --metrics M.csv --views V.csv --model model.pkl` without `--labels` raises `KeyError: 'disposition'` (metrics supposedly do not carry that column).  
  **Fix:** make `--labels` `required=True` for `train`, or raise a clear argument error when `a.labels` is empty.

### `single_transit.diff`

- **File:** `tools/analysis/single_transit/fetch_all.py`, **lines 41–46**, **severity: medium**  
  The S3 listing request is outside the `try` block. A transient network failure after retries on the `list-type=2` request makes `one()` raise; `ThreadPoolExecutor.map` then propagates and aborts the whole run instead of reporting one bad star and continuing.  
  **Fix:** put the listing/`keys` retrieval inside the per-KIC `try` block (or catch exceptions in the `map` wrapper).

### `two_source_prf.diff`

- **File:** `tools/analysis/two_source_prf.py`, **lines 197–200**, **severity: high**  
  In harmonic mode, `[x[3]['a'] for x in lst] * wa` multiplies a Python list by a NumPy array, which raises `TypeError` for a 1-D NumPy array. Same for the `b`/`wb` line. Any harmonic run with at least one per-quarter series entry crashes here.  
  **Fix:** use `np.asarray([x[3]['a'] for x in lst]) * wa` (and similarly for `b`), or `np.average(..., weights=wa)`.

- **File:** `tools/analysis/two_source_prf.py`, **lines 101–110**, **severity: high**  
  `decorrelate()` does not exclude non-finite `f` or non-finite `shifts`. A single cadence with NaN flux outside the signal mask enters `ff`, `median_filter`, and `r[out]`; `lstsq` then returns a NaN solution and the function returns all-NaN flux for that source/quarter. This is common for bad TPF cadences.  
  **Fix:** define the fit mask as `out = ~mask & np.isfinite(f) & np.isfinite(shifts[:,0]) & np.isfinite(shifts[:,1])`, interpolate/fill non-finite `f` before the running median, and require enough finite points before fitting.

### `stretch_ext.diff`

No definite bugs found. One assumption I could not verify from the diff is the `BK` offset in `t0 = 130.0 + BK + ...` (line 57) matching the time units used by `E.make_fits`/`E.EXPORT`/`E.KRS`; a single injection with printed dump time and expected TCE epoch would settle that.

### `gaia_fixes.diff`

No bugs found. The `label_overrides` both-name branch and the `conjunctions` forward walk look correct.

### `vet_v25b.diff`

No definite bugs found in the `secondary-local` calculation, the scan cut, or the half-mission check. I assumed the pre-existing test module defines the `verdict(**o)` wrapper used by the new tests; if it does not, those tests need `vp.verdict(k, ...)` instead.

### `vq_sv_oracle.diff`

No additional bugs beyond the duplicated `sv_oracle.sh` findings above. The `vq_targets` loop and `vq_summary.py` override/sweep logic look correct.

### Verified correct

- `label_overrides._match` now prevents period fallback when both KOI names are present.
- `orbit_window_single.conjunctions` terminates correctly for positive periods and preserves the strict window bounds.
- `fold_views.binned` binning/median logic and NaN handling.
- `second_vetter` KIC group split, OOF isotonic calibration flow, and model column reindexing.
- `st_search`/`st_inject` event masking, segment splitting, box-sum significance, and injection CSV column count.
- `vet_periodic` `loo_median`/`edge` change and `sec_half_min` half-mission computation.
