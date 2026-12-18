## B_anom.diff
No bugs found in the changed interval merging / `nshared` unique-KIC logic. `nshared` now excludes the current KIC correctly and the `weird_score` interval merge makes the binary-search mask valid.

## B_cbp.diff

- **File:** `tools/analysis/cbp/cbp_pixcheck.py`, lines 398 and 454 — **severity: high**  
  `re.search(r'-(\d+)$', me[0]['Dataset Name'])` fails for the normal MAST dataset name such as `kplr006922446-2009166043257_llc.fits` because the string does not end in digits; `re.search` returns `None` and `.group(1)` raises `AttributeError`. The same failure occurs in the neighbour loop.  
  **Minimal fix:** use `r'-(\d+)_llc\.fits$'` (or split off `_llc.fits`) before constructing `lc_key`.

- **File:** `tools/analysis/cbp/cbp_search.py`, lines 910–911 — **severity: medium**  
  For injections, `e['masked']` is `1` when the injected event falls in masked/absent data, then is copied into `cover`. Thus `cover=1` means “injected into masked data” and visible injections get `cover=0`, the opposite of the field’s meaning everywhere else. Any downstream `cover >= 0.75` selection keeps the invisible injections.  
  **Minimal fix:** keep `masked` as a separate output field and compute `cover` as the actual fraction of cadences covered around the injection time.

- **File:** `tools/analysis/cbp/cbp_search.py`, lines 646–656 — **severity: medium**  
  `in_intervals` assumes sorted, disjoint intervals. With `glitch_intervals.csv` containing a nested interval such as `[0,10]` and `[5,6]`, `in_intervals(t=7)` finds the later interval and returns `False` even though `t` is inside `[0,10]`.  
  **Minimal fix:** merge overlapping/nested intervals in `load_mask` exactly as `weird_score.py` now does.

## B_roman.diff

- **File:** `tools/roman/neighbours.py`, line 188 — **severity: high**  
  For a Roman filename such as `r0000101001001001001_wfi01_f158_cal.asdf`, the program is the 5-digit field after `r` (`00001`), but `n[2:6]` extracts `0001`. The constructed S3 URL `roman/public/0001/L4/...` is wrong, so `urllib` 404s and the script crashes.  
  **Minimal fix:** derive the program from the inventory mapping or use the correct filename slice (e.g. `n[1:6]` for standard 5-digit programs).

- **File:** `tools/roman/overlap.py`, line 233 — **severity: medium**  
  `fps[k]['n'].split('_')[3]` is `cal.asdf` for `r..._wfi01_f158_cal.asdf`, so the `filters` column is always wrong and loses `f158`/`f106`/etc.  
  **Minimal fix:** use `split('_')[2]` or regex `_(f\d+)_` to extract the filter.

## B_second_vetter.diff

- **File:** `tools/analysis/second_vetter.py`, lines 41–43 / 153–156 — **severity: medium**  
  `features()` deduplicates `views` with `unique_by_key(v, 'views')`, but `m` is not deduplicated in `score()` (and in `train()` only when `--labels` is supplied). For a metrics CSV with two signals on one star whose periods differ by `<1e-5 d`, both metric rows remain, the views for that key are dropped, and `score` emits rows with all view-derived features as NaN instead of dropping the colliding rows as documented.  
  **Minimal fix:** call `m = unique_by_key(m, 'metrics')` at the start of `features()` or in both `train()` and `score()` before reindexing.

## B_single_transit.diff

- **File:** `.github/workflows/st-run.yml`, lines 103–104 — **severity: high**  
  The input conversion reads `r['st_radius']`, `r['mass']` and `r['dens']`. The standard `kepler_stellar_17.csv.gz` header uses `st_rad`, `st_mass`, `st_dens` (and not `st_radius`), so the first row raises `KeyError` and no shard can run.  
  **Minimal fix:** map the actual header names (`st_rad`, `st_mass`, `st_dens`, `kepmag`); verify with `gzip -cd kepler_stellar_17.csv.gz | head -1`.

- **File:** `.github/workflows/st-run.yml`, lines 118–122 — **severity: medium**  
  `timeout ... | tail -2 || echo "exit $?"` has no `pipefail`; `tail` exits 0 even when `st_train.py`/`st_scan.py` fails, so `|| echo` never runs and the workflow reports success while uploading empty/partial outputs.  
  **Minimal fix:** add `set -o pipefail` before these commands, or check `${PIPESTATUS[0]}` explicitly.

- **File:** `tools/analysis/single_transit/st_train.py`, lines 697–703 — **severity: medium**  
  `star_candidates` ignores its `sec` parameter and never applies the documented “next event’s SES < `sec` × best SES” isolation condition. A star with two equal-SES events that fail the double criteria (e.g. separation `< 2 d`) is still counted as a single candidate, inflating `real_single`/`flip_single` and the reported thresholds.  
  **Minimal fix:** require `len(lst) == 1 or lst[1][1]['ses'] < sec * a['ses']` before emitting `single`.

- **File:** `tools/analysis/single_transit/st_train.py`, line 589 — **severity: medium**  
  `_rows` accepts events with no SES filter, while `st_scan.py` line 496 explicitly drops events with `ses < 5`. A `ses=4.2` event is therefore included in the training/test real and flip tables but would never exist in the production scan, shifting candidate counts and thresholds.  
  **Minimal fix:** add `or e['ses'] < 5` to the filter in `_rows` (and decide whether injection completeness should use the same threshold).

- **File:** `tools/analysis/single_transit/st_ttv.py`, lines 891–895 — **severity: low**  
  `link()` tries `p2*(1-tol)` first and `break`s on the first allowed period. If the −10% period passes coverage but the exact `p2` also passes, the exact period is never tested and the recorded mismatch stays `0.10` instead of `0`.  
  **Minimal fix:** test `(p2, p2*(1-tol), p2*(1+tol))` or evaluate all three and keep the smallest mismatch.
