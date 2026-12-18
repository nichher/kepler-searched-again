Here is the independent review of the big-run bundle for the KBonus background-star search.

---

### Verified Correct

* **`glitch_veto.py`**: Merging of overlapping glitch mask intervals, binary search indexing (`masked()`), BKJD/MJD conversion (`epoch_mjd - 54832.5`), and mapping quarter boundaries (`QB`) to cached quarter files were verified correct.
* **`anom_addon.py`**: Extraction of time, PDC, SAP flux, and quality arrays across cached quarter FITS files into a time-sorted `.npz` archive for `weird_features.features()` is verified correct.
* **`runner_changes.diff`**: Machine offer filtering (JQ logic for geolocation and offer IDs), pull extensions, and `pod_batch.sh` archiving correctly capture per-pass subdirectories (`p_*`), anomaly output, and failure logs.
* **Token Security**: `GH_TOKEN` is used exclusively on the runner (`res_git.sh`) and is never exported to or accessible from the rented Vast machines.

---

### Findings

#### 1. [HIGH] `cache_variant.py:57-63`: False-alarm `scramble` cache leaves missing quarters and Q0/Q17 with un-scrambled real light curve data

* **File and lines**: `cache_variant.py:57-63`
* **What goes wrong & when**: 
  1. Line 63 (`d[c][:] = new`) is indented *inside* the `if qs in data and c in data[qs]:` block (line 60). If target quarter `q` (e.g. Q1) was observed, but destination quarter `qs = dest_quarter(q)` (e.g. Q13) was missing/unobserved for that target, `qs in data` is `False`. The `if` block is skipped, leaving `d[c][:] = new` unexecuted. Quarter `q` retains its original real light curve data instead of being filled with NaNs.
  2. For quarters Q0 and Q17, `1 <= q <= 16` (line 57) is `False`, leaving their data columns untouched with real data.
  
  When `vet_pilot.sh` vets a false-alarm candidate from the `scramble` pass, missing or out-of-bounds quarters retain real, un-scrambled transit signals. This causes false-alarm detections to be vetted on real light curve data.
* **Smallest fix**:
  Ensure `new` (all NaNs or 0 for quality) is always assigned to `d[c][:]` regardless of whether `qs` was observed or `q` is outside 1–16:
  ```python
  elif mode == 'scramble':
      new = np.zeros(n, d[c].dtype) if c == 'SAP_QUALITY' else np.full(n, np.nan, d[c].dtype)
      if 1 <= q <= 16:
          qs = dest_quarter(q)
          if qs in data and c in data[qs]:
              m = min(n, len(data[qs][c]))
              new[:m] = data[qs][c][:m]
      d[c][:] = new
  ```

---

#### 2. [HIGH] `bigrun_star.sh:28` & `bigrun-vast.yml:90-93`: Incomplete star runs exit immediately on retry, skipping unfinished passes

* **File and lines**: `bigrun_star.sh:28` (and `bigrun-vast.yml:90-93`)
* **What goes wrong & when**: 
  When a star run experiences a partial failure (e.g., a pass times out or hits `STOP_NEW`), `bigrun_star.sh` writes a top-level summary file `$OUT/stars/$PID.txt` containing `pass <name> no-result` or `pass <name> not-started`.
  `bigrun-vast.yml` (line 92) correctly detects these partial failures and places the PID into `retry.txt`.
  However, when `bigrun_star.sh` is invoked again for that PID, line 28:
  ```bash
  if [ "${FORCE:-0}" != 1 ] && [ -f "$OUT/stars/$PID.txt" ]; then echo "$PID: summary exists" >&2; exit 0; fi
  ```
  sees that `$OUT/stars/$PID.txt` exists and exits `0` immediately without executing any passes. The missing passes are never retried and are silently skipped forever.
* **Smallest fix**:
  Do not exit early in `bigrun_star.sh` if `$OUT/stars/$PID.txt` contains incomplete/failed pass status lines:
  ```bash
  if [ "${FORCE:-0}" != 1 ] && [ -f "$OUT/stars/$PID.txt" ] && ! grep -qE '^pass [a-z]+ (no-result|not-started)' "$OUT/stars/$PID.txt"; then
    echo "$PID: summary exists" >&2; exit 0
  fi
  ```

---

#### 3. [HIGH] `gostop.py:21-24`: `OverflowError` in `pois_sf` when candidate count in a period bin exceeds 170

* **File and lines**: `gostop.py:21-24`
* **What goes wrong & when**: 
  In `pois_sf(n, mu)`, line 24 evaluates:
  ```python
  1.0 - sum(math.exp(-mu) * mu ** k / math.factorial(k) for k in range(n))
  ```
  When `n > 170` (e.g., in a large run where a period bin collects > 170 real candidates), `math.factorial(k)` for $k \ge 171$ produces a large integer ($> 1.79 \times 10^{308}$). Python attempts to convert this integer to a 64-bit float during division, raising `OverflowError: int too large to convert to float` and crashing `gostop.py`.
* **Smallest fix**:
  Compute the Poisson cumulative probability iteratively without computing large factorials directly:
  ```python
  def pois_sf(n, mu):
      if n <= 0:
          return 1.0
      term = math.exp(-mu)
      s = term
      for k in range(1, n):
          term *= mu / k
          s += term
      return max(0.0, 1.0 - s)
  ```
