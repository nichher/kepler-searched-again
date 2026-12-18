### Summary of Findings

---

### 1. Missing `__syncthreads()` in CUDA screening kernel (`A_gapskip_searchcore.diff`)
* **File:** `src/kfold_cuda_screen.cu`, line 95 (diff context lines 94–98)
* **Severity:** High
* **Failure scenario:** On GPUs running `screen_kernel`, thread 0 calculates and writes `seg_closed`, `seg_open`, `seg_begin`, and `seg_end` into shared memory inside `if (t == 0)`. Threads $t > 0$ read `seg_closed` and `seg_open` at lines 98–99 without waiting for thread 0 via `__syncthreads()`. Threads $t > 0$ read uninitialized shared memory, resulting in non-deterministic garbage segment counts/bounds, wrong accumulator sums, out-of-bounds reads, or kernel crashes.
* **Minimal fix:** Insert `__syncthreads();` immediately after the `if (t == 0) { ... }` block (before line 98):
  ```cpp
          shared_count = 0;
      }
  +   __syncthreads();
      int first_zero = INT_MAX;
  ```

---

### 2. Missed injections excluded from completeness denominator (`A_bigrun_paid.diff`)
* **File:** `tools/bigrun/gostop.py`, line 783
* **Severity:** High
* **Failure scenario:** When parsing `injmes` lines from `p_inject`, unrecovered/missed injections record `none` for measured MES `meas`. Calling `float(x[x.index('meas') + 1])` inside the single `try` block raises `ValueError`, causing `except (ValueError, IndexError): continue` to skip `n += 1`. Missed injections are omitted from the total count $n$, artificially inflating completeness `comp = k / n` (often to $1.0$) and incorrectly triggering the `GO` gate decision.
* **Minimal fix:** Separate the parsing of expected MES ($E$) from measured MES ($M$) so $n$ is always incremented for valid expected MES:
  ```python
  try:
      E = float(x[x.index('exp') + 1])
  except (ValueError, IndexError):
      continue
  if 8 <= E < 12:
      n += 1
      try:
          M = float(x[x.index('meas') + 1])
          k += M >= 7.1
      except (ValueError, IndexError):
          pass
  ```

---

### Verification Summary
* **`A_bigrun_paid.diff`:** Verified correct for `anom_addon.py` NPZ formatting, `cache_variant.py` FITS quarter transformations, `glitch_veto.py` BKJD interval overlap logic and `slb_filter.py` stellar physics calculations ($M_*$, $R_E$, crossing times, and MJD epoch mapping).
* **`A_gapskip_searchcore.diff`:** Verified correct for math, range ceiling/floor bounds, and closed/open segment event unrolling logic in `src/kfold_gapskip.h` and `tests/c/test_gapskip.c`.
* **`A_kbonus_share_paid.diff`:** Verified correct (`kbonus_download.sh` shared cache save/restore, `pilot_pod_run.sh` variant subshell execution, and `kbonus_vast_machine.sh` cost ranking).
* **`A_vet_secmode.diff`:** Verified correct (`vet_periodic.py` secondary significance modes `scaled`/`raw`/`tier` and non-numeric value formatting in `cfg`).
