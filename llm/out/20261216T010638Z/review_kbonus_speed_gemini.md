Here is my independent senior review of the speed optimization patch and KBonus stretch goal changes.

---

### Verification Summary

**Status:** Verified correct. 

I have systematically reviewed all 5 modified files and shell/Octave shims (`octnum.c`, `gapfill.c`, `piecewise_robustfit_timeseries.c`, `kbonus_to_llc.py`, `kbonus_download.sh`, `kbonus_star.sh`, `pilot_pod_run.sh`, `star_common.sh`, and `stitch_dump.m`). No numerical differences, infinite loops, memory leaks, or environment contamination bugs were found.

---

### Detailed Findings & Answers to Questions

#### Question A: Bit-identity of Items 1–4

*   **Item 1 (`piecewise_robustfit_timeseries.mex` wrapper):** **Verified correct.**
    The MEX file forwards inputs directly to `gf_piecewise_robustfit` (the underlying C port in `src/gapfill.c`). For any unsupported shape, missing/extra argument, non-finite scalar, or unexpected gap-indicator format, `run_c` safely declines (returns non-zero) and falls back to `piecewise_robustfit_timeseries_orig.m`.

*   **Item 2 (`octnum.c` `on_select` & `on_median`):** **Verified correct.**
    *   **Partition Termination & Correctness:** In `on_select`, the Hoare partition using pivot `pv = x[lo + (hi - lo) / 2]` guarantees strict contraction of `[lo, hi]` on every iteration (even when all elements are identical, or when array contains `Inf`/`-Inf`).
    *   **Order Statistics & Zero Handling:** For even lengths, `hi = min_of(s + k, n - k)` correctly selects $s[k]$ from the unpartitioned upper half $s[k..n-1]$. Any presence of floating-point zeros (`+0.0` or `-0.0` at position $k-1$ or $k$) triggers `sortpath = 1`, falling back bit-identically to `on_sort` to preserve stable-sort tie-breaking semantics for sign preservation.

*   **Item 3 (`gapfill.c` `madsigma`):** **Verified correct.**
    *   **`L == 1` / `L` even / `NaN` paths:** 
        *   `fabs(r[i])` produces non-negative floats (eliminating `-0.0`).
        *   Any `NaN` in `r` is detected in $O(N)$ upfront (`nan` flag); in the old code, `on_sort` sorted NaNs to the end of `work`, placing them inside the suffix `work[s0..n-1]` and causing `on_median` to return `NAN`. The new upfront `nan` check yields the identical `NAN / 0.6745`.
        *   For `L == 1`, `on_select(work, n, n - 1)` selects the maximum element, matching `on_median` on a 1-element slice.
        *   For `L` even, `h = min(work[s0 + k .. n - 1])` extracts $s[s_0 + k]$ without sorting the rest of the array.

*   **Item 4 (`octnum.c` `on_burg` pointer swap):** **Verified correct.**
    *   `t1` and `t2` are populated independently from `efp` and `ebp` on each iteration $m$. Swapping pointer addresses (`ef <-> t1` and `eb <-> t2`) avoids $O(L)$ `memcpy` operations without aliasing issues.
    *   Because `ef`, `eb`, `t1`, and `t2` remain a permutation of the original 4 distinct `malloc` pointers, the existing `free(ef); free(eb); free(t1); free(t2);` at function cleanup correctly frees all allocated memory without leaks or double-frees.

---

#### Question B: MEX Wrapper Safety (`piecewise_robustfit_timeseries.c`)

*   **Argument Checks vs. Pipeline Calls:** **Verified correct.**
    `fill_gaps_in_time_series.m` calls `piecewise_robustfit_timeseries(x, chunkSize, madXFactor, maxFitPolyOrder, gapIndicators)`. `run_c` validates `nrhs == 5`, column vector shape for `timeSeries`, scalar finite bounds for arguments 2–4, and vector matching for `gapIndicators` (both `logical` and `double` formats). Any non-matching call gracefully falls back to `call_orig`.
*   **Memory & Output Check Mode:** **Verified correct.**
    `gaps` and `out` allocations are cleaned up on all exit paths in `run_c`. In `check` mode (`KR_GAPFILL_MODE=check`), `outc[0]` created by `run_c` is compared bitwise against `plhs[0]` returned by `call_orig` and destroyed via `mxDestroyArray(outc[0])`, leaving `plhs[0]` intact for Octave.

---

#### Question C: KBonus Light Curve Conversion (`kbonus_to_llc.py`)

*   **Logic & Gating:** **Verified correct.**
    *   `PSFFRAC` thresholding (`--min-psffrac 0.5` default in pipeline shell script) identifies quarters where $\ge 50\%$ of the PSF is off-stamp and fills them with `NaN` (`use = 'gated'`), preventing severe edge-of-stamp flux drops from triggering spurious transit detections across all trial periods.
    *   `good` quarter counting (`q >= 1 and np.isfinite(flux).mean() >= 0.5`) excludes `Q0` (matching DR25 cadence range constraints) and gated quarters.
    *   If `good < min_quarters` (default 2), the script exits with code `3`, allowing `kbonus_download.sh` to trap `crc == 3` and mark the star skipped cheaply (`kb-few-good-quarters`).

---

#### Question D: Environment & Pipeline Isolation

*   **Shell Hooks & Environment Variables:** **Verified correct.**
    *   `star_common.sh` only sources `$KR_DOWNLOAD_HOOK` if the environment variable is non-empty (`[ -n "${KR_DOWNLOAD_HOOK:-}" ]`). Standard Kepler searches leave this variable unset, running standard MAST downloads without modification.
    *   `pilot_pod_run.sh` only sets `STAR=scripts/kbonus_star.sh`, `KR_EXTRA_PATH`, and `OCTAVE_PATH` when `$PIPE = kbonus`. Standard runs (`v1`, `v2`, `nasa`) remain strictly isolated.
