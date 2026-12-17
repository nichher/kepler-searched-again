- **Severity:** LOW  
  **Confidence:** sure  
  **File/line:** `src/mex/fill_short_gaps.c:14-18` — `mode_get()` returns `0` (C port) for any unrecognised `KR_GAPFILL_MODE`.  
  **Failure:** Setting `KR_GAPFILL_MODE=chek` (typo) or `check ` silently selects the C port instead of the m-file/check mode. Discrepancies that `check` was meant to detect are never logged, and the run returns C-port results.  
  **Fix:** Treat unknown modes like `piecewise_robustfit_timeseries.c` does: warn once and `return 1;` (m-file) instead of `return 0;`.

- **Severity:** LOW  
  **Confidence:** sure  
  **File/line:** `src/mex/identify_astrophysical_events.c:11-16` — `mode_get()` has the same fallback: `return 0;` for unknown `KR_GAPFILL_MODE`.  
  **Failure:** A typo in `KR_GAPFILL_MODE` silently bypasses the named m-file reference and check mode, using the C port without notification.  
  **Fix:** Warn once and return `1` for unknown values, as in `piecewise_robustfit_timeseries.c`.
