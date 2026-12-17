## Findings

1. **critical — `tools/analysis/microlens_search.py:123-132` (called at 388, 437)**  
   The “lone single-cadence outlier” clip removes the most microlensing-like events before filtering. It flags any point more than `6*s` from the mean of its two neighbours, with no coherence check. A point-like 2 h FWHM, small-`u0` event with amplitude ~1% in 30 ppm Kepler noise has central exposure values roughly `0.5, 0.74, 1.0, 0.74, 0.5` times the peak; the peak is ~2600 ppm above the neighbour average, far above `6*s ~ 180 ppm`, so its peak and often wings are clipped. This biases both real detection and the injection recovery table against exactly the short/high-amplitude events the pilot claims to search for.  
   **Smallest fix:** do not apply positive lone-outlier clipping in this microlensing search, or protect excursions whose immediate neighbours are also elevated relative to outer neighbours. Negative-only clipping is a simpler safe compromise.

2. **high — `tools/analysis/microlens_search.py:392,439-447` (also 369)**  
   Injection recovery uses only truncated lists. `run_filter()` returns all merged events, but `_search()` stores only `top` (default 5), and injection `near`/`hit_any` are computed from `r['top']`; `hit_ml` can only use the first `n_vet` (default 3). Concrete case: an active star has six noise peaks with larger `znorm` than an injected event; the injected event is found with `znorm >= min_z` but rank 6, so `hit_any=False`. If it would pass vetting but ranks 4, it is recorded as `unvetted` and `hit_ml=False`.  
   **Smallest fix:** return the full `ev` list privately from `_search()` for injection bookkeeping, and use it for `near`; optionally shape-test all events inside the injection window before assigning `hit_ml`.

3. **medium — `tools/analysis/microlens_search.py:370-378`**  
   The repeat veto counts unvetted events as evidence of repeats. Only the first `n_vet` events have `asym` set; events beyond that are included in `sim` and can force `verdict='rejected'`. Concrete case: top event is a
