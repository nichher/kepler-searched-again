**weird_score.py**
- **L66–70 (`in_mask`)**: Assumes mask intervals are non-overlapping and sorted by start. For overlapping intervals, e.g. `(0,10),(5,6)`, `t=7` picks the second interval (`k=1`) and tests `7<=6`, returning False though `(0,10)` covers it. Same bug in **stage1.py L10–12** and **inject.py L12–14**. Fix: merge intervals first, or use cumulative `max(end)` / scan all overlapping starts.
- **L84–87**: If all stored top events are masked, `keep=[]`, so `default=1.0` sets `*_max=log10(1)=0` even when `n_*` after decrement is still >0. The true max may be from event 6+. Also `n_*` is only lowered by masked top-5 events, not all masked events; the comment admits this is a lower bound, so it is not an exact recomputation. Fix: if no unmasked top event remains but count >0, mark max unknown/drop from ranking or recompute from the light curve; do not silently set 0.

**stage1.py**
- **L24/L58**: `nshared` counts events from `allt` and subtracts only one own event. A single other star with several top events in ±0.25 d inflates `k`; the same star’s own other events also remain counted. `weird_score.py` correctly uses distinct owners. Fix: build `(time, owner)` and count distinct owners excluding the current star.
- **L69**: If `sel` is empty, `list(sel[0].keys())` raises IndexError. Fix: use a fixed field list.
- **L58 Poisson test**: `poisson.sf(k-1, lam)` is `P(X>=k)`, so the one-sided meaning is correct; the owner counting above is the bug.

**stage2.py**
- **L34**: Paczynski `u0` upper bound 3 permits very low-magnification shapes (`Amax-1~0.017` at `u0=3`), degenerate with a smooth baseline/linear trend; with `fs` up to 10 it can fit slow bumps as microlensing. Fix: cap `u0` near 1 (or reject `u0>1` in `credible`) and keep physically plausible `fs`.
- **L57**: For the flipped control, SAP is checked by reflecting raw `pdc/sap` around their medians and calling `sap_ratio(..., +1)`. If `sap_ratio` cleans/normalizes using its own medians or expects the same sign argument as the fit, this is not guaranteed identical to passing the negated cleaned flux. Safer/symmetric fix: compute SAP on the original `z` with `sign`, or mirror exactly the same `clean` normalization used for the fit.

**inject.py**
- **L26–30**: `snr` is the pre-detrend peak amplitude. `features()` uses a 3-day running median, so for `tE` approaching 3 d the median absorbs much of the injected event; actual `depth_sigma` can be far below `snr`, making high-SNR injections unrecoverable. Fix: restrict `tE` to ≪ median window, or evaluate/scale amplitude after the same detrending.
- **L57**: If no stars were processed, `out[0]` raises IndexError. Fix: fixed fieldnames or guard empty.

**qfetch.py**
- **L24**: `cand = [known in want] or [unknown]` skips unknown timestamps when at least one known timestamp is in `want`. Example: `want=[5,6]`, TS knows Q5 but not Q6 → only Q5 downloaded, saving an incomplete file. Fix: `if TS.get(ts) in want or ts not in TS`.
- **L18**: Cache key is only `<kic>.npz`. A LIST with the same KIC at two times/quarters returns the first file for both; concurrent threads can also race and overwrite. Fix: key by `(kic, quarter)` or `(kic,t)`, write atomically, and verify cached `quarter` covers `t`.
- **L9/L29**: Shared `TS` dict has no lock. CPython item assignment is atomic, but the `get`/fallback decision is check-then-act and can download duplicates or skip with the L24 bug. Fix: precompute timestamp→quarter serially or protect with a lock.

Tie-break `lexsort((-tb, -round(weird)))` is ordered correctly: last key is primary.
