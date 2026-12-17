- **HIGH, sure — commits 13f4eb82 and b7bb063d, `tools/analysis/vet_periodic.py` (~lines 275–291).** The new crowd scaling is applied to the measured `dq`, `vd`, and `cds_pix`, but `fix_dq` is still an unscaled PDC-depth/error map. In the null-epoch path, `dq, vd_sel = fix_dq[int(q)]` overwrites the scaled values, and `cds_pix` is zeroed. For CROWDSAP != 1, the fixed depth is too large by `1/cq` and the depth-error/selection term is wrong, so null calibration and offset significance are biased. Fix: when using `fix_dq`, multiply its depth by `cq` and its variance/depth error by `cq²`; apply the same scaling to `vd_sel`.
- **LOW, sure — commit b7bb063d, `tools/analysis/scorecard_summary.py` (~line 75).** The new `--fa-expected` sanity check only rejects `p > exp`. If a file has more rows than the per-file expectation but few passes, it prints a negative “missing” count and does not fail. Fix: also reject `len(m) > exp` (or report extra rows explicitly).
- **LOW, sure — commit 532f4976, `tools/analysis/diff_image_periodic.py` (~lines 282–288).** The NaN-depth-error guard sets nonfinite groups’ weights to zero, but if every group has nonfinite `depth_err_ppm`, `w.sum()` is zero; the combined depth then divides by zero and `depth_err_ppm` becomes `inf`/invalid. Fix: require `w.sum() > 0`; otherwise set the combined depth/error to NaN and mark the combination unavailable.
- **MED, sure — commit 7a7af8b2, `scripts/launch.sh` (~lines 53–57).** In the “rate unknown or over MAX_RATE” branch, an unconfirmed deletion is reserved only when `rate` is nonempty: `[ -n "$rate" ] && ledger_pod "$HOURS"`. If the API returned no rate and `rp_del` fails, the pod may run to `stopAt` at unknown cost while no reservation is added, so the budget guard can launch more pods. Fix: whenever deletion is not confirmed, add a conservative reservation even if `rate` is missing (e.g. reserve `MAX_RATE * HOURS` or explicitly record unknown-rate exposure).
- **LOW, sure — commit 130e4eb0, `src/octnum.c` (~line 496).** The new NaN guard for nearest interpolation is only after the `nx < 2` branch. With exactly one point (`nx == 1`), a NaN query still returns `y[0]`, contradicting the stated Octave-compatible behavior. Fix: check `isnan(xi[k])` before returning `y[0]` in the `nx < 2` branch (`nx == 1 && !isnan(xi[k]) ? y[0] : NAN`).

Commit status:
01 13f4eb82 — PROBLEM  
02 b7bb063d — PROBLEM  
03 532f4976 — PROBLEM  
04 7a7af8b2 — PROBLEM  
05 130e4eb0 — PROBLEM  
06 ce6903f7 — OK  
07 2b7cda97 — OK  
08 f1c3d395 — OK  
09 a8d1def3 — OK
