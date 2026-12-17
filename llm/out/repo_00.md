HIGH

1. **llm/vision_triage.py:185, 201, 290 — `--max-cost` can be exceeded by concurrent paid requests**
   - Confidence: **sure**
   - Quote: `if not model.endswith(':free') and spend.over():` / `spend.add(float((r.get('usage') or {}).get('cost') or 0))` / `ThreadPoolExecutor(max(1, len(models)))`
   - Failure: `Spend.over()` is checked before the request, but cost is added only after the response. With paid models running in parallel, and each paid `run_model` using 4 threads, many calls can pass the cap check while `spend.cost` is still below the limit; total billed cost can greatly exceed `--max-cost`.
   - Fix: reserve/check estimated cost under `Spend.lock` before launching a paid request, or serialize paid calls and re-check the cap before each request.

MED

2. **candidates/k512/onsky_centroid_v24.py:24 — per-quarter centroid shifts have the wrong sign**
   - Confidence: **sure**
   - Quote: `d,k=vp.box(-r,intr&sel); en=vp.noise_per_window(r,oot&sel&np.isfinite(r),nin); sh.append(d)`
   - Failure: `r = x - vp.detrend(...)`. If the in-transit centroid moves by `+δ`, `r` is `+δ`; `vp.box(-r, ...)` returns `-δ`. The printed per-quarter `dRA_mas`/`dDec_mas` and `v = cd @ sh` therefore report the opposite direction from the actual centroid motion, which reverses target-vs-neighbour host interpretation.
   - Fix: use `vp.box(r, intr&sel)` for the centroid residual (keep the negation only for the flux-depth path).

3. **scripts/analysis/fpp_7287677_oracle.sh:21-24 — FPP failure is converted to success**
   - Confidence: **sure**
   - Quote: `nice -n 5 python3 tools/analysis/fpp_triceratops.py --out "$OUT" ${FPP_ARGS:-}` ... `exit 0`
   - Failure: If `fpp_triceratops.py` fails, the script still prints whatever files exist and exits 0. The runner marks the job successful even though no valid `FPP_JSON` was produced.
   - Fix: remove `exit 0`, add `set -euo pipefail`, or capture the Python exit status and `exit $status`.

4. **scripts/analysis/vet_v22_side.sh:14-23 — failed vetter jobs are silently omitted from the comparison**
   - Confidence: **sure**
   - Quote: `seq 0 $((n - 1)) | nice -n 19 xargs -P 20 ...` / `for f in sorted(glob.glob(sys.argv[1] + '/o*/metrics.csv')...)`
   - Failure: If any `vet_periodic_v22.py` invocation crashes, no `metrics.csv` is written for that candidate. The script has no `set -euo pipefail`, ignores xargs’ nonzero status, and the Python summary simply omits missing `o*/metrics.csv` rows. The side-by-side table then appears complete while dropping failed candidates from the denominator, biasing any v22-vs-current comparison.
   - Fix: use `set -euo pipefail` and verify that the number of produced `metrics.csv` files equals `n` (or emit explicit error rows for failures).

5. **scripts/analysis/archive_s20k_passes.sh:6 — failed TAP queries are written as catalog CSVs and hidden**
   - Confidence: **sure**
   - Quote: `tap() { curl -sS --max-time 120 "https://exoplanetarchive.ipac.caltech.edu/TAP/sync" ... > "$OUT/$2.csv"; echo "== $2"; cat "$OUT/$2.csv"; }`
   - Failure: `curl` has no `-f`, and the script has no `set -euo pipefail`. An HTTP 500/404 or network failure writes an error/HTML body or an empty file to `$OUT/*.csv`, prints `== name`, and continues with exit 0. Downstream catalog parsing then sees empty/corrupt data as if the query succeeded.
   - Fix: add `set -euo pipefail` and use `curl -fsS --max-time 120 ...` so failed queries abort instead of creating bad CSVs.

6. **scripts/analysis/glowfu5.sh:9-11 — Python failures are swallowed by `| tail -3`**
   - Confidence: **sure**
   - Quote: `python3 tools/analysis/glow_vet.py ... 2>&1 | tail -3` / `python3 tools/analysis/glow_followup.py ... 2>&1 | tail -3 | cut -c1-300`
   - Failure: Without `set -o pipefail`, the pipeline exit status is from `tail`/`cut`, so a crashed `glow_vet.py` or `glow_followup.py` is ignored. The loop continues and the final `ls -R "$OUT" | head -40` also returns success, leaving missing follow-up results with no failed status.
   - Fix: add `set -euo pipefail` (or check `${PIPESTATUS[0]}`) so Python failures stop the script.

7. **scripts/analysis/glowfu5_oracle.sh:17 — failures are masked by unconditional `exit 0`**
   - Confidence: **sure**
   - Quote: `exit 0`
   - Failure: Any failed `glow_vet.py`/`glow_followup.py` invocation, or missing `GLOWFU_JSON`, still exits 0. The Oracle runner reports success and logs no FPP/GLOW JSON.
   - Fix: remove `exit 0` and add `set -euo pipefail`, or preserve the first failing status.
