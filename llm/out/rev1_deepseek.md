## Findings

**23e3f948 — `scripts/analysis/fa_oracle.sh`, diff lines 17–18 — HIGH**
The inner `bash -c` ends with `...; tail -1 /tmp/fa_$V{}.log`, so its exit status is `tail` (normally 0) even when `vet_periodic.py` crashed. `xargs` therefore succeeds and the Python summary runs. If one `v24` shard fails, its rows are missing; the comparison treats every `v23` pass in that shard as `v24` fail, and the Wilson rate still uses hardcoded `n=2235` while `len(rows) < 2235`. Test: delete/crash one shard’s `metrics.csv`; the output will show false “v23 pass -> v24 fail” entries.
Fix: capture and return the Python status (`$PY ... > log 2>&1; rc=$?; tail -1 log; exit $rc`), abort on nonzero (`set -e` or explicit check), and assert `len(rows) == 2235` in the summary.

**e8cdcfc3 — `tools/analysis/glitch_mask.py`, diff line 151 — MEDIUM**
`lam = max(a.min_bg * (th <= ths[0]) + 1e-3, ...)` applies `--min-bg` only to the lowest threshold. For every higher threshold, `th <= ths[0]` is false, so the effective floor becomes `0.05` instead of `--min-bg` (default 0.5). Concrete: with defaults, threshold 300, and a window containing 5 stars at ≥300σ while local background counts are all zero, `P(X>=5 | 0.05) ≈ 2.5e-9` is below the Bonferroni cut, while the documented `λ=0.5` gives `1.7e-4` and should not flag. This over-flags high-threshold windows.
Fix: `lam = max(a.min_bg, float(np.mean(nbh)) if len(nbh) else a.min_bg)` (the later `0.05` clamp is then redundant for default, but keep if desired).

**f6c583f3 — `scripts/analysis/final_oracle.sh`, diff lines 13–16 — MEDIUM**
The script sets `set -o pipefail` but not `set -e`. A failure in `fa_oracle.sh` or `heldout_oracle.sh` does not stop the loop; the final exit status is that of the last stage. Concrete: `fa_oracle.sh` fails, `scorecard_oracle.sh` succeeds; the job exits 0 with incomplete evaluation. Fix: `set -eo pipefail` or append `|| exit $?` to each stage pipeline.

**74b20203 — `tools/analysis/comet_centroid.py`, diff lines 170–183 — LOW/MEDIUM**
In the regression loop, `coef` is fit on `keep`, then `keep` is updated. If the third iteration changes `keep`, the loop exits without refitting, so `coef[3]` (returned `offset_px`) is from the pre-final-clip sample. Concrete: a control window with an outlier clipped only on the third pass returns the biased fit. Fix: after the loop, refit once with the final `keep` (or iterate until `keep` is unchanged).

**89747276 — `tools/analysis/ephem_match.py`, `match()` diff lines 89–106 — MEDIUM**
`RATIOS` includes non-integer coprime ratios such as 3:2, but the `hit.mean() >= 0.8` test can never pass for them. For `p1=3`, `p2=2`, aligned epochs, longer-period transits occur at phases `0, 0.5*P2, 0, ...` modulo the shorter period, so only 50% hit a shorter-period transit; `match()` returns `None` even though 3:2 is in `RATIOS`. Either restrict `RATIOS` to integer ratios (2:1, 3:1, 1:2, ...) or change the alignment test to the expected subset/common-period alignment. Test input: `match(3.0, t0, 0.1, 2.0, t0, 0.1)` should currently fail.

**74b20203 — `scripts/analysis/comet_centroid.sh`, diff line 13 — LOW**
The script installs only `requests`, but `comet_centroid.py` imports `astropy.io.fits` and `astropy.wcs`. On a clean GitHub runner without a separate astropy install, the job dies with `ModuleNotFoundError: astropy`. If the workflow already installs astropy before this script, this is fine; test by running the script on a clean runner. Fix: `pip install --quiet requests astropy` (and numpy if not guaranteed).

**daab265a — `.github/workflows/followup-vast-clean.yml`, diff line 26 — LOW**
`for id in ...; do grep -E "^Instance $id " c.tsv; done > R2.tsv` runs under GitHub Actions’ default `bash -e`. If any one of the five instance IDs has no matching invoice line, `grep` exits 1 and the step aborts before printing `R2 lines ...`/`cat R2.tsv`. Fix: `grep -E "^Instance $id " c.tsv || true`.

## Verified / no bugs found

- **0a01c46d**: no bugs found. Checked the CROWDSAP-scaled `fitq` condition, the uncalibrated-mirrored warning logic, and the legacy-row detector-frame fallback; the added tests exercise the intended paths.
- **30dc6244**: no bugs found. Checked `KBONUS_CUTS` activation only under `kbonus`, the no-kbonus equivalence test, and the `kb-*` naming/avoidance of duplicate `secondary`.
- **4bda30be**: no bugs found. Checked `EXTRA_Q` export/appending and the config values; the trailing-space expansion in the double-quoted Vast query is harmless.
- **b1d20bd7**: no bugs found. Checked `_cd_ok`, orientation-unknown handling, `cq <= 1` clamping, and the `use_sky`/`centroid-one-quarter` logic.
- **da9a48c9**: no bugs found. Checked seeded shuffle, deduplication, exclusion set, and `--n` bounds.
- **e35fcdfc**: no bugs found. Checked `CONE_CSV` reuse, lowercasing, and `run_pilot.py` return-code propagation.
- **eb48539d**: no bugs found. Checked `by_ids` lowercasing and `c4.lower()` indexing.
- **fc4b8cb7**: no bugs found. Checked the `source_id` fallback; the subsequent `eb48539d` commit shows `c4` was successfully selected.
- **e3cb301c**: no new bugs found; it fixes the empty-in-dip fallback and the median-minus-mean noise factor. The regression refit issue above remains.
