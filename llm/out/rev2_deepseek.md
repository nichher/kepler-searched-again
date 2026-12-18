# Review of rev2 diffs

## llm/facts/rev2/arch_fetch.diff

**harps_archive.py:892** — `csv.DictReader(io.StringIO(t))` introduces `io.StringIO` (and, in the same hunk, `csv.DictReader` where the previous code used `t.splitlines()`). The `harps_archive.py` diff shows no import change. **Verify** that both `io` and `csv` are already imported at the top of the file (they are not needed by the removed `splitlines()` code path). If not, **medium**. Scenario: any successful TAP call hits line 892 → `NameError: name 'io' is not defined`. Smallest fix: add `import io` (and `import csv` if missing) at the top of the file.

Everything else in `arch-fetch.yml`, `ground_fetch.py`, and `arch_fetch.py` I checked (sharding, notes/DPAPI, OAEP options, cones/geometry, `_safe`, `_region` recursion and TAP POST body, `asassn_client`/`asassn_cone` fallback, `_asassn_pick` string-key handling, `sep_arcsec`, `fold_amp`'s WLS covariance formula, `period_test` grid/clip, `summarize_periods`) is **verified correct**.

## llm/facts/rev2/gaia_dr4_xmatch.diff

No bugs found in the sharding/query/grid matching, KOI period-alias flag, or the empty-`IN(...)` skip. `Grid.nearest` scans ±2 cells at the deployed cell size (0.01 deg / 2.5″), so no misses at cell boundaries. Only remaining risk is external (DR4 tables not live), not code. `gaia_dr4_xmatch.diff`: **no bugs found**.

## llm/facts/rev2/tls_rescore.diff

**tls_rescore.py:175** — **high**. `depth_ppm=round((1 - float(r.depth)) * 1e6, 1)`. In transitleastsquares 2.3.0 `results.depth` is the fractional transit *drop* (Σ of the transit depth parameter, positive, e.g. 0.001 for 1000 ppm). The code therefore reports `~1e6 * (1 − depth)`, i.e. ~999 000 ppm for a 1000 ppm transit — wrong by ~10⁵. Scenario: any real transit at 500–5000 ppm is reported near 995 000–999 500 ppm, wrecking any downstream depth comparison. **Fix**: `round(float(r.depth) * 1e6, 1)`. (If, contrary to the documented convention, this install were thought to return the in-transit flux level, the fix would be the same: check `0.5 < r.depth < 1.01` against a synthetic 1000 ppm transit — that would settle it; the current arithmetic is wrong under both conventions until verified.)

**tls_rescore.py:115** — **medium, needs verification**. `d = ((float(r.T0) - ep) / P + 0.5) % 1 - 0.5` compares `r.T0` (whatever `vet_periodic.load_lc`'s `lc['t']` uses) with `ep = row['epoch_mjd']`. The Kepler PDCSAP time column is BKJD (BJD−2454833); MJD = BKJD+4832.5. If `load_lc` returns BKJD (very typical), the 4832.5-day offset randomises `d` and `epoch_match` is `False` for every real signal (and `others` masking at line 150 also picks the wrong phases). **Test**: take a candidate with a known ephem, print `r.T0` and `ep` for the same transit; if they differ by ~1 BKJD-zero, fix by converting `ep -= 4832.5` (or convert in `load_lc`).

**tls-rescore.yml:37** — **medium**. `WP=$(cat data/tls_rescore/window_periods.txt)` followed by `--window-periods "$WP"`, while `tls_rescore.py:133` splits on `,`. If the file is one period per line (common for a config), `float("1.5\n2.3")` fails and every control search errors. **Test**: `wc -l data/tls_rescore/window_periods.txt`. **Fix**: `WP=$(tr '\n' ',' < data/tls_rescore/window_periods.txt | sed 's/,$//')`.

`tls-rescore.yml` sharding, `set -euo pipefail` + `|| echo "…"` (deliberate), and the rest of `tls_rescore.py` (seed per shard, `run_tls`, `match` k=1-only rule, `others` masking shape) are otherwise **verified correct**.

## llm/facts/rev2/two_source_prf.diff

**two_source_prf.py:221** — **high** (K2 percadence). `pc = np.c_[[arr1, arr2]].T`. `np.c_` treats the list as multiple column-stack operands, so the inner call yields an `n×2` array; the trailing `.T` makes `pc` `2×n`. Downstream, line 319 does `pc[near]` (near is length-`n` boolean against a first axis of length 2 → `IndexError`) and line 322 does `np.r_[1.0, pc[i]] @ b` (returns an `n+1`-vector, `b` is length 3 → shape error). This runs only in `--k2` (default `--shift percadence`) with a non-empty `shift_mask` (i.e., transit or injection mode), so `--k2` transit runs on any real TPF crash. **Fix**: drop the `.T`.

Everything else in `two_source_prf.py` (PRF calibration mix, WCS proper motion, mask/threshold logic, gradient-mode refit, `transit_depth`, `measure`/`harmonic_fit`, `pixfit.yml`'s `grep -nvE … cut .. jq -Rsc` -> `fromJson` plan step and `eval "set -- $line"` argument passing) is **verified correct**.

## llm/facts/rev2/vet_v25.diff

No bugs found. `event_shifts`/`running_median`/`chi2_p_ttv` gating, `ttv_coh_p` z = `rho·sqrt(nn−1)` with `nn = K−1` (so sqrt(K−2), correct Fisher-z), and the `occ_max_frac` / `secondary-occultation` / legacy-row branches in `verdict` are consistent with the tests. All 9 tests in `test_vet_v25.py` — including the legacy-row cases and the Kepler-10 b arithmetic (`ra = π·dur/P ≈ 0.28 → occ_max ≈ 0.09`) — pass by hand. `tests.yml` collects the new file. **`vet_v25.diff`: no bugs found.**

## llm/facts/rev2/vq1_oracle.diff

**vq_oracle.sh:35** — **medium, needs verification**. `--inj "$OUT/inj*.csv"` is passed quoted, so bash does not expand the glob; the script receives the literal string `…/inj*.csv`. If `scorecard_summary.py` opens the argument directly (or expects shell-expanded argv), it fails on every run; only if it internally calls `glob.glob()` does this work. **Test**: `python3 tools/analysis/scorecard_summary.py --inj "/tmp/x/*.csv" --stars data/lists/scorecard_quiet600.txt`. **Fix**: drop the quotes (`--inj $OUT/inj*.csv`), or confirm `glob.glob` inside.

The rest — the `bash -c "… \$PY … \$CACHE …"` double-quote escaping, `$((20330000 + {}))` evaluation after xargs substitution, the KIC-%N and NR-sharding consistency between `vq_oracle.sh` and `vq_summary.py`, `wilson()`, and the v2.4↔v2.5 diff printing — is **verified correct**.

---

### Summary of real defects

| file/section | line | severity | bug |
|---|---|---|---|
| tls_rescore.py | 175 | high | `depth_ppm = (1 − depth)·1e6` (wrong by ~10⁵) |
| two_source_prf.py | 221 | high | `np.c_[[...]].T` → `pc` is 2×n; K2 percadence crashes at line 319/322 |
| tls_rescore.py | 115 | medium | BKJD/MJD offset between `r.T0` and `epoch_mjd` (verify with one candidate) |
| tls-rescore.yml | 37 | medium | newline-separated `window_periods.txt` breaks `--window-periods` (verify file format) |
| harps_archive.py | 892 | medium | needs `import io` (and `csv`) — not shown in diff |
| vq_oracle.sh | 35 | medium | quoted `--inj "$OUT/inj*.csv"` — depends on internal `glob.glob` in `scorecard_summary.py` |
