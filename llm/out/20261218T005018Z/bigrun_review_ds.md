# Review of the big-run bundle

## Verified correct (checked, no issue found)

- tce line indices: `tce kic pass dur_h mes period_d epoch_mjd n_events` is decoded consistently everywhere it is used: `glitch_veto.py:76,79` reads `mes=$4?`→ correct ($5=mes, $3? no: `x[3]`=dur_h, `x[4]`=mes, `x[5]`=period_d, `x[6]`=epoch_mjd), `bigrun_star.sh:82` keeps the cache on `$5` (mes), `gostop.py:87` reads `exp`/`meas` following tokens correctly.
- BKJD conversion: `MJD = BKJD + 54832.5`, so `x[6] - MJD_BKJD` in `glitch_veto.py:79` is right; quarter boundaries `QB` in `glitch_veto.py:21-24` are BKJD (Q0 120.5…).
- `glitch_veto.py:27-35,66-67`: interval merge makes `me[]` monotone, so the binary-search "does interval overlap [tc-half, tc+half]" test is correct.
- `bigrun_star.sh:35`: cksum injection selection matches the stated 25 % rule (`cksum PID % 4 == 0`).
- `bigrun_cached.sh:12-14`: `KR_PASSES`, `NFILES`, `DLSRC` wiring is consistent with a hook sourced by `star_common.sh`; copying `*_llc.fits` from the per‑pid cache is right.
- `cache_variant.py:40-43,57-63`: all source quarters are read into `data` before any file is rewritten, so scramble reads unmodified sources; write is atomic (`.tmp` + `os.replace`); `KBMODE` matches what `vet_pilot.sh:110` checks.
- `postprocess.sh:24,36` + `runner_changes.diff:108-117`: flip is vetted with `mode=invert` (via both the third argument and `KB_VET_MODE`), normal with `normal`, scramble with `scramble`; `$D/cache/<pid09>` layout matches `vet_pilot.sh`'s `fetch`.
- `gostop.py:84-92`: parsing of `injmes` by token search (`exp`, `meas`) and the `8 <= E < 12` filter are correct; the completeness gate cannot pass when injection completeness is not measured.
- `bigrun-vast.yml:63-64,95-96` + `runner_changes.diff:51`: all pushes (periodic, per‑machine, final) go through `flock /tmp/res_push.lock`, and the hook runs on the runner, not on the rented host; `gostop`/`glitch_veto` paths (`$OUT/post/glitch_veto.csv`, `$OUT/post/<pass>/...`) line up.
- `bigrun-vast.yml:112`: cleanup label filter `startswith(env.KLAB + "-")` matches `LABEL="${KLAB:-kepler}-$STAGE-…"` in the machine script.

---

## Findings

### 1. HIGH — Retry of a partial source silently does nothing (unfinished passes never recovered)
**File:** `llm/facts/bigrun/bigrun_star.sh:28`, with `bigrun-vast.yml:89-93`

`bigrun_star.sh:28` returns 0 as soon as `$OUT/stars/$PID.txt` exists. But the end of the script always writes that summary (`summ "ok …"` line 102), *including* runs where a pass left no per‑pass result (`pass flip no-result secs …`, line 80). The workflow's partial retry (lines 91‑93) puts exactly those sources into `retry.txt`, and the comment at line 89‑90 explicitly says "scripts/search_star.sh's result check … a retry redoes only the missing passes". That check is never reached: on retry, line 28 sees the old summary and exits before any `search_star.sh` is invoked.

Concrete scenario: `p_flip` times out (`$OUT/p_flip/stars/PID.txt` missing) → summary line `pass flip no-result` → source goes to `retry.txt` → the retry invocation of `bigrun_star.sh` prints "summary exists" and exits 0 → flip is never run. The source looks retried in the logs.

Smallest fix: only take the early exit when the existing summary is complete, e.g.
```bash
if [ "${FORCE:-0}" != 1 ] && [ -f "$OUT/stars/$PID.txt" ] \
   && ! grep -qE '^pass [a-z]+ (no-result|not-started)' "$OUT/stars/$PID.txt" \
   && ! grep -qE '^status [0-9]+ fail' "$OUT/stars/$PID.txt"; then exit 0; fi
```
(and let `search_star.sh` skip the passes that do have `$OUT/p_$p/stars/$PID.txt`).

### 2. HIGH — `gostop.py` Poisson tail crashes (OverflowError) or silently returns p = 1 for large counts
**File:** `llm/facts/bigrun/gostop.py:21-24`

```python
sum(math.exp(-mu) * mu ** k / math.factorial(k) for k in range(n))
```
Python floats raise `OverflowError` when `mu ** k` exceeds ~1e308 (`100.0**155`, `50.0**182`, …). With 400 000 background sources, a period bin can easily have control counts `mu = max(flip, scramble) ~ 100` and real count `n ~ 200`; the loop reaches `k = 155` and the whole post-processing step exits with an exception, no verdict. Separately, for `mu > ~745`, `math.exp(-mu)` underflows to 0.0, every term is 0.0, the sum is 0, and `pois_sf` returns 1.0 even for `n = 5000` — a silently wrong p-value.

Smallest fix: use the recurrence (no overflow, no underflow of the ratio),
```python
term = math.exp(-mu) if mu < 700 else 0.0
# or, safely:
logt = -mu; cdf = 0.0; term = 1.0  # walk k via term *= mu/k starting from k=0
for k in range(n):
    cdf += term ...   # term_k = term_{k-1} * mu / k
```
or just `scipy.stats.poisson.sf(n - 1, mu)` (scipy is already a dependency of the vetter). Note the direct `1 - cdf` also loses the tail below ~1e-16; since the gate is 1e-3 that is acceptable, but summing the upper tail from `k = max(n, ceil(mu))` is cleaner.

### 3. HIGH — Likely GitHub token leak to rented machines (needs one check)
**File:** `llm/facts/bigrun/bigrun-vast.yml:59-61` (with `scripts/kbonus_vast_machine.sh`, not shown)

Line 60 writes the token into the checkout's `.git/config`:
`git config --local http.https://github.com/.extraheader "AUTHORIZATION: basic …"`.
The machine driver then ships the repo to the rented host (the comments at line 12 and `runner_changes.diff:49-50` assert "rented machines never get the token", which is only true if the upload excludes `.git`). If `kbonus_vast_machine.sh` tars/rsyncs `$PWD` (or clones with the configured URL) the base64 token is on the rented CPU/GPU host and can read/write the repo.

What would settle it: on a live machine, `grep -r extraheader /root/kepler/.git/config` (and `grep -r "$(printf x-access-token:%s $GH_TOKEN | base64 -w0)" /root`); or read the upload line of `kbonus_vast_machine.sh`. Fix: never persist the credential in the repo — pass it per push, e.g. make `res_push` run `git -c http.https://github.com/.extraheader="…" push` (env variable scoped to the runner process), or upload with `tar --exclude=.git` / `git archive`.

### 4. HIGH/MEDIUM — Scramble control silently under-counted when post-processing runs without the big-run cache → biased gate toward GO
**File:** `llm/facts/bigrun/postprocess.sh:33-37`, `runner_changes.diff:109-111`, `llm/facts/bigrun/gostop.py:27-40`

`postprocess.sh` documents itself as also runnable "later on a CPU runner … from the collected results plus a fresh fetch". In that path `$CACHE/<pid09>` is absent wherever the source's cache was deleted (any source with no detection ≥ 7.1 in any pass, or a fresh machine). `vet_pilot.sh` then downloads real light curves for normal/flip, but for scramble it now returns 1 (`[ "$mode" = scramble ] && … return 1`). Nothing in `postprocess.sh`/`gostop.py` notices: `metrics.csv` exists (possibly header-only) and `gostop.load()` returns `[]` rather than `None`, so scramble is counted as having *fewer* vetted detections than it really has. Using `mu = max(flip, scramble)` then makes the noise estimate too small, i.e. p too small — the wrong direction for a stop/go gate.

Also applies on-machine if `BR_KEEP_MES` is ever raised above the detection threshold used by `pilot_summary.py`.

Smallest fix: count the scramble candidates that have no vetted row and treat the pass as incomplete (e.g. `vet_pilot.sh` writes `fetch_failed.txt`; `gostop.load` returns `None`/raises if `len(metrics pass==1) <` some fraction, or `postprocess.sh` fails the run when a scramble source has no prepared cache). At minimum print the number of `fetch_failed` per pass and refuse GO if it is non-zero.

### 5. MEDIUM — Sources whose fetch/convert failed are never retried (`status PID fail …` has no retry path)
**File:** `llm/facts/bigrun/bigrun-vast.yml:85-93`, `llm/facts/bigrun/bigrun_star.sh:42-53`

`got.txt` is built from all `stars/*.txt`, so a source whose top-level summary is `status PID fail download` (transient MAST/curl error, line 46) or `fail convert` is scored as "got a result" and is not in `comm -23`; the partial grep only matches `^pass … (no-result|not-started)`, so a `status … fail` summary is also excluded there. A one-off network failure permanently removes that source from the run.

Also uncertain: if `search_star.sh` writes a per-pass summary with `status PID fail timeout` on a timeout, `bigrun_star.sh:79` records `pass NAME fail timeout`, which the retry regex does not match either.

Fix: add `grep -lE '^status [0-9]+ fail (download|convert)'` to the partial set (and to the pass-level regex include `fail` for transient causes, excluding the intentional `kb-few-good-quarters`/`kb-not-in-list`). Cap retries per source if desired.

### 6. MEDIUM — `KB_FULL_QUARTERS:-99` default in the hook can silently cap every source at 30 d
**File:** `llm/facts/bigrun/bigrun_cached.sh:11`

The hook says it mirrors `kbonus_download.sh`, but the default here is `99`. `KB_FULL_QUARTERS` is not in the workflow export list (`bigrun-vast.yml:67`) and not in the shown `pilot_pod_run.sh` env (`runner_changes.diff:60`), so unless `kbonus-vast.conf` sets it, `gq < 99` is true for every source and `KR_MAX_PERIOD=30` is applied everywhere — a source with 10 quarters that `kbonus_star.sh` would search to the full DR25 Pmax is here searched only to 30 d. (Related: the same defaults `KB_SHORT_PMAX`/`KB_PASSES` must match `kbonus_download.sh`.)

What would settle it: print `env | grep ^KB_` on a machine and diff `bigrun_cached.sh:11-12` against `kbonus_download.sh`'s defaults. Fix: copy the exact default from `kbonus_download.sh` (or source it) rather than 99.

### 7. MEDIUM — `gostop.py` gate uses the minimum of 3 unadjusted p-values
**File:** `llm/facts/bigrun/gostop.py:71-75,94`

`best = min(p over the 3 period bins)` compared to `1e-3` is a 3-test multiple comparison; the real false-GO rate at the nominal threshold is up to ~3e-3. (Using `max(flip, scramble)` as the Poisson rate is conservative in the right direction, but does not fix this.) Fix: compare `best < 1e-3 / len(PB)` (or report a Bonferroni/Holm-adjusted p). If the MES sub-bins were ever used for the gate the multiplier would be 12.

### 8. LOW/MEDIUM — Retried stars redo all passes (comment claims "no rework")
**File:** `llm/facts/bigrun/bigrun-vast.yml:89-90`, `bigrun_star.sh:77`

`retry.txt` is dispatched to fresh machines with an empty `$OUT`; `search_star.sh`'s result check only sees files present in that machine's `$OUT`. Completed passes of a partial star are recomputed (for 400 k sources with 18-30 h extra trials that is real GPU money). Fix: seed the retried machine's `$OUT/p_*/stars/` from the collected results (they are already in `res/results/$STAGE`/`/tmp/got`), or reconcile the comment with reality.

### 9. LOW — glitch-veto masked fraction uses approximate quarter edges, and falls back to the full 120–1591 span
**File:** `llm/facts/bigrun/glitch_veto.py:38-53,82-86`

`span()` returns the whole quarter wall-clock range even when the actual cached cadences cover only part of it (e.g. a source with one partial Q2 covering 169.7–245 is treated as 169.7–258.5), and when the cache is missing it counts every epoch in 120.5–1591 as "inside the data". Both over-count `n_in` (epochs outside the data) and dilute `frac = n_m/n_in` below `--max-frac`; a genuine glitch-built detection can then escape the veto. Fix: compute the span (or the count of in-data epochs) from the actual `TIME` column of the cached quarters, and skip/flag sources whose cache is absent rather than assuming full coverage.

### 10. LOW — `cache_variant.py` transformations need one direct diff against `export_tps.py`
**File:** `llm/facts/bigrun/cache_variant.py:53-63`

Two concrete questions only a comparison test can settle:
- invert: cache_variant masks `~isfinite(v) | v <= 0 → NaN` *before* `reflect_quarter(v)`. If `export_tps.py` KR_INVERT reflects raw values (zeros/negatives included in the median) the quarter median, hence every inverted value, differs; vet metrics are then computed on a different light curve. Test: a quarter containing zeros, a negative flux and a NaN; dump the series after `export_tps.py KR_INVERT` and diff against `cache_variant.py invert`.
- scramble: cache_variant scrambles all of `PDCSAP_FLUX(_ERR)`, `SAP_FLUX(_ERR)`, `SAP_QUALITY`, `MOM_CENTR1/2` and leaves Q0/Q17 untouched. If `export_tps.py` KR_SCRAMBLE does not swap quality flags/centroids (or treats Q0/Q17 differently), vetting sees different flags/centroids than the search did. Same kind of one-quarter test settles it.

### 11. LOW — Assorted verify items (one test each)
- `bigrun-vast.yml:9-10`: trigger is `branches: [bigrun-launch]`, `paths: [bigrun-vast.conf]`, while the header comment says branch `kbonus-vast`, settings in `kbonus-vast.conf`. If the deployed conf/branch names differ, the workflow never fires. Check with a no-op push.
- `anom_addon.py:24`: requires `KEPLERID` in the LLC primary header. If `kbonus_to_llc.py` does not write it, every anomaly add-on fails (`KEPLERID mismatch`) and only `$OUT/fail/*.anom.err` shows it; run one source and check.
- `gostop.py:31,36-38,58` vs `glitch_veto.py:72,87`: veto keys are `(pass, str(pid_int), round(P,4))`, candidate keys are `(r['kic'], round(P,4))`. If `pilot_summary.py` formats `kic` differently (leading zeros, float string), veto rows silently never match and the glitch veto has no effect. Test: a known glitch source present in both files; its vetted count must drop.
- `postprocess.sh:41`: greps `^injmes` from `p_inject/stars/*.txt`; confirm `search_star.sh` actually writes `injmes` lines into its per-star summary (otherwise completeness is always "not measured" and the gate is permanently STOP).
- `runner_changes.diff:31`: the periodic pull now tars `p_* anom post` every `PULL_MIN` minutes. Confirm none of those contain the copied `*_llc.fits` (`du -sh /root/out/p_*` on a live machine); if they do, add `--exclude='*_llc.fits'` or the pull will time out and lose results.

(If you want a decision rather than a note on the ones I marked "uncertain", run the listed one-source tests; each is a few minutes and they are mutually independent.)
