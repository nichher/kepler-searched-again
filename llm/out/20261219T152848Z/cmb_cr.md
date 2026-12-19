## High

**H1. combined_star.sh:175 + 41 — failed passes are counted as done.**
The summary's first line is unconditionally `status KIC ok combined ...`, even when every pass failed at octave (lines 113–121) or search (133–135, 158). The done-check at line 41 (`grep -qE '^status [0-9]+ ok'`) then refuses to rerun the star without `FORCE=1`.
Scenario: real stitch succeeds, flip stitch throws in Octave → p_flip/p_flipx get "fail octave" files, but the summary says `ok combined` → the star is never retried, unlike a `search_star.sh` failure ("fail …"), which is retried. Same for a kr_search timeout (src=124/137).

**H2. combined_star.sh:151–152 (and 117) — unchecked write failures can still yield "ok".**
`{ … } > tmp && mv` silently skips the `mv` if the redirect fails (disk full, ENOSPC): no pass file appears in `p_$nm/stars/`, yet line 175 still writes `ok combined`, so the star is done with a missing pass result. Related: the writes at 151/117 are the only record; nothing verifies all four files exist before `summ`.

## Medium

**M1. kr_search.cu:906 — section 2 is not byte-identical to the separate 18-duration run.**
`x split <kic> base_durations … reused_folds N` is printed only by the combined run; a `KR_DURATIONS=base+extra` run prints no such line. combined_star.sh:132 (`sed 's/^x //p'`) keeps it in the body of `p_ext`/`p_flipx`, so those files differ from `search_star.sh`-produced ones, and `reused_folds` is nondeterministic across runs (breaks byte-reproducibility of results). Line 160 additionally greps it, so it is double-counted as a "reuse" line.

**M2. kr_search.cu:596, 600, 607 — a hard failure of an *extra* duration destroys section 1.**
Whitening-coefficient failure, "pulse too long", or dropout-statistics failure for e.g. the 30 h duration exits the whole run (exit 1) before any output, whereas the base-only run (which section 1 must equal) would have succeeded. The per-duration outcome arrays (`kinvalid`, `kbadin`, …) were introduced exactly to avoid this, but these three failures are still global. Scenario: star where the largest variance window fails AR estimation → combined run yields nothing, all four passes marked "fail search".

**M3. combined_star.sh:111 — stitch error marker captured but never checked.**
`ost` (the `==CMB-STITCH-END p ok/error` status) is assigned and unused; success is decided solely by `[ -f "$D/meta.txt" ]` (line 113). If `stitch_dump` writes meta.txt before finishing and then throws (or Octave is killed between writing meta.txt and the remaining .f64 files), the pass is run through kr_search on an incomplete dump → kr_search exits 2 → recorded as "fail search" instead of "fail octave", with a misleading log (no Octave traceback in the fail file).

**M4. combined_star.sh:39/46 — the lock is per-OUTDIR but the work dir is global.**
`W=${WORK_ROOT:-/root/work}/$KIC` with `rm -rf "$W"` (line 46) is shared by any two runs with different `OUT` but the same `WORK_ROOT`. Scenario: a re-run of one star into a fresh OUTDIR while the main run is stitching the same KIC → `rm -rf` deletes the running job's tables/dumps mid-search (kr_search then fails with "missing …" or reads truncated f64).

**M5. combined_star.sh:89, 94, 78, 126 — repo-root-relative paths.**
`tools/export_tps.py`, `./build/kr_search`, `build/mex_kbonus/...` and `addpath('$PWD/…')` all depend on the caller's cwd, while `star_common.sh` is located via `$HERE`. Invoking `scripts/combined_star.sh` from any other directory (cron, a driver) fails at export with a confusing python "can't open file" in export.log.

**M6. combined_star.sh:97 — one Octave session for both stitches couples their fates.**
A hang in the first stitch consumes the whole `OCT_TIMEOUT` and the second pass then also fails ("fail octave"), although it would have succeeded in its own session; per-pass fail handling exists but the timeout budget is shared. (Conversely, one stitch throwing is handled — the try/catch at line 91 is fine.)

## Low

**L1. kr_search.cu:429 — fold-failure path leaks and leaves streams open.** `return 1` without `fclose(so)/(sd)` or freeing `per/pq/mx/mn/lx` and `fr0.out/.dmp`; the process exits, so cosmetic, but the fr0 buffers are also still owned by the caller's `&fr0` (no double free — verified).

**L2. kr_search.cu:528 vs 548–550 — asymmetric duration-list parsing.** `KR_DURATIONS` silently truncates at 64 entries (loop bound `m < 64`, no error) and uses `atof` (accepts `"12x"` as 12), while `KR_EXTRA_DURATIONS` errors on both. A 65-entry `KR_DURATIONS` silently changes results with no message.

**L3. kr_search.cu:755–757 — negative `KR_PASSES` gives a misleading OOM abort.** `KR_PASSES=-1` → `xcalloc((size_t)(maxpass+1))` = huge → "out of memory", exit 3, instead of rejecting the value (kr_ngpus-style validation exists for KR_NGPUS but not here).

**L4. combined_star.sh:41 — done-check under `pipefail`.** `head -1 … | grep -q` can fail with SIGPIPE (141) if grep exits first, spuriously treating a finished star as unfinished → needless rerun. Benign direction, but nondeterministic.

**L5. combined_star.sh:91, 169 — quoting.** Table/dump paths are interpolated into the Octave `--eval` string inside single quotes; a `WORK_ROOT` containing `'` or spaces breaks the stitch. `export $ev` (169) relies on word splitting of `KR_DURATIONS=…` (safe only because the value has no spaces).

## Audits that came up clean (asked-for categories)

- **Reuse condition (a):** I could not construct a false-reuse case. The mask (kr_search.cu:895, `mask_detection`) is fully determined by `(pb_k, pb_pc, pb_lag)` (via `durs[pb_k]`, `orig[pb_k]`), which is exactly what line 867 compares; `same` is only set after a pass's winner, and `use_cache` (812) requires `pass <= w0_n`, where `w0_n` is recorded (866) before the `!det`/`pass==maxpass` break but not on the `pb_mes < 0` break (839) — so every section-0 stop mode (no detection, all-grid-cap, maxpass, KR_PASSES=0/KR_NO_FOLD) correctly disables reuse for the passes section 2 runs alone. A tie won by an extra duration changes `pb_k` → `same=0`. `kinvalid`/`kbadin` durations are `cfs[k]==NULL` in both sections, so their empty cache slots are never read. injmes (unmasked `cfs0`, per-duration `cs[k]`), ses (precomputed once on unmasked inputs) and per-section aggregation of dropout/flare/nonfinite/invalid reproduce the separate runs; cached `fr->dmp` (fold records, `arr` off since `KR_DUMP_ARRAYS` disables reuse) match the `.x` dump of a fresh 18-duration run.
- **Memory (b):** ownership is consistent: sec-0 folds transfer `fr0.out/.dmp` to the cache only when `reuse_ok` (821), the free at 826 is skipped exactly in that case, cached entries are freed once at 918, section-1 fresh folds are freed and never cached. The `pass <= npass_alloc` guard (821) is dead but harmless (`w0_n ≤ maxpass ≤ npass_alloc`); cache reads cannot go out of bounds. `inj[j].cs` is allocated after `KR_EXTRA_DURATIONS` extends `ndur` (572), so extra durations are covered. Only the exit-path leaks in L1.
- **Section split (c):** no section-1 line can legitimately start with `x ` — every line starts with a fixed keyword (`fold/peak/tce/best/star/injmes/ses/rewhite`), and `rewhite` is refused with extras (743).
