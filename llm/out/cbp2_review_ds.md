# Bug Review

## cbp_search.py

**Line 125 — core-mask phase arithmetic is wrong when the window wraps.**
`core = np.mod((tt-bd-t0)/P - (a-pp), 1.0) <= (b-a)+2*pp`
For a wrapped window (e.g. `wins` contains `(0.9, 1.05)` from `eclipse_windows`), `a-pp` is positive and `b-a+2pp` is small; the expression `mod(phase - (a-pp), 1) <= width` is only equivalent to `phase ∈ [a-pp, b+pp] mod 1` when `width < 1` **and** the window does not cross phase 0. When `a=0.9, b=1.05, pp=0.02`, `width=0.19`; a cadence at phase 0.05 gives `mod(0.05-0.88,1)=0.17 ≤ 0.19` → masked (correct), but a cadence at phase 0.85 gives `mod(0.85-0.88,1)=0.97 > 0.19` → not masked (correct). The wrap case actually works because `mod` handles it — **but** only if `(b-a)+2pp < 1`. For a contact binary with a wide eclipse (`b-a ≈ 0.4`, `pp ≈ 0.05`), `width ≈ 0.5`, still fine. No bug here after all — but verify `a,b` from `eclipse_windows` can exceed 1 (they do for wrapped runs, line 84). The `mod` form is safe. **NONE.**

**Line 131 — `_fitted` fallback leaves a gap for overlapping epochs.**
`m |= in_windows(ph_all, pw) & ~_fitted(...)`. `_fitted` marks `out[i:j]=True` for *any* fitted epoch's time window. For short-period binaries (P ≲ 0.28 d) adjacent epoch windows overlap; a cadence in the padded window of an *unfitted* epoch can be inside a *fitted* neighbour's time window, so `_fitted` is True, the fallback skips it, and the neighbour's core mask doesn't cover it → cadence left unmasked. Fix: restrict `_fitted` to the specific epoch `n` (pass `n` or compare against `t0+(n+a)*P-S`..`t0+(n+b)*P+S` per epoch), or mask the full padded window for epochs with `<5` points directly inside the loop.

**Line 298 — injection `cover` semantics inverted.**
`e['masked'] = int(np.min(np.abs(t1-e['t'])) > 0.1); e['cover'] = e.pop('masked')`. `cover=1` means *masked* (bad), `cover=0` means present (good). `cbp_qats.clean` requires `cover >= 0.75`, so it would keep *masked* injections and drop *visible* ones. Currently harmless only because `kind='inj'` is filtered out in qats, but any consumer reading `cover` for injections gets the wrong answer. Fix: `e['cover'] = int(np.min(np.abs(t1-e['t'])) <= 0.1)`.

**Line 237 — injection seed uses `int(os.environ['CBP_INJ'])`; `CBP_INJ_RUN` from `run.conf` is sourced unquoted.** If `run.conf` sets a non-integer, `int()` raises and the whole star fails silently (caught by `|| echo`). Minor; validate.

## cbp_qats.py

**Line 86 — depth-ratio divides by `d[i]` which can be 0.**
`0.4 <= d[j]/d[i] <= 2.5`. `clean` allows `abs(depth_ppm) <= 5e4`, including 0. `0/0` → NaN (excluded, OK), but `x/0` → inf (excluded, OK). Not a bug, but a `d[i]==0` anchor silently yields no candidates. Acceptable.

**Line 116 — `fieldnames=list(out[0].keys())` crashes on empty `out`.** If no clean events survive, `out` is `[]` and `out[0]` raises `IndexError`, killing the whole run with no output. Fix: `fieldnames = [...]` hard-coded or guard `if not out: ...`.

**Line 108 — `' ok ' in l + ' '` misses status lines ending in `ok\n`.** `run_star` returns `'ok n=...'` so it's fine, but if any star returns exactly `'ok'`, `nctl` undercounts. Minor.

## cbp_pixcheck.py

**Line 49 — `lines[2:]` skips the first data row if the MAST CSV has no separator line.** MAST `data_search` CSV output is header + data (no dash line); `lines[1]` is the first star. Skipping it can drop the target itself → `SystemExit('no LC dataset')` or miss a neighbour. Fix: detect separator (`if lines[1].startswith('-')` or check field count) before slicing.

**Line 130 — `err = np.nanstd(B,0)/np.sqrt(A.shape[0])` omits the baseline variance term.** Error on `diff = mean(B)-mean(A)` is `sqrt(var(B)/n_B + var(A)/n_A)`; using `std(B)/sqrt(n_A)` underestimates by up to √2 when `n_A≈n_B`. `total_dip_snr` and `peak_pixel_snr` are therefore inflated. Fix: `err = np.sqrt(np.nanvar(B,0)/B.shape[0] + np.nanvar(A,0)/A.shape[0])`.

**Line 147 — `np.sqrt(np.nansum(err[opt]**2))` can be 0 → `inf`/`NaN` in JSON.** `json.dumps` emits invalid JSON for `inf`. Guard `if denom > 0`.

**Line 168 — bare `except Exception: continue`** silently drops neighbours (including auth/network errors); no count of skipped stars. Silent failure — log count.

## cbp-full.yml

**Line 45 — `grep -c ' ok ' /tmp/o/fetch.log` fails if `fetch.log` absent** (fetch step `|| true` can leave no file); `$(...)` empty → misleading `"fetched:  ok,  errors"`. Fix: `[ -f /tmp/o/fetch.log ] && grep ... || echo 0`.

**Line 50 — `wc -l < /tmp/o/ev_status.txt` fails if search crashed before creating it**; same silent-empty issue. Fix: guard with `[ -f ... ]`.

**Line 56 — `tar czf data.tgz ev*.csv ev*_status.txt fetch.log 2>/dev/null || tar czf data.tgz --files-from /dev/null`**: if `ev*.csv` matches but `ev*_status.txt` does not (partial search failure), the whole tar fails and the fallback uploads an **empty** archive, silently losing the CSV. Fix: build the file list with `find`/`ls` and tar only existing files.

**No plaintext leak found**: status/counts only in logs; `data.tgz`, `ev*.csv`, `fetch.log` are encrypted then `rm`'d before upload; only `.enc` artifacts uploaded. `${{ matrix.part }}` is a bounded integer — safe interpolation. `source data/cbp/run.conf` executes repo-controlled file (trusted). OK.
