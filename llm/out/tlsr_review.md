## Bugs found

### 1. Alias handling contradicts docstring — `tls_rescore.py:56-61`

`match()` detects 1/2 and 2× aliases (`k = min((0.5, 1, 2), ...)`), but line 61 returns `int(pm and k == 1)` for `period_match`, so any alias match reports `0`. The docstring ("period match (incl. 1/2, 2x aliases)") indicates aliases should count as matches. If TLS recovers `2P` or `0.5P` instead of `P`, `period_match` is 0 even though the peak is consistent with the known period. **Fix:** `return int(pm), int(pm and em)` (the epoch wrap `(T0-ep)/P mod 1` already works for aliases since transits recur every `P` in all alias solutions), or change the docstring if strict-only matching is intended.

### 2. Detrend-window bias between candidates and controls — `tls_rescore.py:39, 87`

`window_length = max(3*dur_d, 0.75)`. Candidates carry their own `duration_h` (Kepler candidates 2–10 h), while controls fall through to the default `dur_h=5.0` (line 87) → window 0.75 d. Any candidate with duration > 6 h gets a **longer** detrend window than every control, so candidate and control SDE distributions are not comparable — directly biasing the empirical threshold. **Fix:** use a common window (e.g. fixed `max(3·dur, 0.75)` for both, or set the control `duration_h` to the median candidate duration, or pass a fixed `--detrend-window`).

### 3. `set -euo pipefail` aborts controls when candidates fails — `tls-rescore.yml:32-35`

Both python invocations are in the same `run:` block with `set -e` + `pipefail`. If the candidates call fails (single-star errors are caught, but an argument/import/path failure is not), the controls call never executes for that shard. **Fix:** either run them in separate steps, or wrap each in `|| true` / append `; rc=$?` and continue (or use `set +e` around each invocation with explicit status handling).

### 4. `window_periods.txt` newline handling — `tls-rescore.yml:31`

`WP=$(cat data/tls_rescore/window_periods.txt)` preserves internal newlines. If that file is newline-separated (one period per line, the natural format), `WP` is e.g. `"10.5\n20.3\n30.1"`, and `[float(x) for x in a.window_periods.split(',')]` fails with `ValueError`. **Fix:** `WP=$(paste -sd, data/tls_rescore/window_periods.txt)` or `tr '\n' ','`.

### 5. Verify `verbose` kwarg for TLS 2.3.0 — `tls_rescore.py:47-48`

`m.power(..., verbose=False)`. TLS 2.3.0 `power()` accepts `show_progress_bar`/`use_threads`/`backend` but (in that version) not `verbose` — passing it raises `TypeError`. **Fix:** drop `verbose=False` (or verify against the installed version before running; if it's an unrecognized kwarg the exception is caught per-star and every output row becomes an error).

### Notes (not flagged as bugs)

- **Inversion before vs after detrending** (line 100): inverting before `wotan.flatten` is fine here because the biweight residual is symmetric about the median; inversion after detrending would give ~identical SDE. Not a bug.
- **`others` masking** (line 94): `od/24` correctly converts hours→days, epoch comparison is MJD−MJD, sign is right. Not a bug.
- **Workflow path**: run calls `tools/analysis/tls_rescore.py`, but the file is at `llm/facts/tlsr/tls_rescore.py` — confirm the repo actually contains `tools/analysis/tls_rescore.py` (symlink/copy), otherwise every shard fails at line 32.
