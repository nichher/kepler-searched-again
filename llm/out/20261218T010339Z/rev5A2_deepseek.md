## A_bigrun_paid.diff

- **Medium — `tools/bigrun/slb_filter.py`, listing lines 962–965.** The event-alignment loop counts the wrong first epoch: with `ep=54964.0, P=10` (`ep` already in the stated span) it skips the event at `ep` and starts at `54974`; with `ep=54950, P=1` it counts events `54951..54963` before the span. This changes `n_ev`, `n_gl`, and the shared-glitch veto. Minimal fix: set the first in-span epoch with `t = ep + P * math.ceil((54964 - ep) / P)` (or equivalently subtract/add until `t >= 54964`).

- **High — `.github/workflows/bigrun-vast.yml`, listing line 167.** `for b in ...; do [ -f "$b" ] && tar xzf "$b" -C /tmp/got 2>/dev/null; done` does not guard `tar`. If any batch remains corrupt/truncated after the machine’s checksum retry, `tar` exits nonzero; under the Actions shell `-e` this aborts the Bench step before building `retry.txt`, before the final push, and before killing the pusher. Fix: check `tar` success, extract into a temporary directory, and merge only on success (`if tar xzf "$b" -C "$tmp"; then cp -a "$tmp/." /tmp/got/; fi`).

Verified correct in this diff: `bigrun_star.sh` pass summary accounting and cache-retention condition; `bigrun_cached.sh` reuse path; `glitch_veto.py` mask merge/overlap search and BKJD conversion; `gostop.py` Poisson tail/bin logic. No other real bugs found.

## A_kbonus_share_paid.diff

- **Medium — `tools/perf/fold_times.py`, listing lines 229–230.** The script documents “kernel ms = last field of the first pass’s fold lines”, but `km += float(f[10])` sums every `fold` line in the result file. With `KR_PASSES=2` (as used in `pod_equiv_bench.sh`), the reported “pass-1 screen+refine kernels” includes pass 2 as well. Minimal fix: restrict the summation to the first pass’s `fold` lines (filter on the pass field) before summing.

Verified correct in this diff: `kbonus_download.sh` share key includes the conversion settings and writes `DONE`/`SKIP` atomically; `pilot_pod_run.sh` variant sequencing and per-PID share cleanup are serialized correctly; `compare_results.py` canonicalization matches the stated removable timing fields. No other real bugs found.
