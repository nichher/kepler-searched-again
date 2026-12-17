HIGH / sure — `scripts/vultr_glow.sh:8` (`vultr_nasa.sh:10,240-243`)
- Code: `KR_PREFIX=kr-glow KR_LIB=1 source "$(dirname "$0")/vultr_nasa.sh"`; `vultr_nasa.sh` ends with `case "${1:-}" in settings|... ) "cmd_$1";;`.
- Failure: Sourcing `vultr_nasa.sh` executes its dispatcher on `vultr_glow.sh`'s `$1` before glow defines its functions. `vultr_glow.sh settings` runs NASA's `cmd_settings` (expects `STAGE`/`LIST`, not `GLOW_*`) and dies; `vultr_glow.sh destroy` runs NASA's `cmd_destroy` against `kr-nasa-*` instances; `start` uploads `vultr_nasa_vm.sh` instead of `vultr_glow_vm.sh`. Also `KR_PREFIX=kr-glow` is ignored: `vultr_nasa.sh:10` hardcodes `LABEL=kr-nasa-...`, so glow's VMs are `kr-nasa-*` and collide with NASA cleanup/destroy.
- Fix: guard the dispatcher (`[ "${KR_LIB:-0}" = 1 ] && return 0 2>/dev/null || true`) and use `LABEL=${KR_PREFIX:-kr-nasa}-...`.

HIGH / sure — `scripts/vultr_gpu_probe.sh:22,52,57,59,63`
- Code: `destroy() { [ -n "$ID" ] && del_inst "$ID"; ID=""; }`
- Failure: If `del_inst` fails (VM locked, API error), `destroy` clears `ID` and returns 0. The failed instance is no longer tracked by the EXIT trap or later `destroy` call, and the script still exits 0 after printing the leftover list. A paid probe/GPU instance can be left running indefinitely.
- Fix: `destroy() { [ -n "$ID" ] && { del_inst "$ID" || { echo "DESTROY FAILED $ID"; return 1; }; }; ID=""; }` and fail the script if any instance remains.

HIGH / sure — `scripts/vast_gpu_test.sh:26,29-35`
- Code: `for t in 1 2 3; do scp ... && break; sleep 20; done`; `$SSHQ "mkdir ... && (nohup ...)" || log "start failed"`; poll loop `for i in $(seq 190)`; final `cat /root/test.log ... > /tmp/$LABEL.out`.
- Failure: If all scp attempts fail, or the remote `tar`/start command fails, the script only logs "start failed" and then polls for `/root/test.done` for 190 minutes. After the guard destroys the machine, the `cat` retries fail, `/tmp/$LABEL.out` is empty/truncated, and the script exits 0. This silently loses the test, bills ~3h of GPU, and reports success to the caller.
- Fix: `exit 3` immediately after scp/start failure, require `/root/test.done` to be observed, and exit non-zero if the log cannot be retrieved.

HIGH / sure — `scripts/vultr_gpu_probe.sh:25` vs `scripts/vultr_gpu_prof.sh:9,46-47,191`
- Code: probe: `select(.label | startswith("kr-gpuprobe-")) | .id ... del_inst "$old"`; prof: `LABEL=kr-gpuprobe-${GITHUB_RUN_ID...}` and `ours()` matches tag `kr-auto` + `startswith("kr-gpuprobe-")`.
- Failure: Both workflows share the `kr-gpuprobe-*` prefix and `kr-auto` tag. A probe run deletes any running GPU-profiling VM; a profiling `cleanup` (`vultr_gpu_prof.sh:90-98`) destroys a running probe instance / another run's instance with a different `${GITHUB_RUN_ID}`. Paid machines and profiling work are destroyed by unrelated jobs.
- Fix: use distinct prefixes (`kr-gpuprof-*` for profiler, `kr-gpuprobe-*` for probe) and match exact `$LABEL` or run id.

HIGH / check — `scripts/vultr_glow.sh:41,47` and `scripts/vultr_glow_vm.sh:31,42`
- Code: runner does `setenv GLOW_START "$GLOW_START"; setenv GLOW_COUNT "$GLOW_COUNT"` and starts VM with only `bash /root/kr_vm.sh https://... $GITHUB_REF_NAME $GITHUB_SHA $DEADLINE`; VM does `source vultr.conf` then uses `$GLOW_START`, `$GLOW_COUNT`.
- Failure: The per-shard `GLOW_START`/`GLOW_COUNT` are written only to the runner's `GITHUB_ENV`; they are never passed to the VM or its SSH command. The VM reads whatever is in the committed `vultr.conf`: if absent, `set -u` aborts at line 42; if static, every shard searches the same range. Check `vultr.conf`/workflow, but as shown the shard bounds do not reach the VM.
- Fix: pass `GLOW_START`, `GLOW_COUNT`, `GLOW_STAGE` as arguments/env on the SSH command and set them before `glow_batch.py`.

MED / sure — `scripts/vultr_gpu_prof.sh:76`
- Code: `est=$(awk -v h="$price" -v m="$VM_MIN" 'BEGIN { printf "%.2f", h * (m + 15) / 60 }')`
- Failure: Cost estimate allows only 15 min overhead, but `cmd_create` waits up to 20 min for active plus up to ~13 min for SSH (line 133-143), and destroy can take more. With `VM_MIN=60`, a $3.20/h plan estimates $4.00 and passes `MAX_USD=4`, while actual 60+35+destroy minutes exceeds $4 by >30%. Wrong billing guard.
- Fix: use the same `m + 60` worst-case overhead as `vultr_nasa.sh:88`.

MED / check — `scripts/vet_live.sh:128`
- Code: `for i in $(awk '{print $1}' "$w/un/status.txt"); do rm -rf "$VL_CACHE/$(printf %09d "$i")"; done`
- Failure: If `status.txt` stores zero-padded KIC IDs (e.g. `001198642`), bash `printf %09d` parses the leading `0` as octal; `8`/`9` in the ID make printf fail (output `0` or empty). `rm -rf` then targets `000000000` or `$VL_CACHE/` itself, potentially deleting the whole light-curve cache instead of one star.
- Fix: `printf %09d $((10#$i))` or strip leading zeros before formatting.

MED / check — `scripts/vet_live.sh:100`
- Code: `awk -F, -v p="$PROCS" ... 'NR == 1 { h = $0; for (i = 1; i <= NF; i++) if ($i == "robust") c = i; next } $c == 1 { ... }' "$w/cands.csv"`
- Failure: Python's `csv` writer defaults to CRLF. If `batch_candidates.py` writes `robust` as the last header field, awk sees `"robust\r"`, so `c` stays 0; no rows are selected (`n=0`), the batch is published with only a header, and the light curves are deleted as if no robust candidates existed. Check the CSV writer/column order.
- Fix: strip CR first (`tr -d '\r' < cands.csv`) or normalize `$i` with `sub(/\r$/, "", $i)`.

LOW / sure — `scripts/vultr_gpu_probe.sh:20`
- Code: `for i in $(seq 1 20); do api DELETE "instances/$1" > /dev/null && ...; sleep 15; done`
- Failure: A DELETE on an already-gone instance returns HTTP 404; `api` returns 1, so the function retries for 5 minutes and prints `DESTROY FAILED` even though the instance no longer exists.
- Fix: treat `lastcode = 404` as success, as `vultr_gpu_prof.sh:53` / `vultr_nasa.sh:54` do.
