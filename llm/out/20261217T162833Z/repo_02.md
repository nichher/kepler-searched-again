- **HIGH / sure — scripts/pilot_pod_run.sh:84-89,109**  
  `one()` ends with `return 0`, and the script ends with `exit 0`.  
  Failure: if every star fails download/search (or all exit `99` past `STOP_NEW`), `xargs` returns 0, the EXIT trap writes `0` to `/root/exit_status`, and `launch.sh:27` therefore uses `lim=7200` (2 h) instead of `1800` (30 min). A failed/empty paid GPU pod is kept for 2 h.  
  Fix: make `one` return non-zero on failed/fallback stars (except deliberate `99`), and make the pod exit non-zero when no usable results were produced.

- **HIGH / likely — scripts/launch.sh:49-51**  
  `pod=$(curl ...); id=$(echo "$pod" | jq -r '.id // empty'); [ -n "$id" ] || { ... continue; }`  
  Failure: if Runpod creates the pod but the response is lost/timed out or malformed, `id` is empty and the script just continues. The created pod is neither deleted nor ledgered and runs to `stopAt`, bypassing budget accounting.  
  Fix: when `id` is empty, query `rp_pods` by the deterministic pod name and delete/record it before continuing, or abort the launch.

- **HIGH / sure — scripts/launch.sh:56,69-70**  
  `rp_del "$id" || echo "  DELETE NOT CONFIRMED: $id"` ... `ledger 0.25`  
  Failure: if `DELETE` returns non-2xx/network error, the pod may keep running until `stopAt` for full `HOURS`, but the ledger records only 0.25 h (or nothing in the over-rate branch). Budget reservations are then understated and more pods can be launched. Also a “never started” pod can have been up through `rp_ready` (up to 10 min) plus upload before deletion, exceeding the claimed quarter hour.  
  Fix: on failed deletion retry/abort and reserve full `HOURS`; otherwise ledger actual elapsed time since creation (or conservative `HOURS`).

- **HIGH / likely — scripts/runpod_lib.sh:10-12 and scripts/launch.sh:18**  
  `rp_pods()` pipes curl directly into `jq`; an API error object yields no output, so `existing` is empty.  
  Failure: a transient Runpod API/network error makes the “stage already has pods” guard pass and launches duplicate shards/pods.  
  Fix: have `rp_pods` detect non-array/error responses and return non-zero; `launch.sh` must abort if `rp_pods` fails rather than treating it as “no existing pods”.

- **HIGH / sure — scripts/vast_bench.sh:69-76**  
  `SSH 'bash .../pod_batch.sh' > "$d/batches.txt" || log "batching failed"` ... checksum mismatch only logs.  
  Failure: if batching, `scp`, or checksum verification fails, the script still exits 0; the EXIT trap destroys the Vast instance, losing all results still on the machine.  
  Fix: retry/verify copies and exit non-zero without destroying the instance (or keep it alive) until every batch is verified.

- **HIGH / sure — scripts/vast_cpu.sh:96-115**  
  `collect` returns failure on copy failure or 0 when `status.txt` / `vet/out` is absent; final loop is `for k in 1 2 3; do collect final && break; sleep 30; done`, then the trap destroys the instance.  
  Failure: three failed final copies, or a missing status directory treated as success, destroys the paid machine with uncollected results/logs.  
  Fix: on final collection require a complete transfer and non-empty expected output; if not, abort without destroying/retry.

- **HIGH / likely — scripts/runpod_lib.sh:68**  
  `rp_ex ... && sha256sum /root/src.tgz && tar xzf /root/src.tgz | jq -r .stdout | grep -q "$want"`  
  Failure: if `tar` fails after `sha256sum` prints the correct hash, the remote command exits non-zero but stdout still contains the hash; the pipeline succeeds and `rp_upload` reports success with a partial tree.  
  Fix: inspect the JSON exit code (`jq -e '.exitCode == 0'`) and verify an extracted-file marker before returning success.

- **MED / sure — scripts/runpod_lib.sh:56-57**  
  `for i in $(seq 60); ... && break; ...; done; [ "$i" -lt 60 ] || return 1`  
  Failure: if the pod answers on the 60th attempt, the loop breaks with `i=60`; the following test is false, so a ready pod is deleted/retried.  
  Fix: use a `ready=1` flag or `[ "$i" -le 60 ]`.

- **MED / sure — scripts/launch.sh:22 vs scripts/vast_bench.sh:39 and scripts/vast_cpu.sh:34**  
  Runpod header has 10 columns (`utc,stage,pod,id,gpu,rate,hours,reserved,tag,commit`); Vast rows append an 11th field (`...,${GITHUB_SHA:-unknown},vast`).  
  Failure: `ledger.csv` has rows with a different column count than its header; schema-aware readers/email/export become ambiguous, and `res_resolve` only validates headers, so bad rows merge silently.  
  Fix: add the extra column to the header and all writers, or drop the trailing `vast` field.

- **MED / sure — scripts/pod_batch.sh:9-11**  
  `ls stars | sort > /tmp/pb_all.lst; cat batches/*.lst | sort > /tmp/pb_old.lst; comm -23 ... > /tmp/pb_new.lst`  
  Failure: if a star result file is replaced/re-run in place (`FORCE=1`) after its name was already listed in an old batch, the filename is in `pb_old.lst`, so the updated file is never packed; collectors keep the stale old result.  
  Fix: batch by content/hash/mtime, or record per-file checksums and repack changed files.

- **LOW / check — scripts/profile_tps.sh:18**  
  `python3 tools/export_tps.py "$DIR" "$OUT/table.txt" 1105 72531` omits the `"$KIC"` argument passed by every other caller (`pilot_star.sh:11`, `search_star.sh:16`, `nasa_star.sh:26`).  
  Failure: depending on `export_tps.py`’s interface, this either fails or exports without the target KIC filter; profiling then analyzes the wrong/multiple star.  
  Fix: pass `"$KIC"` as the final argument, matching the other scripts.
