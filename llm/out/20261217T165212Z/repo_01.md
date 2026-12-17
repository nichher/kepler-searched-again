HIGH

- `scripts/k2/k2_machine.sh:51-54` — confidence: sure
  Quote:
  ```bash
  { cat $d/dj.*.out; cat $d/dump/*.res 2>/dev/null; } | gzip -c > $O/$n.txt.gz.tmp && mv $O/$n.txt.gz.tmp $O/$n.txt.gz
  nok=$(zcat $O/$n.txt.gz | grep -c '^star .* ok'); ...
  echo "$n jobs ..." | tee $O/$n.done
  rm -rf $d
  ```
  Failure: if gzip/mv fails (e.g. disk full), there is no error check; `zcat` fails, `nok` becomes 0, but `$n.done` is still written and raw `$d` is deleted. The chunk is gone and `.done` has no matching `.txt.gz`, so `k2_full_machine.sh`'s fetch loop skips it forever.
  Fix: check the pipeline/existence and abort before writing `.done`/`rm`, e.g. `... > "$O/$n.txt.gz.tmp" && mv ... || { echo "pack failed"; exit 1; }`.

- `scripts/k2/k2_full_machine.sh:72-74` — confidence: sure
  Quote:
  ```bash
  for t in 1 2 3 4 5 6 7 8 9 10; do left=$(fetch); [ "$left" = 0 ] && break; ...; done
  log "finished: ..."; break
  ```
  Failure: if after 10 attempts `left` is still nonzero (or `999` because SSH failed), the script still logs "finished", breaks, and exits; the EXIT trap (`line 13-14`) destroys the instance. Finished chunks remaining only on the machine are lost.
  Fix: after the retry loop require `left = 0`; otherwise keep retrying or set a flag so `cleanup()` does not destroy the machine until results are copied.

- `scripts/collect.sh:33` — confidence: likely
  Quote:
  ```bash
  echo "$r" | grep -qi 'container is not running\|pod is not running' && { echo "container exited: deleting"; echo "$id" >> /tmp/deletable; }
  continue
  ```
  Failure: a pod whose container has exited before collection (crash or stop just before polling) is scheduled for deletion without copying any batches and without writing `missing.txt`. Those stars are neither in the results branch nor in the retry list; the collector still exits successfully.
  Fix: do not silently schedule such pods for deletion; set `bad=1` and record the pod/shard as lost/retryable (or keep it for recovery). Only add to `/tmp/deletable` once its results/missing list are accounted for.

- `scripts/collect.sh:38` — confidence: likely (depends on how `rp_ex` invokes the remote command)
  Quote:
  ```bash
  rp_ex "$id" 'pkill -f pilot_pod_run.sh; pkill -f xargs; pkill -f search_star.sh; pkill -f octave-cli; pkill -f kr_search; touch /root/done'
  ```
  Failure: if `rp_ex` runs this through `sh -c`, that shell's command line contains the patterns. `pkill -f pilot_pod_run.sh` kills the invoking shell itself before the later kills and `touch /root/done` run; orphaned `xargs`/workers may continue searching, and the pod is not actually stopped.
  Fix: use bracket patterns so the command does not match its own shell, e.g. `pkill -f '[p]ilot_pod_run.sh'; pkill -f '[x]args'; ...`, and put the stop/touch in a separate `rp_ex` call.

MED

- `scripts/collect.sh:62-64` — confidence: sure
  Quote:
  ```bash
  if [ -f "$dir/batches/$b.tgz" ] && [ "$(sha256sum < ...)" = "$sha" ]; then continue; fi
  if rp_get "$id" "/root/out/batches/$b.tgz" "$dir/batches/$b.tgz"; then echo "copied $b: ..."
  ```
  Failure: the checksum is checked only for an already-present file. After `rp_get` downloads a new batch, the code never compares its sha256 to `$sha`; a truncated/corrupt transfer (or a partial file left by a failing `rp_get`) is treated as copied and can be committed by `res_push`.
  Fix: download to a temp file, verify `sha256sum` against `$sha`, then `mv`; on mismatch/failure delete the temp and set `podok=0 bad=1`.

- `scripts/gpu_pod_run.sh:9-10,20; scripts/gpu_ab_run.sh:6-8` — confidence: sure
  Quote:
  ```bash
  nvcc ... 2>&1 | grep -E "error|registers"
  ...
  touch /root/done
  ```
  Failure: neither script enables `set -e`/`pipefail`; the pipeline status is `grep`'s, and `grep` succeeds both on successful builds (matches `registers`) and compile errors (matches `error`). `gpu_pod_run.sh` then still runs tests and unconditionally `touch /root/done`, so a failed build/test is reported as a completed run. `gpu_ab_run.sh` similarly continues to run stale/missing binaries.
  Fix: use `set -euo pipefail`, run `nvcc` to a log and test its exit status before grepping; only `touch /root/done` after all steps succeed.

- `scripts/kbonus_vast_machine.sh:86-93` — confidence: sure
  Quote:
  ```bash
  SSH 'bash /root/kepler/scripts/pod_batch.sh' > "$d/batches.txt" || log "batching failed"
  ...
  [ "$(sha256sum < "$d/batches/$b.tgz" ...)" = "$sha" ] || log "BATCH $b CHECKSUM MISMATCH"
  ```
  Failure: final `pull` at line 83 is unchecked; both a failed final pull and a failed/checksum-bad batch copy only produce log lines, after which the EXIT trap destroys the instance. If the final live pull also failed, the results exist nowhere after destruction.
  Fix: fail/retry on batching or checksum mismatches (re-`scp` and re-verify); check the final `pull`; do not destroy the machine while no verified copy exists.

- `scripts/glow_commit_results.sh:41-48` — confidence: sure
  Quote:
  ```bash
  for i in 1 2 3 4 5 6; do
    git push ... && { ...; exit 0; }
    sleep ...; git fetch ... || continue
    if ! git rebase ...; then ... fi
  done
  echo "ERROR: could not push"
  ```
  Failure: if the 6th `git push` fails and the following rebase succeeds, the loop ends without trying to push the rebased commit; the script reports failure although the commit is now ready to push. The unpushed result is lost when the job exits.
  Fix: attempt `git push` immediately after a successful rebase (or add a final push after the loop) and only report error if that push fails.
