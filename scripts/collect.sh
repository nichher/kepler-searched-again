#!/bin/bash
# Collector for the kepler-pilot-* pods (GitHub Actions; KEY and API in the environment; run from
# the repo root). For each pod:
#   1. read its state first (done + exit status | running | starting), then its progress;
#   2. have it pack all new result files into an immutable batch (scripts/pod_batch.sh);
#   3. copy every batch not yet on branch pilot-results, each verified by sha256, to
#      results/<stage>/<pod>-<id>/batches/, plus the pod's star list (expected.txt) and run log;
#   4. a pod seen done before step 2 is complete once all its batches are here: its missing stars
#      (no result file: not started before STOP_NEW, or lost) go to missing.txt (the retry list).
# Everything is committed and pushed; only after a successful push are complete pods released
# (/root/collected) and deleted. Pods running the old result format (no pod_batch.sh) are not
# copied (the old collector did that); they are released once done.
set -u -o pipefail
# STOP_STAGES (env, or stop.conf in the repo root): stages to end now; their pods are collected like
# finished ones and then deleted, whatever their state (stars not yet done go to missing.txt)
[ -f stop.conf ] && source stop.conf
STOP_STAGES=${STOP_STAGES:-}
source scripts/runpod_lib.sh
source scripts/res_git.sh
all_pods=$(rp_pods) || { echo "cannot list pods (API error)"; exit 1; }   # an error is not "no pods" (DeepSeek audit)
pods=$(echo "$all_pods" | awk 'index($2, "kepler-pilot-") == 1')
echo "Runpod: $(rp_balance)"
[ -n "$pods" ] || { echo "no kepler-pilot pods"; exit 0; }
res_setup
: > /tmp/deletable; bad=0
while read -r id name cost status; do
  stage=$(echo "$name" | sed 's/^kepler-pilot-//; s/-[0-9]*$//')
  dir=res/results/$stage/$name-$id
  echo "================ $name ($id) \$$cost/hr $status"
  r=$(rp_ex "$id" 'if [ -f /root/done ]; then echo "done $(cat /root/exit_status 2>/dev/null || echo ?)"; elif [ -f /root/started ]; then echo running; else echo starting; fi')
  if [ "$(echo "$r" | jq -r '.exitCode // 1' 2>/dev/null)" != 0 ]; then
    echo "not reachable: $(echo "$r" | head -c 200)"
    # a pod whose container has exited holds nothing we can still read: release it
    echo "$r" | grep -qi 'container is not running\|pod is not running' && { echo "container exited: deleting"; echo "$id" >> /tmp/deletable; }
    continue
  fi
  state=$(echo "$r" | jq -r .stdout | head -n 1)
  case " $STOP_STAGES " in *" $stage "*)
    # bracketed patterns: the sh -c running this line must not match them and kill itself (DeepSeek audit 2026-12-17)
    rp_ex "$id" 'pkill -f "[p]ilot_pod_run.sh"; pkill -f "[x]args"; pkill -f "[s]earch_star.sh"; pkill -f "[o]ctave-cli"; pkill -f "[k]r_search"; touch /root/done' > /dev/null
    state="done (stopped by STOP_STAGES)";;
  esac
  echo "state: $state"
  rp_ex "$id" 'tail -n 8 /root/run.log 2>/dev/null; cd /root/out 2>/dev/null && { n=$(ls stars 2>/dev/null | wc -l);
    echo "result files $n of $(wc -l < /root/stars_canon.txt 2>/dev/null || echo ?): ok $(grep -l "^status [0-9]* ok" -r stars 2>/dev/null | wc -l), fail $(grep -l "^status [0-9]* fail" -r stars 2>/dev/null | wc -l), fallback $(grep -l "^status [0-9]* fallback" -r stars 2>/dev/null | wc -l)";
    ls -t stars 2>/dev/null | head -n 3 | while read -r f; do head -n 1 "stars/$f"; done; }
    nvidia-smi --query-gpu=utilization.gpu,memory.used,memory.total --format=csv,noheader 2>/dev/null; uptime; free -g | sed -n 2p' \
    | jq -r .stdout
  if [ "$(rp_ex "$id" 'test -f /root/kepler/scripts/pod_batch.sh' | jq -r '.exitCode // 1')" != 0 ]; then
    # old result format (no pod_batch.sh): collected by the old collector; release it once done
    if [ "$(rp_ex "$id" 'test -f /root/done' | jq -r '.exitCode // 1')" = 0 ]; then
      echo "old result format, done: released without copying"; echo "$id" >> /tmp/deletable
    else echo "old result format: skipped"; fi
    continue
  fi
  mkdir -p "$dir/batches"
  [ "$state" = starting ] && continue
  r=$(rp_ex "$id" 'bash /root/kepler/scripts/pod_batch.sh')
  [ "$(echo "$r" | jq -r '.exitCode // 1' 2>/dev/null)" = 0 ] || { echo "batching failed: $(echo "$r" | head -c 300)"; bad=1; continue; }
  echo "$r" | jq -r .stdout > /tmp/batches.txt
  podok=1
  while read -r b size sha nstars; do
    [ -n "$b" ] || continue
    if [ -f "$dir/batches/$b.tgz" ] && [ "$(sha256sum < "$dir/batches/$b.tgz" | cut -c1-64)" = "$sha" ]; then continue; fi
    if rp_get "$id" "/root/out/batches/$b.tgz" "$dir/batches/$b.tgz"; then echo "copied $b: $nstars stars, $size bytes"
    else echo "transfer of $b failed"; podok=0; bad=1; fi
  done < /tmp/batches.txt
  cp /tmp/batches.txt "$dir/batches.txt"
  [ -s "$dir/expected.txt" ] || rp_get "$id" /root/stars_canon.txt "$dir/expected.txt" || rm -f "$dir/expected.txt"
  rp_ex "$id" 'tail -c 40000 /root/run.log > /root/run.tail 2>/dev/null' > /dev/null
  rp_get "$id" /root/run.tail "$dir/run.log" || echo "run log not copied"
  case "$state" in done*)
    if [ "$podok" = 1 ] && [ -s "$dir/expected.txt" ]; then
      for t in "$dir"/batches/*.tgz; do [ -e "$t" ] && tar tzf "$t"; done | sed -n 's,^stars/\([0-9]*\)\.txt$,\1,p' | sort -u > /tmp/got
      sort -u "$dir/expected.txt" | comm -23 - /tmp/got > "$dir/missing.txt"
      echo "complete: $(wc -l < /tmp/got) result files, $(wc -l < "$dir/missing.txt") stars missing (retry list $dir/missing.txt)"
      echo "$id" >> /tmp/deletable
    else echo "done, but not all of its results are here yet: kept"; fi;;
  esac
done <<< "$pods"
res_push "pilot results $(date -u +%FT%TZ)" || { echo "push failed: no pod is released"; exit 1; }
while read -r id; do
  [ -n "$id" ] || continue
  rp_ex "$id" 'touch /root/collected' > /dev/null; rp_del "$id" || { echo "delete of $id not confirmed"; bad=1; }
done < /tmp/deletable
exit $bad
