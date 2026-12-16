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
# (/root/collected) and deleted. A pod whose container already exited (stopAt reached) holds nothing we
# can read: its shard's stars that are not in a copied batch are written to missing.txt (from
# results/<stage>/shards.conf) and pushed BEFORE the pod is deleted; without shards.conf it is kept.
# Pods running the old result format (no pod_batch.sh) are reported and never deleted here.
# ONLY_STAGE (env): collect only that stage's pods (the launcher's own collect rounds).
set -u -o pipefail
# STOP_STAGES (env, or stop.conf in the repo root): stages to end now; their pods are collected like
# finished ones and then deleted, whatever their state (stars not yet done go to missing.txt)
[ -f stop.conf ] && source stop.conf
STOP_STAGES=${STOP_STAGES:-}
source scripts/runpod_lib.sh
source scripts/res_git.sh
pods=$(rp_pods) || { echo "cannot list pods"; exit 1; }
pods=$(echo "$pods" | awk -v s="${ONLY_STAGE:-}" 'index($2, "kepler-pilot-") == 1 && (s == "" || index($2, "kepler-pilot-" s "-") == 1)')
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
    # a pod whose container has exited holds nothing we can still read: write its unfinished stars down
    # as missing (pushed before the delete), then release it
    # (a pod still being provisioned can answer the same way: only one older than 60 min by the ledger, or
    # one the API lists as EXITED, counts as exited)
    born=$(awk -F, -v i="$id" '$4 == i && $8 + 0 > 0 { print $1; exit }' res/ledger.csv 2>/dev/null)
    age=$(( $(date +%s) - $(date -d "${born:-now}" +%s 2>/dev/null || date +%s) ))
    if echo "$r" | grep -qi 'container is not running\|pod is not running' && { [ "$age" -gt 3600 ] || [ "$status" = EXITED ]; }; then
      conf=res/results/$stage/shards.conf; k=${name##*-}
      if [ -f "$conf" ]; then
        read -r l p <<< "$(sed -n '1s/^LIST=\(.*\) PODS=\(.*\)$/\1 \2/p' "$conf")"
        if [ ! -f "$l" ]; then   # this checkout (e.g. branch pilot-collect) may lack the lists: take it from the launch commit
          c=$(sed -n '2s/^commit //p' "$conf"); mkdir -p "$(dirname "$l")"
          git fetch -q --depth=1 origin "$c" 2>/dev/null && git show "$c:$l" > "$l" 2>/dev/null || rm -f "$l"
        fi
        if [ -f "$l" ] && [ -n "$p" ]; then
          mkdir -p "$dir/batches"
          grep -E '^[0-9]+$' "$l" | sed -E 's/^0+([0-9])/\1/' | awk '!seen[$0]++' | awk -v p="$p" -v k="$k" '(NR - 1) % p == k' | sort -u > /tmp/shard
          [ -s "$dir/expected.txt" ] || cp /tmp/shard "$dir/expected.txt"
          for d in res/results/$stage/$name-*/batches; do for t in "$d"/*.tgz; do [ -e "$t" ] && tar tzf "$t"; done; done \
            | sed -n 's,^stars/\([0-9]*\)\.txt$,\1,p' | sort -u > /tmp/got
          comm -23 /tmp/shard /tmp/got > "$dir/missing.txt"
          echo "lost: container exited before collection; $(wc -l < "$dir/missing.txt") of $(wc -l < /tmp/shard) shard stars go to $dir/missing.txt"
          echo "$(date -u +%FT%TZ) container exited before collection: $(wc -l < "$dir/missing.txt") stars to retry" > "$dir/LOST.txt"
          echo "$id" >> /tmp/deletable
        else echo "container exited, but $l is not in this checkout: kept"; bad=1; fi
      else echo "container exited, no $conf: kept (its shard cannot be listed)"; bad=1; fi
    fi
    continue
  fi
  state=$(echo "$r" | jq -r .stdout | head -n 1)
  case " $STOP_STAGES " in *" $stage "*)
    rp_ex "$id" 'pkill -f pilot_pod_run.sh; pkill -f xargs; pkill -f search_star.sh; pkill -f octave-cli; pkill -f kr_search; touch /root/done' > /dev/null
    state="done (stopped by STOP_STAGES)";;
  esac
  echo "state: $state"
  rp_ex "$id" 'tail -n 8 /root/run.log 2>/dev/null; cd /root/out 2>/dev/null && { n=$(ls stars 2>/dev/null | wc -l);
    echo "result files $n of $(wc -l < /root/stars_canon.txt 2>/dev/null || echo ?): ok $(grep -l "^status [0-9]* ok" -r stars 2>/dev/null | wc -l), fail $(grep -l "^status [0-9]* fail" -r stars 2>/dev/null | wc -l), fallback $(grep -l "^status [0-9]* fallback" -r stars 2>/dev/null | wc -l)";
    ls -t stars 2>/dev/null | head -n 3 | while read -r f; do head -n 1 "stars/$f"; done; }
    nvidia-smi --query-gpu=utilization.gpu,memory.used,memory.total --format=csv,noheader 2>/dev/null; uptime; free -g | sed -n 2p' \
    | jq -r .stdout
  if [ "$(rp_ex "$id" 'test -f /root/kepler/scripts/pod_batch.sh' | jq -r '.exitCode // 1')" != 0 ]; then
    # old result format (no pod_batch.sh): this collector cannot copy it, so it never deletes it either
    echo "old result format: not copied and not deleted (collect it by hand)"; bad=1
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
