#!/bin/bash
# One machine of the full K2 run, driven from a GitHub Actions runner:
#   rent a Vast offer of GPU type $1 (eastern hosts in K2_GEO_PREFER first, then cheapest; $2 unused), upload this commit and shard $3 (a jobs
#   file, "EPIC CAMPAIGN key [key]" lines), set up (scripts/k2/k2_setup.sh), run scripts/k2/k2_machine.sh
#   on it detached, copy finished chunk files back to $4 every few minutes, destroy the machine at the end.
# The machine stops taking new chunks at STOP_EPOCH (env, Unix time) and destroys itself after
# K2_GUARD_S (default 6 h) whatever happens; a machine that fails setup is destroyed and the next offer
# rank is tried, up to 3 times. env: MIN_CPU, MAX_RATE, KLAB (label prefix), NJOBS (default: CPUs).
set -u -o pipefail
GPU=$1; RANK=$2; SHARD=$3; OUT=$4; mkdir -p "$OUT"
NAME=$(basename "$SHARD"); LABEL="${KLAB:-k2}-full-$NAME"
log() { echo "[$LABEL $(date -u +%H:%M:%S)] $*"; }
iid=""; cleanup() { [ -n "$iid" ] && { log "destroying $iid"; vastai destroy instance "$iid" -y >/dev/null 2>&1 || vastai destroy instance "$iid" >/dev/null 2>&1; }; iid=""; }
trap cleanup EXIT
git archive --format=tar.gz -o /tmp/$LABEL.tgz HEAD
for try in 1 2 3; do
  # offers in K2_GEO_PREFER (regex on geolocation; MAST's S3 bucket is in us-east-1, so eastern hosts download
  # several times faster) come first, cheapest first within each group; drivers on this runner claim offers
  # through /tmp/k2claim so two drivers never take the same one
  exec 9>/tmp/k2claim.lock; flock 9; touch /tmp/k2claim
  offer=$(vastai search offers "num_gpus=1 gpu_name=$GPU cpu_cores_effective>=${MIN_CPU:-16} cuda_vers>=12.6 reliability>0.97 inet_down>=200 disk_space>=30 dph_total<=${MAX_RATE:-0.45} verified=true rentable=true ${K2_OFFER_EXTRA:-}" -o 'dph_total' --raw \
    | jq -c --arg re "${K2_GEO_PREFER:-^$}" --slurpfile skip <(jq -R 'tonumber? // empty' /tmp/k2claim | jq -s .) \
      '[.[] | select(.id as $i | ($skip[0] | index($i)) | not)] | sort_by([((.geolocation // "") | test($re) | not), .dph_total]) | .[0] // empty')
  [ -n "$offer" ] && echo "$offer" | jq -r .id >> /tmp/k2claim
  flock -u 9; exec 9>&-
  [ -n "$offer" ] || { log "no offer left"; exit 2; }
  oid=$(echo "$offer" | jq -r .id); log "try $try: offer $oid \$$(echo "$offer" | jq -r '.dph_total | . * 1000 | round / 1000')/h $(echo "$offer" | jq -r '.geolocation // "?"')"
  guard="(sleep ${K2_GUARD_S:-21600}; curl -s -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/) > /root/guard.log 2>&1 &"
  iid=$(vastai create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk 30 --ssh --direct --label "$LABEL" --onstart-cmd "$guard" --raw | jq -r '.new_contract // empty')
  [ -n "$iid" ] || { log "create failed"; RANK=$((RANK + 1)); continue; }
  S=""; attached=""
  for i in $(seq 90); do
    st=$(vastai show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
    if [ "$st" = running ]; then
      [ "$attached" ] || { vastai attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
      url=$(vastai ssh-url "$iid" 2>/dev/null | tail -1); h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
      ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null && { S=$h; P=$p; break; }
    fi
    sleep 10
  done
  [ -n "$S" ] || { log "never reachable"; cleanup; RANK=$((RANK + 1)); continue; }
  SSHQ="ssh -o StrictHostKeyChecking=no -o ConnectTimeout=20 -o ServerAliveInterval=15 -p $P $S"
  SCP="scp -q -o StrictHostKeyChecking=no -o ConnectTimeout=20 -P $P"
  ok=""; for t in 1 2 3; do $SCP /tmp/$LABEL.tgz "$S:/root/src.tgz" && $SCP "$SHARD" "$S:/root/jobs.txt" && ok=1 && break; sleep 20; done
  [ -n "$ok" ] || { log "upload failed"; cleanup; RANK=$((RANK + 1)); continue; }
  $SSHQ "mkdir -p /root/k && cd /root/k && tar xzf /root/src.tgz && bash scripts/k2/k2_setup.sh" > /tmp/$LABEL.setup 2>&1
  if ! grep -q '^setup ok' /tmp/$LABEL.setup; then log "setup failed: $(tail -3 /tmp/$LABEL.setup | tr '\n' ' ')"; cleanup; RANK=$((RANK + 1)); continue; fi
  log "$(grep '^setup ok' /tmp/$LABEL.setup)"
  nj=${NJOBS:-$($SSHQ 'n=$(nproc); q=$(awk '"'"'{ if ($1 != "max") printf "%d", $1 / $2 }'"'"' /sys/fs/cgroup/cpu.max 2>/dev/null); [ -n "$q" ] && [ "$q" -gt 0 ] && [ "$q" -lt "$n" ] && n=$q; echo $n')}
  $SSHQ "cd /root/k && (K2_INVERT=${K2_INVERT:-0} nohup bash scripts/k2/k2_machine.sh /root/jobs.txt $nj ${STOP_EPOCH:-0} > /root/machine.log 2>&1 &)" || { log "start failed"; cleanup; RANK=$((RANK + 1)); continue; }
  log "started, $(wc -l < "$SHARD") jobs, $nj search processes"
  break
done
[ -n "$iid" ] || { log "gave up"; exit 3; }
# fetch: copy the chunks finished on the machine and not yet here, results first and .done last, checking each
# gzip, so a .done here always has its results (run 49835645746 lost 32 chunks to one scp of everything that
# failed halfway). Prints how many finished chunks are still not here.
fetch() {
  local want get n=0 c
  want=$($SSHQ "cd /root/k2out 2>/dev/null && for f in *.done; do [ -f \${f%.done}.txt.gz ] && echo \${f%.done}; done" 2>/dev/null) || { echo 999; return; }
  get=""; for c in $want; do [ -f "$OUT/$c.done" ] || get="$get $c.txt.gz $c.done"; done
  if [ -n "$get" ]; then mkdir -p "$OUT/.in"
    $SSHQ "cd /root/k2out && tar cf - $get" 2>/dev/null | tar xf - -C "$OUT/.in" 2>/dev/null
    for c in $want; do [ -f "$OUT/$c.done" ] && continue
      if [ -f "$OUT/.in/$c.done" ] && gzip -t "$OUT/.in/$c.txt.gz" 2>/dev/null; then mv "$OUT/.in/$c.txt.gz" "$OUT/"; mv "$OUT/.in/$c.done" "$OUT/"; fi; done; fi
  $SSHQ "cat /root/machine.log" > "$OUT/machine.log" 2>/dev/null
  for c in $want; do [ -f "$OUT/$c.done" ] || n=$((n + 1)); done; echo $n
}
miss=0
while :; do
  sleep 120
  if $SSHQ "test -f /root/k2.done" 2>/dev/null; then
    for t in 1 2 3 4 5 6 7 8 9 10; do left=$(fetch); [ "$left" = 0 ] && break; log "fetch: $left finished chunks not copied yet (try $t)"; sleep 30; done
    log "finished: $(cat $OUT/*.done 2>/dev/null | awk '{j+=$3; o+=$5} END {print j " jobs, " o " searched ok"}')"; break; fi
  if $SSHQ true 2>/dev/null; then miss=0; fetch > /dev/null; log "$(ls $OUT/*.done 2>/dev/null | wc -l) chunks done; $(tail -1 $OUT/machine.log 2>/dev/null)"
  else miss=$((miss + 1)); log "unreachable ($miss)"; [ $miss -ge 10 ] && { log "lost the machine"; break; }; fi
done
