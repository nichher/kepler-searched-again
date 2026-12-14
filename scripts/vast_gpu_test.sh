#!/bin/bash
# Rent one Vast.ai machine of GPU type $1, run scripts/gpu_test.sh on it over SSH, print its output,
# destroy the machine (trap; plus the machine's own self-destroy guard after 1 hour).
set -u -o pipefail
GPU=$1; RANK=${2:-0}; LABEL="${KLAB:-kepler}-gputest-$(echo "$GPU" | tr 'A-Z_' 'a-z-')-$RANK"
log() { echo "[$LABEL] $*"; }
offer=$(vastai search offers "num_gpus=1 gpu_name=$GPU cpu_cores_effective>=${MIN_CPU:-8} cuda_vers>=12.6 reliability>0.97 inet_down>=200 disk_space>=30 dph_total<=${MAX_RATE:-0.45} verified=true rentable=true" -o 'dph_total' --raw | jq -c "[.[] | select((.public_ipaddr // \"\") as \$ip | (\"${SKIP_IPS:-137.175.22.196}\" | split(\" \") | index(\$ip)) | not)] | .[$RANK] // empty")
[ -n "$offer" ] || { log "no offer"; exit 2; }
oid=$(echo "$offer" | jq -r .id); log "offer $oid \$$(echo "$offer" | jq -r '.dph_total | . * 1000 | round / 1000')/h"
guard="(sleep 10800; curl -s -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/) > /root/guard.log 2>&1 &"
iid=$(vastai create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk 30 --ssh --direct --label "$LABEL" --onstart-cmd "$guard" --raw | jq -r '.new_contract // empty')
[ -n "$iid" ] || { log "create failed"; exit 2; }
trap 'log "destroying $iid"; vastai destroy instance "$iid" -y >/dev/null 2>&1 || vastai destroy instance "$iid" >/dev/null 2>&1' EXIT
S=""
for i in $(seq 150); do
  st=$(vastai show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
  if [ "$st" = running ]; then
    [ "${attached:-}" ] || { vastai attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
    url=$(vastai ssh-url "$iid" 2>/dev/null | tail -1); h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
    ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null && { S=$h; P=$p; break; }
  fi
  sleep 10
done
[ -n "$S" ] || { log "never reachable (status ${st:-?}; $(vastai ssh-url "$iid" 2>&1 | tail -1); $(ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "${p:-22}" "${h:-x}" true 2>&1 | tail -1))"; exit 3; }
git archive --format=tar.gz -o /tmp/$LABEL.tgz HEAD
for t in 1 2 3; do scp -q -o StrictHostKeyChecking=no -P "$P" /tmp/$LABEL.tgz "$S:/root/src.tgz" && break; sleep 20; done
ssh -o StrictHostKeyChecking=no -o ServerAliveInterval=30 -p "$P" "$S" "mkdir -p /root/k && cd /root/k && tar xzf /root/src.tgz && timeout 9000 bash ${TEST_SCRIPT:-scripts/gpu_test.sh}" 2>&1 | sed "s/^/[$LABEL] /"
