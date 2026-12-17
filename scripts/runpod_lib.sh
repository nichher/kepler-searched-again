# Shared Runpod helpers for the GitHub Actions jobs (source it). Needs KEY and API in the environment.
rp_ex()  { curl -s -m 40 -X POST -H "Authorization: Bearer $KEY" -H 'Content-Type: application/json' \
             -d "$(jq -n --arg c "$2" '{command:["sh","-c",$c], timeoutSeconds:25}')" "$API/pods/$1/exec"; }
# rp_del ID -> 0 only when the API confirms the deletion (2xx)
rp_del() {
  local c; c=$(curl -s -m 60 -o /dev/null -w "%{http_code}" -X DELETE -H "Authorization: Bearer $KEY" "$API/pods/$1")
  echo "deleted $1: HTTP $c"; case "$c" in 2*) return 0;; *) return 1;; esac
}
# rp_pods -> one line per pod: ID NAME COST_PER_HR STATUS
# exits non-zero when the API answer is not a pod list (an error must not read as "no pods": DeepSeek audit 2026-12-17)
rp_pods() {
  local r; r=$(curl -sf -m 60 -H "Authorization: Bearer $KEY" "$API/pods") || return 1
  echo "$r" | jq -e 'type == "array" or (type == "object" and (.pods | type) == "array")' >/dev/null 2>&1 || return 1
  echo "$r" | jq -r '(if type == "array" then .[] else .pods[] end)
    | "\(.id) \(.name) \(.costPerHr // .cost // "?") \(.desiredStatus // "?")"'
}
# rp_balance -> "balance $X spend/hr $Y" (GraphQL; empty when unavailable)
rp_balance() {
  local q='{"query":"query { myself { clientBalance currentSpendPerHr } }"}' r
  r=$(curl -s -m 30 -H 'Content-Type: application/json' -H "Authorization: Bearer $KEY" -d "$q" https://api.runpod.io/graphql)
  echo "$r" | jq -e '.data.myself' >/dev/null 2>&1 \
    || r=$(curl -s -m 30 -H 'Content-Type: application/json' -d "$q" "https://api.runpod.io/graphql?api_key=$KEY")
  echo "$r" | jq -r '.data.myself // empty | "balance $\(.clientBalance) spend/hr $\(.currentSpendPerHr)"' 2>/dev/null
}
# rp_get ID REMOTE LOCAL -> 0 when LOCAL is a verified copy of REMOTE (base64 chunks of 60 kB through
# exec, each checked for its exit status and length, then sha256 of the whole file)
rp_get() {
  local id=$1 rem=$2 loc=$3 r out size want off=0 n tries
  r=$(rp_ex "$id" "base64 -w0 '$rem' > '$rem.b64' && stat -c %s '$rem.b64' && sha256sum < '$rem' | cut -c1-64")
  [ "$(echo "$r" | jq -r '.exitCode // 1' 2>/dev/null)" = 0 ] || return 1
  out=$(echo "$r" | jq -r .stdout); size=$(echo "$out" | sed -n 1p); want=$(echo "$out" | sed -n 2p)
  case "$size" in ''|*[!0-9]*) return 1;; esac
  : > "$loc.b64"
  while [ "$off" -lt "$size" ]; do
    n=$(( size - off < 60000 ? size - off : 60000 )); tries=0
    while :; do
      r=$(rp_ex "$id" "tail -c +$((off + 1)) '$rem.b64' | head -c $n")
      if [ "$(echo "$r" | jq -r '.exitCode // 1' 2>/dev/null)" = 0 ] && [ "$(echo "$r" | jq -j .stdout | wc -c)" = "$n" ]; then
        echo "$r" | jq -j .stdout >> "$loc.b64"; break
      fi
      tries=$((tries + 1)); [ "$tries" -lt 4 ] || { rm -f "$loc.b64"; return 1; }; sleep 3
    done
    off=$((off + n))
  done
  base64 -d "$loc.b64" > "$loc" 2>/dev/null && [ "$(sha256sum < "$loc" | cut -c1-64)" = "$want" ] || { rm -f "$loc" "$loc.b64"; return 1; }
  rm -f "$loc.b64"; rp_ex "$id" "rm -f '$rem.b64'" > /dev/null
}
# rp_create CLOUD GPU_ID [old] -> prints pod JSON; pod stops by itself after 40 min and never restarts
rp_create() {
  local stop; stop=$(date -u -d '+40 min' +%Y-%m-%dT%H:%M:%SZ)
  local body; body=$(jq -n --arg g "$2" --arg s "$stop" --arg cl "$1" --arg cf "${3:-any}" '{name:"kepler-gpu", cloud:$cl,
     gpu:({id:$g, count:1} + (if $cf == "old" then {allowedCudaVersions:["12.6","12.8","12.9","13.0"]} else {} end)),
     image:"nvidia/cuda:12.6.3-devel-ubuntu24.04", args:"{\"entrypoint\":[\"/bin/bash\",\"-c\"],\"cmd\":[\"sleep 2400\"]}",
     disk:20, stopAt:$s, restarts:{policy:"NEVER", terminateOnExit:true}}')
  curl -s -X POST -H "Authorization: Bearer $KEY" -H 'Content-Type: application/json' -d "$body" "$API/pods"
}
# rp_ready ID -> 0 when the container answers and a CUDA allocation works
rp_ready() {
  local i r up=0; for i in $(seq 60); do r=$(rp_ex "$1" true); echo "$r" | jq -e '.exitCode == 0' >/dev/null 2>&1 && { up=1; break; }; sleep 10; done
  [ "$up" = 1 ] || return 1   # (was [ $i -lt 60 ]: a pod answering on the 60th try counted as not ready)
  printf '#include <cstdio>\nint main(){void*p;cudaError_t e=cudaMalloc(&p,1<<20);printf("cuda %%s\\n",cudaGetErrorString(e));return e!=cudaSuccess;}\n' > /tmp/hc.cu
  r=$(rp_ex "$1" "echo $(base64 -w0 /tmp/hc.cu) | base64 -d > /root/hc.cu && cd /root && nvcc -o hc hc.cu && ./hc")
  echo "$r" | jq -r .stdout; echo "$r" | jq -e '.exitCode == 0' >/dev/null
}
# rp_upload ID FILE.tgz -> 0 when the archive arrived intact and was unpacked in /root/kepler
rp_upload() {
  local want; want=$(sha256sum "$2" | cut -d' ' -f1)
  rp_ex "$1" 'rm -f /root/src.b64; mkdir -p /root/kepler' >/dev/null
  base64 -w0 "$2" | fold -w 3800 > /tmp/chunks.txt
  while read -r ch || [ -n "$ch" ]; do rp_ex "$1" "printf %s '$ch' >> /root/src.b64" >/dev/null; done < /tmp/chunks.txt
  # the hash AND the exit status of the whole command (a failed tar after a good hash was a success: DeepSeek audit)
  local r; r=$(rp_ex "$1" "cd /root/kepler && base64 -d /root/src.b64 > /root/src.tgz && sha256sum /root/src.tgz && tar xzf /root/src.tgz")
  echo "$r" | jq -e '.exitCode == 0' >/dev/null 2>&1 && echo "$r" | jq -r .stdout | grep -q "$want"
}
# rp_run ID CMD MAXSEC -> runs CMD detached, waits for it, prints its log
rp_run() {
  rp_ex "$1" "rm -f /root/done; nohup sh -c '$2; touch /root/done' > /root/run.log 2>&1 &" >/dev/null
  local t=0; while [ $t -lt "$3" ]; do sleep 15; t=$((t + 15))
    rp_ex "$1" 'test -f /root/done' | jq -e '.exitCode == 0' >/dev/null && break; done
  rp_ex "$1" 'cat /root/run.log' | jq -r .stdout
}
