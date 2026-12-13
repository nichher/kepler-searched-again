# Shared Runpod helpers for the GitHub Actions jobs (source it). Needs KEY and API in the environment.
rp_ex()  { curl -s -m 40 -X POST -H "Authorization: Bearer $KEY" -H 'Content-Type: application/json' \
             -d "$(jq -n --arg c "$2" '{command:["sh","-c",$c], timeoutSeconds:25}')" "$API/pods/$1/exec"; }
rp_del() { curl -s -o /dev/null -w "deleted $1: HTTP %{http_code}\n" -X DELETE -H "Authorization: Bearer $KEY" "$API/pods/$1"; }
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
  local i r; for i in $(seq 60); do r=$(rp_ex "$1" true); echo "$r" | jq -e '.exitCode == 0' >/dev/null 2>&1 && break; sleep 10; done
  [ "$i" -lt 60 ] || return 1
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
  rp_ex "$1" "cd /root/kepler && base64 -d /root/src.b64 > /root/src.tgz && sha256sum /root/src.tgz && tar xzf /root/src.tgz" | jq -r .stdout | grep -q "$want"
}
# rp_run ID CMD MAXSEC -> runs CMD detached, waits for it, prints its log
rp_run() {
  rp_ex "$1" "rm -f /root/done; nohup sh -c '$2; touch /root/done' > /root/run.log 2>&1 &" >/dev/null
  local t=0; while [ $t -lt "$3" ]; do sleep 15; t=$((t + 15))
    rp_ex "$1" 'test -f /root/done' | jq -e '.exitCode == 0' >/dev/null && break; done
  rp_ex "$1" 'cat /root/run.log' | jq -r .stdout
}
