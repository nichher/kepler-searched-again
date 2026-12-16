#!/bin/bash
# K2 search on one rented GPU machine (run from the repo root after scripts/k2/k2_setup.sh):
#   K2 jobs ("EPIC CAMPAIGN key [key]", keys relative to s3://stpubdata/k2/public/lightcurves/) in chunks
#   of K2_CHUNK; for each chunk: download (the next chunk downloads meanwhile), dump with long-lived Python
#   workers (tools/k2/k2_dump.py --batch), search every dump on the GPU (tools/kr_search.cu, NJOBS
#   processes, KR_GPU_SLOTS of them folding at a time), keep the compact result lines, delete the inputs.
# Output: /root/k2out/<chunk>.txt.gz (k2dump, tce, best, star and pass-1 fold lines of every star),
#         /root/k2out/<chunk>.done; /root/k2.done when all chunks are finished or STOP_EPOCH has passed.
# Usage: k2_machine.sh JOBS NJOBS [STOP_EPOCH]     env: K2_CHUNK (200), KR_GPU_SLOTS (4), K2_DUMPERS (NJOBS/2)
set -u -o pipefail; K2_SEARCH_BIN=${K2_SEARCH_BIN:-build/kr_search}
JOBS=$1; NJOBS=$2; STOP=${3:-0}
R=$PWD; W=/root/k2w; O=/root/k2out; mkdir -p $W $O
export OMP_NUM_THREADS=1 KR_GPU_LOCK_DIR=/root/gpulock KR_GPU_SLOTS=${KR_GPU_SLOTS:-4}; mkdir -p $KR_GPU_LOCK_DIR
CH=${K2_CHUNK:-200}; ND=${K2_DUMPERS:-$(( (NJOBS + 1) / 2 ))}
split -l "$CH" -d -a 5 "$JOBS" $W/chunk.
fetch() {   # $1 = chunk file -> $1.d/fits/
  local d=$1.d; mkdir -p $d/fits
  awk '{for (i = 3; i <= NF; i++) print $i}' "$1" | xargs -P 32 -I{} sh -c 'f='"$d"'/fits/$(basename {}); [ -s $f ] || curl -sf --retry 4 --retry-delay 5 -o $f https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/{} || echo "nofile {}"' > $d/fetch.log 2>&1
  touch $d/fetched
}
search1() { d=$1; b=$(basename $d)
  $R/${K2_SEARCH_BIN:-build/kr_search} $d 2> $d.err | grep -E '^(tce|best|star|fold) ' > $d.res || echo "star ${b%%-*} fail rc $? $(tail -c 200 $d.err | tr '\n' ' ')" >> $d.res; }
export -f search1; export R K2_SEARCH_BIN
chunks=$(ls $W/chunk.* | grep -v '\.d$')
first=$(echo "$chunks" | head -1); fetch "$first"
prev=""
for c in $chunks; do
  n=$(basename $c); [ -f $O/$n.done ] && continue
  if [ "$STOP" -gt 0 ] && [ "$(date +%s)" -ge "$STOP" ]; then echo "stop time reached before $n"; break; fi
  nxt=$(echo "$chunks" | grep -A1 -x "$c" | tail -n +2)
  [ -f $c.d/fetched ] || fetch "$c"
  [ -n "$nxt" ] && { fetch "$nxt" & fpid=$!; } || fpid=""
  t0=$(date +%s)
  d=$c.d; mkdir -p $d/dump
  awk -v d="$d" '{ f = ""; for (i = 3; i <= NF; i++) { k = $i; sub(/.*\//, "", k); f = f " " d "/fits/" k }; printf "%s/dump/%s-c%s %s%s\n", d, $1, $2, $1, f }' $c > $d/dumpjobs
  split -n r/$ND $d/dumpjobs $d/dj.
  for j in $d/dj.*; do python3 $R/tools/k2/k2_dump.py --batch < $j > $j.out 2>&1 & done; wait $(jobs -p | grep -vx "${fpid:-x}") 2>/dev/null
  t1=$(date +%s)
  ls -d $d/dump/*/ 2>/dev/null | sed 's#/$##' | xargs -P "$NJOBS" -I{} bash -c 'search1 {}'
  t2=$(date +%s)
  { cat $d/dj.*.out; cat $d/dump/*.res 2>/dev/null; } | gzip -c > $O/$n.txt.gz.tmp && mv $O/$n.txt.gz.tmp $O/$n.txt.gz
  nok=$(zcat $O/$n.txt.gz | grep -c '^star .* ok'); nj=$(wc -l < $c)
  echo "$n jobs $nj searched_ok $nok dump_s $((t1 - t0)) search_s $((t2 - t1)) missing_files $(grep -c nofile $d/fetch.log)" | tee $O/$n.done
  rm -rf $d
  [ -n "$fpid" ] && wait $fpid
done
touch /root/k2.done
