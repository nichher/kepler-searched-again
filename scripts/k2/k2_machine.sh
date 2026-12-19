#!/bin/bash
# K2 search on one rented GPU machine (run from the repo root after scripts/k2/k2_setup.sh):
#   K2 jobs ("EPIC CAMPAIGN key [key]", keys relative to s3://stpubdata/k2/public/lightcurves/) in chunks
#   of K2_CHUNK; for each chunk: download (the next chunk downloads meanwhile), dump with long-lived Python
#   workers (tools/k2/k2_dump.py --batch), search every dump on the GPU (tools/kr_search.cu --k2-batch:
#   NJOBS processes, K2_BATCH_N stars per process call; stars a crashed batch did not finish are searched
#   again one per process), keep the compact result lines, delete the inputs.
# Output: /root/k2out/<chunk>.txt.gz (k2dump, tce, best, star and pass-1 fold lines of every star),
#         /root/k2out/<chunk>.done; /root/k2.done when all chunks are finished or STOP_EPOCH has passed.
# Usage: k2_machine.sh JOBS NJOBS [STOP_EPOCH]     env: K2_CHUNK (400), K2_BATCH_N (16), K2_DUMPERS (NJOBS/2)
set -u -o pipefail; K2_SEARCH_BIN=${K2_SEARCH_BIN:-build/kr_search}
JOBS=$1; NJOBS=$2; STOP=${3:-0}
R=$PWD; W=/root/k2w; O=/root/k2out; mkdir -p $W $O
export OMP_NUM_THREADS=1 KR_GPU_LOCK_DIR=none CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0}
CH=${K2_CHUNK:-400}; ND=${K2_DUMPERS:-$(( (NJOBS + 1) / 2 ))}
split -l "$CH" -d -a 5 "$JOBS" $W/chunk.
fetch() {   # $1 = chunk file -> $1.d/fits/
  local d=$1.d; mkdir -p $d/fits
  awk '{for (i = 3; i <= NF; i++) print $i}' "$1" | xargs -P "${K2_DL_P:-128}" -I{} sh -c 'f='"$d"'/fits/$(basename {}); [ -s $f ] || curl -sf --retry 4 --retry-delay 5 --connect-timeout 20 --max-time 300 --speed-limit 2000 --speed-time 60 -o $f https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/{} || echo "nofile {}"' > $d/fetch.log 2>&1
  touch $d/fetched
}
search1() { d=$1; b=$(basename $d)
  timeout 600 $R/${K2_SEARCH_BIN:-build/kr_search} $d 2> $d.err | grep -E '^(tce|best|star|fold|spsd) ' > $d.res || echo "star ${b%%-*} fail rc $? $(tail -c 200 $d.err | tr '\n' ' ')" >> $d.res; }
searchb() {   # $1 = list of dump dirs; per star, its lines go to <dir>.res; k2done marks the finished ones
  timeout 1200 $R/${K2_SEARCH_BIN:-build/kr_search} --k2-batch 7.1 $(cat $1) 2> $1.err | awk -v L="$1" '
    BEGIN { while ((getline d < L) > 0) dirs[n++] = d }
    $1 == "k2done" { for (j = 0; j < nb; j++) print buf[j] > (dirs[$2] ".res"); close(dirs[$2] ".res"); nb = 0; print dirs[$2] > (L ".ok"); next }
    $1 ~ /^(tce|best|star|fold|spsd)$/ { buf[nb++] = $0 }'
}
export -f search1 searchb; export R K2_SEARCH_BIN
chunks=$(ls $W/chunk.* | grep -v '\.d$')
# downloads run ahead in the background (the bottleneck on most hosts), at most K2_AHEAD chunks ahead
( for c in $chunks; do n=$(basename $c); [ -f $O/$n.done ] && continue
    while [ "$(ls -d $W/chunk.*.d 2>/dev/null | wc -l)" -gt "${K2_AHEAD:-3}" ]; do sleep 2; done
    fetch "$c"; done ) & fpid=$!
for c in $chunks; do
  n=$(basename $c); [ -f $O/$n.done ] && continue
  if [ "$STOP" -gt 0 ] && [ "$(date +%s)" -ge "$STOP" ]; then echo "stop time reached before $n"; break; fi
  tw=$(date +%s); while [ ! -f $c.d/fetched ]; do sleep 1; done
  t0=$(date +%s)
  d=$c.d; mkdir -p $d/dump
  awk -v d="$d" '{ f = ""; for (i = 3; i <= NF; i++) { k = $i; sub(/.*\//, "", k); f = f " " d "/fits/" k }; printf "%s/dump/%s-c%s %s%s\n", d, $1, $2, $1, f }' $c > $d/dumpjobs
  split -n r/$ND $d/dumpjobs $d/dj.
  dp=""; for j in $d/dj.*; do timeout 1800 python3 $R/tools/k2/k2_dump.py --batch < $j > $j.out 2>&1 & dp="$dp $!"; done; wait $dp
  t1=$(date +%s)
  ls -d $d/dump/*/ 2>/dev/null | sed 's#/$##' > $d/dirs; split -l "${K2_BATCH_N:-16}" $d/dirs $d/bl.
  ls $d/bl.* | xargs -P "$NJOBS" -I{} bash -c 'searchb {}'
  cat $d/bl.*.ok 2>/dev/null | sort > $d/ok; sort $d/dirs | comm -23 - $d/ok > $d/redo   # unfinished (crash): one per process
  [ -s $d/redo ] && { echo "$(basename $c): $(wc -l < $d/redo) stars searched again singly"; xargs -P "$NJOBS" -I{} bash -c 'search1 {}' < $d/redo; }
  t2=$(date +%s)
  { cat $d/dj.*.out; cat $d/dump/*.res 2>/dev/null; } | gzip -c > $O/$n.txt.gz.tmp && mv $O/$n.txt.gz.tmp $O/$n.txt.gz
  nok=$(zcat $O/$n.txt.gz | grep -c '^star .* ok'); nj=$(wc -l < $c)
  echo "$n jobs $nj searched_ok $nok dump_s $((t1 - t0)) search_s $((t2 - t1)) missing_files $(grep -c nofile $d/fetch.log) waited_for_download_s $((t0 - tw))" | tee $O/$n.done
  rm -rf $d
done
kill $fpid 2>/dev/null; rm -rf $W/chunk.*.d
touch /root/k2.done
