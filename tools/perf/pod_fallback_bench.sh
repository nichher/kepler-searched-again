#!/bin/bash
# Fallback-only follow-up to pod_equiv_bench.sh: the screen's >4096-events-per-phase hand-over to the exact float32 GPU fold.
# Small star list (setup + builds as in pod_equiv_bench.sh), stitch dumps, then fold-only base vs new at KR_MIN_PERIOD 0.10 and
# 0.06 (events per phase = span / period must exceed 4096), counting the "unsupported by the screen" stderr lines, with
# compare_results --dump (bit level). Usage: pod_fallback_bench.sh LIST BASE_REF [N_STARS]
set -u -o pipefail
LIST0=$1; BASE=${2:-origin/nasa-gpu}; NSTAR=${3:-24}; NEW=/root/kepler; OLD=/root/base; EQ=/root/eq
cd $NEW || exit 1; grep -E "^[0-9]+$" "$LIST0" | head -n "$NSTAR" > /root/list_small.txt; LIST=/root/list_small.txt
export KB_LIST=${KB_LIST:-data/lists/kbonus_full.txt}
printf "%s\n" "KB_LIST=$KB_LIST" KR_GPU_SLOTS=2 KB_FLUX=flat KB_MIN_PSFFRAC=0.5 KB_MIN_QUARTERS=2 KB_CACHE=none KB_VET=0 > pod.env
echo "== D: new code, pilot_pod_run.sh (setup + 3 runs per source, one download) $(date -u +%T)"
t0=$(date +%s); bash scripts/pilot_pod_run.sh "$LIST" c kbonus 0 > /root/runD.log 2>&1; rcD=$?
grep -E '^(CPU allowance|GPUs:|runs per source|result files|unit check exit|fold gpu check: screening)' /root/runD.log
echo "D exit $rcD, whole script $(( $(date +%s) - t0 )) s"
[ "$rcD" = 0 ] || { tail -30 /root/runD.log; exit 1; }
# baseline tree: same NASA code, own build
git worktree add -f $OLD "$BASE" > /dev/null 2>&1 || { echo "worktree failed"; exit 1; }
ln -sfn $NEW/third_party $OLD/third_party
cp $NEW/tools/kr_search.cu $OLD/tools/kr_search.cu
( cd $OLD && make mex gapfill-mex prefold-shims kbonus-mex build/whiten.o > /root/buildB.log 2>&1 \
  && gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o \
  && nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 ) \
  || { echo "baseline build failed"; tail -20 /root/buildB.log; exit 1; }
NJ=$(grep -m1 '^CPU allowance' /root/runD.log | sed -E 's/.*-> ([0-9]+) parallel.*/\1/'); NJ=${NJ:-8}
grep -E '^[0-9]+$' "$LIST" > /root/eq_list.txt
common_env() {
  export LC_ALL=C KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=c OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KR_TABLE_BIN=1
  export KR_GPU_LOCK_DIR=/root/gpulock KR_GPU_SLOTS=2 KB_FLUX=flat KB_MIN_PSFFRAC=0.5 KB_MIN_QUARTERS=2 KB_CACHE=none
  export KR_NGPUS=1 STAR_TIMEOUT=3600
}
mkdir -p /root/dumps
dump1() {   # the front end of scripts/search_star.sh, keeping the dump
  local P=$1 W=/root/dumpwork/$1
  ( cd $NEW; common_env; export KR_EXTRA_PATH=$NEW/build/mex_kbonus OCTAVE_PATH=$NEW/tests/octave/kbonus_shims
    export KIC=$P FORCE=1 OUT=/root/dumpout WORK_ROOT=/root/dumpwork KR_DOWNLOAD_HOOK=$NEW/scripts/kbonus_download.sh
    source scripts/star_common.sh; download
    python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$P" > /dev/null 2>&1 || exit 0
    octave-cli -q --eval "addpath('$NEW/tests/octave/pilot'); stitch_dump('$W/table.txt', $P, '$W/dump');" > /dev/null 2>&1
    [ -f "$W/dump/meta.txt" ] && mv "$W/dump" /root/dumps/$P; rm -rf "$W" ) > /dev/null 2>&1
}
export -f dump1 common_env; export NEW
xargs -P "$NJ" -I{} bash -c 'dump1 "$1"' _ {} < /root/eq_list.txt
echo "dumps: $(ls /root/dumps | wc -l)"
fold_set() {   # fold_set NAME BINARY [K=V ...]: every dump, one at a time, GPU to itself
  local name=$1 bin=$2; shift 2; mkdir -p $EQ/E/$name/stars $EQ/E/$name/dump $EQ/E/$name/err
  ( export KR_GPU_LOCK_DIR=none KR_MAX_PERIOD=30 KR_PASSES=2 OMP_NUM_THREADS=1 KR_DUMP=$EQ/E/$name/dump; for kv in "$@"; do export "$kv"; done
    t=$(date +%s.%N)
    for d in ${DUMPS:-/root/dumps/*}; do timeout 600 $bin $d > $EQ/E/$name/stars/$(basename $d).txt 2> $EQ/E/$name/err/$(basename $d).txt; done
    echo "$name: $(echo "$(date +%s.%N) - $t" | bc) s wall; float32 fallbacks (stderr lines): $(cat $EQ/E/$name/err/*.txt | grep -c 'unsupported by the screen')" )
}
fold_set base_lowp10 $OLD/build/kr_search KR_MIN_PERIOD=0.10 KR_MAX_PERIOD=0.4 KR_DUTY_MAX=0.5 KR_DURATIONS=0.5,0.75,1.0
fold_set new_lowp10 $NEW/build/kr_search KR_MIN_PERIOD=0.10 KR_MAX_PERIOD=0.4 KR_DUTY_MAX=0.5 KR_DURATIONS=0.5,0.75,1.0
fold_set base_lowp06 $OLD/build/kr_search KR_MIN_PERIOD=0.06 KR_MAX_PERIOD=0.2 KR_DUTY_MAX=0.5 KR_DURATIONS=0.5,0.75,1.0
fold_set new_lowp06 $NEW/build/kr_search KR_MIN_PERIOD=0.06 KR_MAX_PERIOD=0.2 KR_DUTY_MAX=0.5 KR_DURATIONS=0.5,0.75,1.0
for s in lowp10 lowp06; do
  nfb=$(cat $EQ/E/new_$s/err/*.txt | grep -c 'unsupported by the screen'); echo "fallback calls taken in new_$s: $nfb (base_$s: $(cat $EQ/E/base_$s/err/*.txt | grep -c 'unsupported by the screen'))"
  [ "$nfb" -gt 0 ] || echo "FALLBACK NOT EXERCISED in $s"
  python3 tools/perf/compare_results.py $EQ/E/base_$s/stars $EQ/E/new_$s/stars "fold only, $s (float32 GPU fallback)" --dump $EQ/E/base_$s/dump $EQ/E/new_$s/dump
done
for s in lowp10 lowp06; do head -c 400 $EQ/E/new_$s/err/$(ls $EQ/E/new_$s/err | head -1); head -3 $EQ/E/new_$s/stars/$(ls $EQ/E/new_$s/stars | head -1); done
tar czf /root/eq_results.tgz -C /root eq/E runD.log 2>/dev/null; ls -la /root/eq_results.tgz
echo "== bench done $(date -u +%T)"
