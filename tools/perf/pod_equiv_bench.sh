#!/bin/bash
# Equivalence and timing of branch perf-opt against the code it started from, on one GPU pod (run by hand for
# the perf-opt review; not part of any production run). Same sources through:
#   A  baseline code, plain run                     -> /root/eq/A
#   B  baseline code, KR_INVERT=1 (own download)    -> /root/eq/B
#   C  baseline code, KR_SCRAMBLE=1 (own download)  -> /root/eq/C
#   F  baseline code, KR_INJECT_RANDOM=1 (random injection, periods 1-15 d; own download)  -> /root/eq/F
#   D  this branch, scripts/pilot_pod_run.sh with KB_VARIANTS_FILE (main, flip, scr, inj; one download per source)
#      -> /root/out, /root/out/variants/{flip,scr,inj}
#   E  GPU fold only, on saved stitch dumps, one at a time: baseline binary, this branch with
#      KR_SCREEN_GAPSKIP=0 and =1, the same with four more trial durations (18, 21, 24, 30 h), and two short-period
#      sets: min period 0.40 d (about 3,700 events per phase on a 4-year star: the GPU kernels at their event limit) and
#      0.25 d (more than 4,096 events per phase: the screen hands the whole call to the exact float32 GPU fold,
#      kfg_fold_periods; the "unsupported by the screen" stderr lines are counted and the run says so loudly when the
#      fallback never happened)
# and compares every result line except timings (tools/perf/compare_results.py), AND the KR_DUMP files
# (--dump): per-period float32 MES / min MES / lag hashes and %.9g extrema of every run, which is what "bit-identical"
# means here; the printed lines have 4 decimals and only each fold's extrema and cannot show it.
# The baseline tree is built with this branch's tools/kr_search.cu (same file as the base's apart from the KR_DUMP
# option; the fold kernels, the thing under test, are the base's own) so that it can write dumps too.
# Usage: pod_equiv_bench.sh LIST BASE_REF   (LIST: KBonus ids, in the repo; this checkout = the new code)
set -u -o pipefail
LIST=$1; BASE=${2:-origin/nasa-gpu}; NEW=/root/kepler; OLD=/root/base; EQ=/root/eq
cd $NEW || exit 1
export KB_LIST=${KB_LIST:-data/lists/kbonus_full.txt}
cat > /root/variants.txt <<V
main KR_DUMP=/root/eq/dumpD/main
flip KR_INVERT=1 KR_DUMP=/root/eq/dumpD/flip
scr KR_SCRAMBLE=1 KR_DUMP=/root/eq/dumpD/scr
inj KR_INJECT_RANDOM=1 KR_INJ_PMIN=1 KR_INJ_PMAX=15 KR_DUMP=/root/eq/dumpD/inj
V
mkdir -p /root/eq/dumpD/{main,flip,scr,inj}
printf '%s\n' "KB_LIST=$KB_LIST" KR_GPU_SLOTS=2 KB_FLUX=flat KB_MIN_PSFFRAC=0.5 KB_MIN_QUARTERS=2 KB_CACHE=none KB_VET=0 \
  KB_VARIANTS_FILE=/root/variants.txt > pod.env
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
runold() {   # runold OUTDIR [K=V ...]: the baseline's star script, as pilot_pod_run.sh runs it
  local o=$1; shift
  ( cd $OLD; common_env; export KR_EXTRA_PATH=$OLD/build/mex_kbonus OCTAVE_PATH=$OLD/tests/octave/kbonus_shims KB_LIST=$NEW/$KB_LIST
    for kv in "$@"; do export "$kv"; done; export O=$o; mkdir -p $o
    case " $* " in *" KR_DUMP="*) mkdir -p "$(printf '%s\n' "$@" | sed -n 's/^KR_DUMP=//p')";; esac
    t=$(date +%s); xargs -P "$NJ" -I{} bash -c 'timeout -k 60 3600 bash scripts/kbonus_star.sh "$1" "$O"' _ {} < /root/eq_list.txt
    echo "$o: $(( $(date +%s) - t )) s wall, $(ls $o/stars | wc -l) results" )
}
echo "== A/B/C: baseline code, $NJ parallel $(date -u +%T)"
runold $EQ/A KR_DUMP=$EQ/dumpA
runold $EQ/B KR_INVERT=1 KR_DUMP=$EQ/dumpB
runold $EQ/C KR_SCRAMBLE=1 KR_DUMP=$EQ/dumpC
runold $EQ/F KR_INJECT_RANDOM=1 KR_INJ_PMIN=1 KR_INJ_PMAX=15 KR_DUMP=$EQ/dumpF
echo "== D timing: wall of the star loop"; grep -E '^(start|end|vetting|xargs exit)' /root/runD.log | head -5
python3 tools/perf/compare_results.py $EQ/A/stars /root/out/stars "plain (A vs D main)" --dump $EQ/dumpA $EQ/dumpD/main
python3 tools/perf/compare_results.py $EQ/B/stars /root/out/variants/flip/stars "flipped (B vs D flip)" --dump $EQ/dumpB $EQ/dumpD/flip
python3 tools/perf/compare_results.py $EQ/C/stars /root/out/variants/scr/stars "scrambled (C vs D scr)" --dump $EQ/dumpC $EQ/dumpD/scr
python3 tools/perf/compare_results.py $EQ/F/stars /root/out/variants/inj/stars "injected (F vs D inj)" --dump $EQ/dumpF $EQ/dumpD/inj
echo "injmes lines (F, D inj): $(cat $EQ/F/stars/*.txt | grep -c '^injmes') $(cat /root/out/variants/inj/stars/*.txt | grep -c '^injmes')"
python3 tools/perf/stage_times.py A=$EQ/A/stars B=$EQ/B/stars C=$EQ/C/stars F=$EQ/F/stars Dmain=/root/out/stars Dflip=/root/out/variants/flip/stars Dscr=/root/out/variants/scr/stars Dinj=/root/out/variants/inj/stars
echo "== E: stitch dumps for the GPU-only timing $(date -u +%T)"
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
EXT="1.5,2,2.5,3,3.5,4.5,5,6,7.5,9,10.5,12,12.5,15,18,21,24,30"
fold_set() {   # fold_set NAME BINARY [K=V ...]: every dump, one at a time, GPU to itself
  local name=$1 bin=$2; shift 2; mkdir -p $EQ/E/$name/stars $EQ/E/$name/dump $EQ/E/$name/err
  ( export KR_GPU_LOCK_DIR=none KR_MAX_PERIOD=30 KR_PASSES=2 OMP_NUM_THREADS=1 KR_DUMP=$EQ/E/$name/dump; for kv in "$@"; do export "$kv"; done
    t=$(date +%s.%N)
    for d in ${DUMPS:-/root/dumps/*}; do $bin $d > $EQ/E/$name/stars/$(basename $d).txt 2> $EQ/E/$name/err/$(basename $d).txt; done
    echo "$name: $(echo "$(date +%s.%N) - $t" | bc) s wall; float32 fallbacks (stderr lines): $(cat $EQ/E/$name/err/*.txt | grep -c 'unsupported by the screen')" )
}
fold_set base $OLD/build/kr_search
fold_set new_gs0 $NEW/build/kr_search KR_SCREEN_GAPSKIP=0
fold_set new_gs1 $NEW/build/kr_search KR_SCREEN_GAPSKIP=1
fold_set base_ext $OLD/build/kr_search KR_DURATIONS=$EXT
fold_set new_ext $NEW/build/kr_search KR_DURATIONS=$EXT
fold_set new_gs1_rep $NEW/build/kr_search KR_SCREEN_GAPSKIP=1
# short periods: the >4096-events-per-phase fallback (exact float32 GPU fold instead of the screen) and its neighbourhood. One run of each on
# the first 12 dumps (the exact fold is slower than the screen); stderr says whether the fallback was taken.
DUMPS=$(ls -d /root/dumps/* | head -12)
fold_set base_lowp40 $OLD/build/kr_search KR_MIN_PERIOD=0.40 KR_MAX_PERIOD=2
fold_set new_lowp40 $NEW/build/kr_search KR_MIN_PERIOD=0.40 KR_MAX_PERIOD=2
fold_set base_lowp25 $OLD/build/kr_search KR_MIN_PERIOD=0.25 KR_MAX_PERIOD=1
fold_set new_lowp25 $NEW/build/kr_search KR_MIN_PERIOD=0.25 KR_MAX_PERIOD=1
unset DUMPS
nfb=$(cat $EQ/E/new_lowp25/err/*.txt | grep -c 'unsupported by the screen'); echo "fallback calls taken in new_lowp25: $nfb"
[ "$nfb" -gt 0 ] || echo "FALLBACK NOT EXERCISED: the 0.25 d set needs a longer-baseline star or a smaller KR_MIN_PERIOD (events per phase = span / period must exceed 4096)"
python3 tools/perf/compare_results.py $EQ/E/base_lowp40/stars $EQ/E/new_lowp40/stars "fold only, min period 0.40 d (GPU, near the event limit)" --dump $EQ/E/base_lowp40/dump $EQ/E/new_lowp40/dump
python3 tools/perf/compare_results.py $EQ/E/base_lowp25/stars $EQ/E/new_lowp25/stars "fold only, min period 0.25 d (float32 GPU fallback)" --dump $EQ/E/base_lowp25/dump $EQ/E/new_lowp25/dump
python3 tools/perf/compare_results.py $EQ/E/base/stars $EQ/E/new_gs1/stars "fold only, 14 durations (base vs gap skipping)" --dump $EQ/E/base/dump $EQ/E/new_gs1/dump
python3 tools/perf/compare_results.py $EQ/E/new_gs0/stars $EQ/E/new_gs1/stars "fold only (new, gap skipping off vs on)" --dump $EQ/E/new_gs0/dump $EQ/E/new_gs1/dump
python3 tools/perf/compare_results.py $EQ/E/base_ext/stars $EQ/E/new_ext/stars "fold only, 18 durations (base vs gap skipping)" --dump $EQ/E/base_ext/dump $EQ/E/new_ext/dump
python3 tools/perf/fold_times.py $EQ/E/base/stars $EQ/E/new_gs0/stars $EQ/E/new_gs1/stars $EQ/E/new_gs1_rep/stars $EQ/E/base_ext/stars $EQ/E/new_ext/stars
# zero-weight share of the fold inputs (what gap skipping can use), per source
( export KR_GPU_LOCK_DIR=none KR_NO_FOLD=1 KR_MAX_PERIOD=30; for d in /root/dumps/*; do KR_DUMP_FOLD=/root/fd/$(basename $d) $NEW/build/kr_search $d > /dev/null 2>&1; done )
python3 tools/perf/zero_share.py /root/fd
nvidia-smi --query-gpu=name,memory.total,memory.used --format=csv,noheader
tar czf /root/eq_results.tgz -C /root eq/A/stars eq/B/stars eq/C/stars eq/F/stars eq/dumpA eq/dumpB eq/dumpC eq/dumpF eq/dumpD eq/E out/stars out/variants runD.log 2>/dev/null; ls -la /root/eq_results.tgz
echo "== bench done $(date -u +%T)"
