#!/bin/bash
# Runs on a rented GPU pod (started by .github/workflows/runpod-pilot.yml): sets up Octave + NASA's
# code + our mex/CUDA tools, checks the C port against the m-files on this machine (a failed check
# stops the run), then searches every star of the list, one star per CPU of the pod's real allowance
# (cgroup quota).
# Usage: pilot_pod_run.sh STARLIST MODE(c|check|m) [PIPELINE v1|v2|nasa|kbonus] [STOP_NEW] [VCPU]
#   v1: scripts/pilot_star.sh (NASA's Octave code up to the fold inputs, then tools/fold_star.cu)
#   v2: scripts/search_star.sh (Octave through stitching, then tools/kr_search.cu)
#   combined: scripts/combined_star.sh (one download; real + inverted search, 14 + 18 durations; docs/combined_pass.md)
#   STOP_NEW: no star is started after this time (seconds since 1970; 0 = no limit), so that results
#   can be collected before the pod's stopAt. Stars not started get no result file: the collector
#   lists them as missing (the retry list).
# Markers: /root/started at once; /root/done plus /root/exit_status whenever this script ends, with
# success or not (the pod's main process then releases the pod after a grace period).
# Results: one file per star, /root/out/stars/KIC.txt, written whole (rename), first line
# "status KIC ok|fail|fallback ...". scripts/pod_batch.sh packs them for the collector.
[ "${3:-}" = tess ] && exec bash /root/kepler/scripts/tess/tess_pod_run.sh "$@"   # TESS FFI search (scripts/tess/tess_pod_run.sh)
set -o pipefail
trap 'rc=$?; echo "$rc" > /root/exit_status; echo "exit $rc $(date -u)"; touch /root/done' EXIT
touch /root/started
cd /root/kepler || exit 1
LIST=$1; MODE=${2:-c}; PIPE=${3:-v1}; STOP_NEW=${4:-0}; VCPU=${5:-0}; OUT=/root/out
# pod.env (from POD_ENV in pilot.conf, added by scripts/launch.sh): extra settings, e.g. KR_PASSES
[ -f pod.env ] && { set -a; source pod.env; set +a; echo "pod.env sets: $(cut -d= -f1 pod.env | tr '\n' ' ')"; }
mkdir -p "$OUT/fail" "$OUT/stars" "$OUT/tmp"
export DEBIAN_FRONTEND=noninteractive
echo "start $(date -u); stop starting new stars at $( [ "$STOP_NEW" -gt 0 ] && date -u -d "@$STOP_NEW" || echo never)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
# apt: a mirror mid-sync ("File has unexpected size") made apt-get update fail and killed a whole machine (kbprof,
# 2026-12-16). Retry update; then try the install whatever update said (a partial index is usually enough), and fail
# only if the install itself fails twice.
for a in 1 2 3 4; do apt-get update -q >/tmp/apt_update.log 2>&1 && break; echo "apt-get update attempt $a failed: $(grep -m1 '^E:' /tmp/apt_update.log)"; sleep $((20 * a)); done
for a in 1 2; do
  apt-get install -y -q --no-install-recommends build-essential git curl bc time \
    ca-certificates util-linux octave octave-dev octave-statistics octave-signal python3-astropy python3-numpy \
    libfftw3-dev libopenblas0-pthread >/tmp/apt_install.log 2>&1 && break
  [ $a = 2 ] && { echo "apt failed"; tail -5 /tmp/apt_install.log; exit 1; }
  echo "apt install attempt $a failed; retrying after update"; sleep 30; apt-get update -q >/dev/null 2>&1
done
octave-cli --version | head -1
update-alternatives --display libblas.so.3-x86_64-linux-gnu 2>/dev/null | grep 'link currently'
scripts/get_nasa_code.sh >/dev/null || { echo "NASA code fetch failed"; exit 1; }
FO="third_party/kepler-pipeline/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m"
grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$FO" || sed -i '0,/    noiseEstimationByQuarterEnabled)/s//    noiseEstimationByQuarterEnabled, fittedTrend)/' "$FO"
make mex gapfill-mex prefold-shims build/whiten.o > /root/build.log 2>&1 || { echo "build failed"; tail -20 /root/build.log; exit 1; }
ls build/mex build/mex_fast build/mex_gapfill
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o || { echo "kfold build failed"; exit 1; }
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/fold_star.cu src/kfold_cuda.cu build/kfold.o -o build/fold_star -lgomp \
  || { echo "fold_star build failed"; exit 1; }
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 \
  || { echo "kr_search build failed"; exit 1; }
nvcc -O2 -arch=native tools/cuda_smoke.cu -o build/cuda_smoke && ./build/cuda_smoke || { echo "CUDA does not work on this pod"; exit 3; }
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/fold_gpu_check.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o -o build/fold_gpu_check -lgomp \
  && OMP_NUM_THREADS=4 ./build/fold_gpu_check || { echo "GPU fold differs from the CPU reference on this pod"; exit 3; }
if [ "$PIPE" = nasa ]; then   # NASA's full TPS with the GPU fold and the fast shims (scripts/nasa_star.sh)
  make mex-gpu >> /root/build.log 2>&1 || { echo "mex-gpu build failed"; tail -20 /root/build.log; exit 1; }
  ln -sfn "$PWD/third_party/kepler-pipeline/source-code/matlab/common/mfiles/wavelet/@waveletClass/private" \
    tests/octave/fast_shims/@waveletClass/private
  ls build/mex_gpu
fi
# gate: the C port must match the m-files bit for bit on this machine's BLAS / FFTW
OMP_NUM_THREADS=1 timeout 900 octave-cli -q --eval "addpath('tests/octave/gapfill'); exit(test_gapfill_units('all') > 0);" > /root/unit.log 2>&1
urc=$?
grep -v "^warning\|shadows\|^    \|^$" /root/unit.log | tail -15
echo "unit check exit $urc"
[ "$urc" = 0 ] || { echo "unit check failed: not searching"; exit 2; }
touch /root/searching   # launcher (scripts/launch.sh): setup, CUDA and the bit-exact gate passed on this pod
# one star per CPU the pod may really use: the cgroup quota (v2 cpu.max, else v1 cfs quota), else RunPod's
# RUNPOD_CPU_COUNT, else the pod's vCPU count, else nproc. RunPod pods are cgroup v1 and launch.sh passed VCPU=0,
# so a 32-vCPU pod fell through to nproc = the host's 256 and ran 256 stars at once (load 64; main06, 2026-12-16).
Q=$(awk '{ if ($1 == "max") print 0; else print int($1 / $2) }' /sys/fs/cgroup/cpu.max 2>/dev/null)
if ! [ "${Q:-0}" -ge 1 ] 2>/dev/null; then
  cq=$(cat /sys/fs/cgroup/cpu/cpu.cfs_quota_us /sys/fs/cgroup/cpu,cpuacct/cpu.cfs_quota_us 2>/dev/null | head -1)
  cp=$(cat /sys/fs/cgroup/cpu/cpu.cfs_period_us /sys/fs/cgroup/cpu,cpuacct/cpu.cfs_period_us 2>/dev/null | head -1)
  Q=0; [ "${cq:-0}" -gt 0 ] 2>/dev/null && [ "${cp:-0}" -gt 0 ] 2>/dev/null && Q=$((cq / cp))
fi
[ "${Q:-0}" -ge 1 ] 2>/dev/null || { [ "${RUNPOD_CPU_COUNT:-0}" -ge 1 ] 2>/dev/null && Q=$RUNPOD_CPU_COUNT; }
[ "${Q:-0}" -ge 1 ] 2>/dev/null || Q=$(OMP_NUM_THREADS= nproc)
[ "$VCPU" -ge 1 ] 2>/dev/null && [ "$VCPU" -lt "$Q" ] && Q=$VCPU
# pipeline nasa: Octave runs NASA's whole search per star; keep ~2 GB of RAM per star
if [ "$PIPE" = nasa ]; then M=$(awk '/MemAvailable/ { print int($2 / 2097152) }' /proc/meminfo); [ "$M" -ge 1 ] && [ "$M" -lt "$Q" ] && Q=$M; fi
NJOBS=${NJOBS:-$Q}
# canonical decimal KICs, each once
grep -E '^[0-9]+$' "$LIST" | sed -E 's/^0+([0-9])/\1/' | awk '!seen[$0]++' > /root/stars_canon.txt
echo "CPU allowance $Q (cgroup $(cat /sys/fs/cgroup/cpu.max 2>/dev/null), pod vCPU $VCPU, nproc $(nproc)) -> $NJOBS parallel stars; $(wc -l < /root/stars_canon.txt) stars; mode $MODE; pipeline $PIPE"
free -g | head -2
export KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=$MODE OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# at most KR_GPU_SLOTS searches fold on the GPU at a time (the rest wait, without a CUDA context); 1:
# two folds at once ran 3.8x slower each on an A4000 (its 4 MB L2 holds one star's arrays, not two)
# KR_GPU_SLOTS_AB=1,2 (combined pass A/B trial): on RTX 3090/4090/5090-class GPUs (big L2) each machine takes slots 1 or 2 by
# the parity of its hostname checksum (roughly half and half); every other GPU keeps 1. The choice is printed.
if [ -n "${KR_GPU_SLOTS_AB:-}" ]; then
  gname=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1)
  if echo "$gname" | grep -Eq '3090|4090|5090'; then
    par=$(( $(hostname | cksum | cut -d' ' -f1) % 2 )); KR_GPU_SLOTS=$(echo "$KR_GPU_SLOTS_AB" | cut -d, -f$((par + 1)))
  else KR_GPU_SLOTS=1; fi
  echo "KR_GPU_SLOTS A/B: gpu '$gname' -> KR_GPU_SLOTS=$KR_GPU_SLOTS"
fi
export KR_GPU_LOCK_DIR=/root/gpulock KR_GPU_SLOTS=${KR_GPU_SLOTS:-1}; mkdir -p "$KR_GPU_LOCK_DIR"
export STAR=scripts/pilot_star.sh OUT STOP_NEW STAR_TIMEOUT=${STAR_TIMEOUT:-3600}
[ "$PIPE" = v2 ] && STAR=scripts/search_star.sh
if [ "$PIPE" = combined ]; then   # combined pass (docs/combined_pass.md): one download, real + inverted, 14 + 18 durations
  STAR=scripts/combined_star.sh
  # speed shims for the stitch (no-op pause, C piecewise_robustfit): same numbers (docs/combined_pass.md, background_stars.md 5b)
  make kbonus-mex >> /root/build.log 2>&1 || { echo "kbonus-mex build failed"; tail -20 /root/build.log; exit 1; }
  export KR_NGPUS=${KR_NGPUS:-$(nvidia-smi -L 2>/dev/null | grep -c '^GPU')}
  echo "combined pass: passes ${CMB_PASSES:-real flip}, extra durations ${CMB_EXTRA_DURATIONS-18,21,24,30}, GPUs $KR_NGPUS"
fi
if [ "$PIPE" = kbonus ] || [ "$PIPE" = bigrun ]; then   # KBonus background sources (docs/background_stars.md); list = pids
  STAR=scripts/kbonus_star.sh
  # bigrun (docs/bigrun_plan.md): one download per source, every pass + CPU add-ons (scripts/bigrun_star.sh)
  [ "$PIPE" = bigrun ] && { STAR=scripts/bigrun_star.sh; export BR_CACHE=${BR_CACHE:-/root/brcache}; mkdir -p "$BR_CACHE"; }
  # vet_periodic.py (KB_VET) needs scipy + matplotlib + pandas; kbs2 lost its on-machine vetting without them
  apt-get install -y -q --no-install-recommends python3-scipy python3-matplotlib python3-pandas >/dev/null 2>&1 || { echo "apt (vet deps) failed"; exit 1; }
  python3 -c 'import scipy, matplotlib, astropy, pandas' || { echo "vet deps missing"; exit 1; }
  make kbonus-mex >> /root/build.log 2>&1 || { echo "kbonus-mex build failed"; tail -20 /root/build.log; exit 1; }
  export KR_EXTRA_PATH=$PWD/build/mex_kbonus OCTAVE_PATH=$PWD/tests/octave/kbonus_shims   # speed only: same numbers
  export KR_TABLE_BIN=${KR_TABLE_BIN:-1}   # speed only: binary copy of the parsed table (tools/export_tps.py), same doubles
  export KR_NGPUS=${KR_NGPUS:-$(nvidia-smi -L 2>/dev/null | grep -c '^GPU')}   # multi-GPU machines: folds spread over all
  echo "GPUs: $KR_NGPUS (KR_GPU_SLOTS=$KR_GPU_SLOTS each)"
  KB_VET_AFTER=${KB_VET:-0}   # after the stars: vet on this machine's CPUs (below)
  if [ -n "${KB_VARIANTS_FILE:-}" ]; then
    [ -s "$KB_VARIANTS_FILE" ] || { echo "KB_VARIANTS_FILE=$KB_VARIANTS_FILE: missing or empty"; exit 1; }
    export KB_VARIANTS_FILE KB_SHARE=${KB_SHARE:-/root/kbshare}; mkdir -p "$KB_SHARE"
    echo "runs per source (one download each): $(grep -vE '^(#|$)' "$KB_VARIANTS_FILE" | awk '{ print $1 }' | tr '\n' ' ')"
  fi
  if [ "${KB_PROFILE:-0}" = 1 ]; then (export KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=c OMP_NUM_THREADS=1; bash scripts/kbonus_profile.sh "${KB_PROFILE_PID:-$(grep -m1 -E "^[0-9]+$" "$LIST")}"); fi
fi
[ "$PIPE" = nasa ] && { STAR=scripts/nasa_star.sh; export KR_FAST_TPS=1 KR_GPU_FOLD=1 KR_MEX_LOG=1; }
one1() {   # one star, one run, under an outer deadline; a star that ends without a result file gets a failure record
  local o=${2:-$OUT}
  timeout -k 60 "$STAR_TIMEOUT" bash "$STAR" "$1" "$o"; local rc=$?
  [ "$rc" = 99 ] && return 99           # not started (past STOP_NEW): no file, so it is retried
  [ -f "$o/stars/$1.txt" ] || { mkdir -p "$o/tmp" "$o/stars"; echo "status $1 fail exit-$rc" > "$o/tmp/$1.txt" && mv "$o/tmp/$1.txt" "$o/stars/$1.txt"
                                rm -rf "${WORK_ROOT:-/root/work}/$1"; }
  return 0
}
# KB_VARIANTS_FILE (pipeline kbonus, perf): several runs of each source in one visit, sharing one download and one
# conversion of its KBonus file (scripts/kbonus_download.sh KB_SHARE). One line per run:
#   NAME [list=FILE] [K=V ...]
# NAME "main" writes to $OUT as a plain run does; any other NAME writes to $OUT/variants/NAME (same layout:
# stars/, fail/). K=V are that run's settings (e.g. KR_INVERT=1, KR_SCRAMBLE=1, KR_INJECT_RANDOM=1 ...; no spaces
# inside a value); list=FILE runs it only for the ids in FILE (one per line), e.g. injections on a quarter of
# the sources. Each run is exactly the command a separate machine run with those settings would execute; only
# the download step's input is shared. Lines starting with # are ignored. Unset: one plain run per source.
one() {
  if [ -z "${KB_VARIANTS_FILE:-}" ]; then one1 "$1"; return 0; fi
  local name rest kv o lst
  while read -r name rest <&3; do
    case "$name" in ''|'#'*) continue;; esac
    lst=""; local -a envs=()
    for kv in $rest; do case "$kv" in list=*) lst=${kv#list=};; *=*) envs+=("$kv");; esac; done
    [ -n "$lst" ] && ! grep -qxF "$1" "$lst" && continue
    o=$OUT; [ "$name" = main ] || o=$OUT/variants/$name
    ( for kv in "${envs[@]}"; do export "$kv"; done; one1 "$1" "$o" ) || break    # past STOP_NEW: later runs wait for the retry too
  done 3< "$KB_VARIANTS_FILE"
  rm -rf "${KB_SHARE:?}/$(printf '%09d' "$((10#$1))")".*
  return 0
}
export -f one one1
xargs -P "$NJOBS" -I{} bash -c 'one "$1"' _ {} < /root/stars_canon.txt
xrc=$?; echo "xargs exit $xrc"
echo "result files $(ls "$OUT/stars" | wc -l) of $(wc -l < /root/stars_canon.txt) stars"
if [ "$PIPE" = bigrun ] && [ "${KB_VET_AFTER:-0}" = 1 ]; then   # all passes vetted here, on the cached light curves
  echo "big-run post-processing start $(date -u)"
  VET_JOBS=$NJOBS BR_CACHE=$BR_CACHE bash tools/bigrun/postprocess.sh "$OUT" "${KB_LIST:-data/lists/kbonus_pilot.txt}" \
    "${BR_KNOWN:-data/known/all_known_signals.csv}" > "$OUT/post_driver.log" 2>&1 || { mkdir -p "$OUT/post"; echo failed > "$OUT/post/POST_FAILED"; }
  echo "big-run post-processing end $(date -u)"; tail -25 "$OUT/post_driver.log"
fi
if [ "$PIPE" = kbonus ] && [ "${KB_VET_AFTER:-0}" = 1 ]; then   # vet here: the CPUs are idle once the folds end
  echo "vetting start $(date -u)"
  mkdir -p "$OUT/vetres"
  # star results stay usable whatever happens here, so the pod still exits 0; a failed vet leaves vetres/VET_FAILED
  rm -f "$OUT/vetres/VET_FAILED"
  if python3 tools/kbonus/pilot_summary.py "${KB_LIST:-data/lists/kbonus_pilot.txt}" "$OUT" --out "$OUT/vetres/cands.csv" > "$OUT/vetres/summary.txt" 2>&1; then
    cat "$OUT/vetres/summary.txt"
    if VET_JOBS=$NJOBS KB_LIST=${KB_LIST:-data/lists/kbonus_pilot.txt} bash tools/kbonus/vet_pilot.sh "$OUT/vetres/cands.csv" "$OUT/vetres" \
         $([ "${KR_INVERT:-0}" = 1 ] && echo invert) > "$OUT/vetres/driver.log" 2>&1; then
      echo "vetting end $(date -u): $(grep -c ' PASS$' "$OUT/vetres/vet.log") pass of $(($(wc -l < "$OUT/vetres/tovet.csv") - 1)), $(wc -l < "$OUT/vetres/fetch_failed.txt") sources not fetched"
    else echo "vet_pilot failed" > "$OUT/vetres/VET_FAILED"; echo "vetting FAILED $(date -u)"; tail -20 "$OUT/vetres/driver.log"; fi
  else echo "pilot_summary failed" > "$OUT/vetres/VET_FAILED"; echo "vetting FAILED (summary) $(date -u)"; tail -20 "$OUT/vetres/summary.txt"; fi
fi
echo "end $(date -u)"
# a runner failure (xargs could not run the stars) is not a success; stars without a result file go to the
# collector's retry list either way
[ "$xrc" = 0 ] || exit 5
exit 0
