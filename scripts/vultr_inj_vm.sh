#!/bin/bash
# VM side of scripts/vultr_inj.sh: on a fresh Vultr VM (Ubuntu 24.04, root), GPU (A16) or CPU (vx1-c), set up exactly
# what the injfa runners / the combined pass use (Octave + NASA code + mex builds + bit-exact unit gate; kr_search built
# for the GPU with nvcc, or for the CPU with -DFOLD_CPU as in .github/workflows/injfa.yml), then run
# scripts/injfa_one.sh (FULL search, real pass, 14 DR25 durations + vetter v2.6.5 --siblings) for each injection id of
# /root/kepler/ids.txt (lines of data/injfa/list.txt), NJOBS at a time; no injection starts after STOP_NEW.
# Results: /root/out/injfa/<id>/results.jsonl (+ s/<id> diagnostics of failures), marker /root/out/stars/<id>.txt.
# Markers: /root/kr_phase (setup|driver|cuda|build|run|done ...), /root/searching once the gate passed.
# Each injection's timeout = min(STAR_TIMEOUT, WRAP - now); none starts with less than MIN_LEFT seconds before WRAP
# (GPU 900, CPU 4000: a CPU full search takes ~1,700-3,800 s on the runners), so every result is in before the wrap-up.
# Usage: vultr_inj_vm.sh STOP_NEW_EPOCH WRAP_EPOCH
set -uo pipefail
STOP_NEW=${1:?stop time}; WRAP=${2:?wrap-up time}
phase() { echo "$*" > /root/kr_phase; echo "== $(date -u +%T) $*"; }
trap 'rc=$?; case "$(cat /root/kr_phase 2>/dev/null)" in done*) ;; *) echo "done exit-$rc" > /root/kr_phase;; esac' EXIT
export DEBIAN_FRONTEND=noninteractive
phase setup
cd /root/kepler && tar xzf /root/src.tgz || { phase "done untar-failed"; exit 1; }
[ -f pod.env ] && { set -a; source pod.env; set +a; }
timeout 600 cloud-init status --wait > /dev/null 2>&1 || true
systemctl stop unattended-upgrades apt-daily.service apt-daily-upgrade.service 2>/dev/null || true
for i in $(seq 1 60); do fuser /var/lib/dpkg/lock-frontend /var/lib/apt/lists/lock > /dev/null 2>&1 || break; sleep 5; done
for a in 1 2 3 4; do apt-get update -q > /root/apt.log 2>&1 && break; sleep $((15 * a)); done
for a in 1 2; do
  apt-get install -y -q --no-install-recommends build-essential pciutils wget git curl bc time ca-certificates util-linux \
    octave octave-dev octave-statistics octave-signal python3-astropy python3-numpy python3-scipy python3-pandas python3-matplotlib \
    libfftw3-dev liblapack-dev libblas-dev libopenblas0-pthread >> /root/apt.log 2>&1 && break
  [ $a = 2 ] && { phase "done apt-failed"; tail -5 /root/apt.log; exit 1; }
  sleep 30; apt-get update -q >> /root/apt.log 2>&1
done
GPU=0; lspci | grep -qi nvidia && GPU=1
if [ "$GPU" = 1 ]; then
  if ! nvidia-smi > /dev/null 2>&1; then
    phase driver
    apt-get install -y -q nvidia-driver-570-server nvidia-utils-570-server >> /root/apt.log 2>&1 \
      || { phase "done driver-install-failed"; exit 1; }
    modprobe nvidia 2>> /root/apt.log || true
    nvidia-smi > /dev/null 2>&1 || { phase "done driver-not-loaded"; exit 1; }
  fi
  phase cuda
  if ! command -v nvcc > /dev/null && [ ! -x /usr/local/cuda/bin/nvcc ]; then
    wget -q https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2404/x86_64/cuda-keyring_1.1-1_all.deb -O /root/ck.deb \
      && dpkg -i /root/ck.deb >> /root/apt.log 2>&1 && apt-get update -q >> /root/apt.log 2>&1 \
      && apt-get install -y -q --no-install-recommends cuda-nvcc-12-6 cuda-cudart-dev-12-6 >> /root/apt.log 2>&1 \
      || { phase "done cuda-install-failed"; exit 1; }
    [ -e /usr/local/cuda ] || ln -s /usr/local/cuda-12.6 /usr/local/cuda
  fi
  export PATH=/usr/local/cuda/bin:$PATH LD_LIBRARY_PATH=/usr/local/cuda/lib64:${LD_LIBRARY_PATH:-}
fi
phase build
{
  echo "GPU=$GPU nproc $(nproc)"; [ "$GPU" = 1 ] && nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
  octave-cli --version | head -1
  scripts/get_nasa_code.sh > /dev/null || { echo "NASA code fetch failed"; exit 1; }
  FO="third_party/kepler-pipeline/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m"
  grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$FO" || sed -i '0,/    noiseEstimationByQuarterEnabled)/s//    noiseEstimationByQuarterEnabled, fittedTrend)/' "$FO"
  make mex gapfill-mex prefold-shims kbonus-mex build/whiten.o > /root/build.log 2>&1 || { echo "build failed"; tail -20 /root/build.log; exit 1; }
  gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o || { echo "kfold build failed"; exit 1; }
  if [ "$GPU" = 1 ]; then   # as scripts/pilot_pod_run.sh (combined pass on Vast / the Vultr chain)
    nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 \
      || { echo "kr_search build failed"; exit 1; }
    nvcc -O2 -arch=native tools/cuda_smoke.cu -o build/cuda_smoke && ./build/cuda_smoke || { echo "CUDA does not work here"; exit 3; }
    nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/fold_gpu_check.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o -o build/fold_gpu_check -lgomp \
      && OMP_NUM_THREADS=4 ./build/fold_gpu_check || { echo "GPU fold differs from the CPU reference here"; exit 3; }
  else                      # as .github/workflows/injfa.yml (free runners)
    g++ -O3 -march=native -std=c++17 -fopenmp -DFOLD_CPU -x c++ tools/kr_search.cu -x none build/kfold.o build/whiten.o -o build/kr_search -lfftw3 -lm \
      || { echo "kr_search (CPU) build failed"; exit 1; }
  fi
  # gate: the C port must match the m-files bit for bit on this machine's BLAS / FFTW
  OMP_NUM_THREADS=1 timeout 900 octave-cli -q --eval "addpath('tests/octave/gapfill'); exit(test_gapfill_units('all') > 0);" > /root/unit.log 2>&1
  urc=$?; echo "unit check exit $urc"; [ "$urc" = 0 ] || { echo "unit check failed: not searching"; exit 2; }
  python3 -c 'import scipy, matplotlib, astropy, pandas, numpy' || { echo "vet deps missing"; exit 1; }
  mkdir -p /root/st
  for i in 1 2 3 4 5; do
    python3 -c "import sys; sys.path.insert(0, 'vet/tools/analysis'); import stellar_density as sd; print(sd.fetch_dr25_stellar('/root/st/dr25_stellar.csv'))" > /dev/null 2>&1 && break
    sleep $((i * 20))
  done
  test -s /root/st/dr25_stellar.csv && echo "DR25 stellar table ok" || echo "WARNING: DR25 stellar table unavailable (density check off)"
} > /root/run.log 2>&1
brc=$?
[ "$brc" = 0 ] || { phase "done build-or-gate-failed-$brc"; exit "$brc"; }
phase run
touch /root/searching
NG=0; [ "$GPU" = 1 ] && NG=$(nvidia-smi -L | grep -c '^GPU')
NJOBS=${NJOBS:-$( [ "$GPU" = 1 ] && echo $(( $(nproc) > 2 ? $(nproc) - 1 : 1 )) || nproc )}
export R0=/root/out/injfa VETDIR=$PWD/vet TCE=$PWD/databr/data/dr25_tce.csv KOI=$PWD/databr/data/dr25_koi.csv VET_STELLAR=/root/st/dr25_stellar.csv
export KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=c OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export SEARCH_TIMEOUT=${SEARCH_TIMEOUT:-7200} OCT_TIMEOUT=${OCT_TIMEOUT:-2400} STAR_TIMEOUT=${STAR_TIMEOUT:-9000} STOP_NEW WRAP
export MIN_LEFT=${MIN_LEFT:-$( [ "$GPU" = 1 ] && echo 900 || echo 4000 )}
[ "$GPU" = 1 ] && export KR_NGPUS=$NG KR_GPU_LOCK_DIR=/root/gpulock KR_GPU_SLOTS=${KR_GPU_SLOTS:-1} && mkdir -p /root/gpulock
mkdir -p /root/out/stars "$R0"
one() {   # one injection id: its list line -> scripts/injfa_one.sh with its own results dir (no shared appends)
  local id=$1 l left to
  left=$(( WRAP - $(date +%s) ))
  [ "$(date +%s)" -lt "$STOP_NEW" ] && [ "$left" -ge "$MIN_LEFT" ] || return 0   # not started: no marker, next stage
  to=$STAR_TIMEOUT; [ "$left" -lt "$to" ] && to=$left
  l=$(awk -v i="$id" '$1 == i && NF >= 10' data/injfa/list.txt | head -1); [ -n "$l" ] || return 0
  mkdir -p "$R0/$id"
  R=$R0/$id timeout -k 30 "$to" bash scripts/injfa_one.sh $l > /dev/null 2>> "$R0/$id/one.err"
  echo "status $id done rc $? $(wc -l < "$R0/$id/results.jsonl" 2>/dev/null || echo 0)" > /root/out/stars/.$id && mv /root/out/stars/.$id /root/out/stars/$id.txt
}
export -f one
echo "run: $(wc -l < ids.txt) ids, NJOBS $NJOBS, GPUs $NG, stop new at $(date -u -d "@$STOP_NEW" +%T)Z, wrap $(date -u -d "@$WRAP" +%T)Z, min left $MIN_LEFT s" >> /root/run.log
xargs -P "$NJOBS" -I{} bash -c 'one "$1"' _ {} < ids.txt
echo "end $(date -u): $(ls /root/out/stars | wc -l) injections ended" >> /root/run.log
phase "done exit-0"
