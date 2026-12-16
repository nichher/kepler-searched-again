#!/bin/bash
# On a rented GPU machine (scripts/vast_gpu_test.sh with TEST_SCRIPT=scripts/gpu_nasa_tps_test.sh):
# NASA's full TPS (unmodified m-files, Octave) with fold_periods on the GPU (src/mex/fold_periods_gpu.c),
# on a few stars with known DR25 TCEs, all stars at once (one Octave each, GPU shared through slot locks).
# Prints per-star time, each duration's result and the overall detection, then NASA's own CPU fold
# on one duration of Kepler-7 against the GPU drop-in (same periods, same inputs).
set -o pipefail
export DEBIAN_FRONTEND=noninteractive
STARS=${STARS:-"5780885 11904151 6541920 9002278 11442793 10666592"}
apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential git curl ca-certificates \
  octave octave-dev octave-statistics octave-signal python3-astropy python3-numpy libfftw3-dev liblapack-dev libblas-dev bc >/dev/null 2>&1
octave-cli --version | head -1; nvidia-smi --query-gpu=name --format=csv,noheader; nproc
scripts/get_nasa_code.sh >/dev/null 2>&1 || { echo "get_nasa_code failed"; exit 1; }
make mex >/dev/null 2>&1; make gapfill-mex >/dev/null 2>&1; make mex-gpu 2>&1 | grep -E "error|Error" ; ls build/mex_gpu | tr '\n' ' '; echo
export KR_FAST_TPS=1 KR_FAST_TPS_CHECK=${KR_FAST_TPS_CHECK:-0} KR_OCT_PROFILE=${KR_OCT_PROFILE:-0} KR_TPS_DURATIONS="${KR_TPS_DURATIONS:-}" KR_MEX_LOG=1 KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GPU_FOLD=1 OMP_NUM_THREADS=1 KR_GPU_LOCK_DIR=/tmp/gpulock KR_GPU_SLOTS=${KR_GPU_SLOTS:-1}
mkdir -p /tmp/gpulock build/gate3b
ln -sfn "$PWD/third_party/kepler-pipeline/source-code/matlab/common/mfiles/wavelet/@waveletClass/private" tests/octave/fast_shims/@waveletClass/private
t0=$(date +%s)
for k in $STARS; do
  ( s=$(date +%s); mkdir -p build/gate3b/$k; scripts/gate3b_nasa_tps.sh $k > build/gate3b/$k/log.txt 2>&1; echo "$k exit $? $(( $(date +%s) - s )) s" >> build/gate3b/status.txt ) &
done
DEADLINE=${DEADLINE:-4800}
while [ -n "$(jobs -r)" ] && [ $(( $(date +%s) - t0 )) -lt $DEADLINE ]; do sleep 30; done
[ -n "$(jobs -r)" ] && { echo "== deadline ${DEADLINE} s reached; stopping"; pkill -f octave; sleep 5; }
echo "== stars finished after $(( $(date +%s) - t0 )) s wall"
cat build/gate3b/status.txt
for k in $STARS; do
  echo "== KIC $k"; L=build/gate3b/$k/log.txt
  echo "   fold calls: $(grep -c 'fold_periods_gpu: n ' $L), GPU fold s total $(grep -o 'fold [0-9.]* s rc' $L | awk '{s+=$2} END {print s+0}'), wait s $(grep -o 'wait [0-9.]* s' $L | awk '{s+=$2} END {print s+0}'), fallbacks $(grep -c 'NASA fold_periods' $L)"
  grep -E "NASA fold_periods|error|Error" $L | sort | uniq -c | head -5
  grep -E "compute_periods_mex check|^PROFILE" $L | grep -v "^PROFILE-TOTAL" | head -60
  grep -v "fold_periods_gpu: n \|^PROFILE" $L | tail -25
  cat build/gate3b/$k/summary.txt 2>/dev/null
done
