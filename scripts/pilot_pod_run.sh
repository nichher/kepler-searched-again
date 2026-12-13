#!/bin/bash
# Runs on a rented GPU pod (started by .github/workflows/runpod-pilot.yml): sets up Octave + NASA's
# code + our mex/CUDA tools, then runs scripts/pilot_star.sh on every star of the list, one Octave
# process per CPU of the pod's real allowance (cgroup quota), and touches /root/done at the end.
# Usage: pilot_pod_run.sh STARLIST MODE(c|check|m) [PIPELINE v1|v2]
#   v1: scripts/pilot_star.sh (NASA's Octave code up to the fold inputs, then tools/fold_star.cu)
#   v2: scripts/search_star.sh (Octave through stitching, then tools/kr_search.cu)
cd /root/kepler
LIST=$1; MODE=${2:-c}; PIPE=${3:-v1}; OUT=/root/out
mkdir -p "$OUT/fail"; : > "$OUT/status.txt"
export DEBIAN_FRONTEND=noninteractive
echo "start $(date -u)"; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential git curl bc \
  ca-certificates util-linux octave octave-dev octave-statistics octave-signal python3-astropy python3-numpy \
  libfftw3-dev libopenblas0-pthread >/dev/null 2>&1 || { echo "apt failed"; exit 1; }
octave-cli --version | head -1
update-alternatives --display libblas.so.3-x86_64-linux-gnu 2>/dev/null | grep 'link currently'
scripts/get_nasa_code.sh >/dev/null || { echo "NASA code fetch failed"; exit 1; }
FO="third_party/kepler-pipeline/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m"
grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$FO" || sed -i '0,/    noiseEstimationByQuarterEnabled)/s//    noiseEstimationByQuarterEnabled, fittedTrend)/' "$FO"
make mex gapfill-mex prefold-shims build/whiten.o >/dev/null 2>&1 || { echo "build failed"; make mex gapfill-mex prefold-shims build/whiten.o 2>&1 | tail -20; exit 1; }
ls build/mex build/mex_fast build/mex_gapfill
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/fold_star.cu src/kfold_cuda.cu build/kfold.o -o build/fold_star -lgomp \
  || { echo "fold_star build failed"; exit 1; }
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 \
  || { echo "kr_search build failed"; exit 1; }
# unit check of the C port against the m-files on this machine's BLAS / FFTW
OMP_NUM_THREADS=1 timeout 900 octave-cli -q --eval "addpath('tests/octave/gapfill'); exit(test_gapfill_units('all') > 0);" 2>&1 \
  | grep -v "^warning\|shadows\|^    \|^$" | tail -15
echo "unit check exit $?"
Q=$(awk '{ if ($1 == "max") print 0; else print int($1 / $2) }' /sys/fs/cgroup/cpu.max 2>/dev/null)
[ -n "$Q" ] && [ "$Q" -ge 1 ] || Q=$(OMP_NUM_THREADS= nproc)
NJOBS=${NJOBS:-$Q}
echo "cgroup CPU allowance $Q -> $NJOBS parallel stars; $(wc -l < "$LIST") stars; mode $MODE; pipeline $PIPE"
export KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=$MODE OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
STAR=scripts/pilot_star.sh; [ "$PIPE" = v2 ] && STAR=scripts/search_star.sh
grep -E '^[0-9]+$' "$LIST" | xargs -P "$NJOBS" -I{} bash $STAR {} "$OUT"
echo "end $(date -u)"; touch /root/done
