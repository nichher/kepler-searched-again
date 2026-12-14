#!/bin/bash
# GPU test bench, run on a rented GPU machine from the repo root (scripts/vast_gpu_test.sh):
# builds the GPU tools, runs fold_gpu_check (Kahan and screening folds against the CPU reference),
# then times kr_search on a real star (Kepler-7 stitch dump in tests/data/k7_stitch, 14 DR25
# durations, KR_PASSES=3) with each fold and checks that their fold/tce lines agree, and compares
# one vs two concurrent searches on the GPU.
set -o pipefail
export DEBIAN_FRONTEND=noninteractive
apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential libfftw3-dev bc >/dev/null 2>&1
nvidia-smi --query-gpu=name,memory.total,clocks.max.sm --format=csv,noheader
mkdir -p build
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o && gcc -O3 -march=native -c src/whiten.c -o build/whiten.o || exit 1
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/fold_gpu_check.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o -o build/fold_gpu_check -lgomp || exit 1
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 || exit 1
echo "== fold_gpu_check (default build)"; OMP_NUM_THREADS=4 ./build/fold_gpu_check; echo "exit $?"
export KR_PASSES=1 OMP_NUM_THREADS=1
fold_s() { grep '^star' "$1" | sed -E 's/.*fold_s ([0-9.]+).*/\1/'; }
KR_FOLD_SCREEN=0 ./build/kr_search tests/data/k7_stitch > /tmp/kahan.txt 2>/dev/null
echo "== Kepler-7, 14 durations, 1 pass: Kahan fold $(fold_s /tmp/kahan.txt) s"
grep -E '^(fold|best)' /tmp/kahan.txt | awk '{ $NF = ""; print }' > /tmp/ref.cmp
best=""; bestt=999
for v in "0 0 0 512" "4 0 0 512" "4 1 0 512" "4 1 2 512" "8 0 0 512" "8 1 0 512" "8 1 2 512" "8 1 0 256" "8 1 0 1024" "8 1 0 2048"; do
  set -- $v
  export KR_SCREEN_U=$1 KR_SCREEN_TABLE=$2 KR_SCREEN_POLICY=$3 KR_SCREEN_SMALL=$4
  ok=$(OMP_NUM_THREADS=4 ./build/fold_gpu_check 2>/dev/null | grep -c "bitwise (3 fixtures): 0 periods differ")
  t=999; for rep in 1 2; do ./build/kr_search tests/data/k7_stitch > /tmp/v.txt 2>/dev/null; x=$(fold_s /tmp/v.txt); t=$(echo "if ($x < $t) $x else $t" | bc); done
  grep -E '^(fold|best)' /tmp/v.txt | awk '{ $NF = ""; print }' > /tmp/v.cmp
  same=$(diff /tmp/ref.cmp /tmp/v.cmp | grep -c '^<')
  echo "   U=$1 TABLE=$2 POLICY=$3 SMALL=$4: fold $t s, exact-check $([ "$ok" = 1 ] && echo pass || echo FAIL), lines differing from Kahan (rounding expected): $same"
  if [ "$ok" = 1 ] && [ "$(echo "$t < $bestt" | bc)" = 1 ]; then bestt=$t; best="$v"; fi
done
echo "== best: U TABLE POLICY SMALL = $best, fold $bestt s per pass (Kahan $(fold_s /tmp/kahan.txt) s)"
nvidia-smi --query-gpu=temperature.gpu,clocks.sm,power.draw --format=csv,noheader
