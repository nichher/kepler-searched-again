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
echo "== fold_gpu_check"; OMP_NUM_THREADS=4 KR_FOLD_SCREEN=1 ./build/fold_gpu_check; echo "exit $?"
export KR_PASSES=3 OMP_NUM_THREADS=1
for s in 0 1; do
  t=$(date +%s.%N); KR_FOLD_SCREEN=$s ./build/kr_search tests/data/k7_stitch > /tmp/k7_$s.txt 2> /tmp/k7_$s.err; rc=$?
  echo "== kr_search Kepler-7, screen=$s: exit $rc, $(echo "$(date +%s.%N) - $t" | bc) s wall; $(grep '^star' /tmp/k7_$s.txt)"
  grep -c "CPU reference used" /tmp/k7_$s.err | sed 's/^/   CPU-reference fallbacks: /'
done
echo "== screen vs Kahan: fold/tce/best lines that differ (last field of fold lines is kernel ms, ignored)"
for s in 0 1; do grep -E '^(fold|tce|best|peak)' /tmp/k7_$s.txt | awk '$1 == "fold" { $NF = "" } { print }' > /tmp/k7_$s.cmp; done
diff /tmp/k7_0.cmp /tmp/k7_1.cmp | head -40; echo "differing lines: $(diff /tmp/k7_0.cmp /tmp/k7_1.cmp | grep -c '^<')"
grep '^tce' /tmp/k7_1.txt
for s in 0 1; do
  echo "== two concurrent searches, screen=$s"
  t=$(date +%s.%N)
  KR_FOLD_SCREEN=$s ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1 & KR_FOLD_SCREEN=$s ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1 & wait
  echo "   2 searches: $(echo "$(date +%s.%N) - $t" | bc) s wall"
done
