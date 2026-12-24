#!/bin/bash
export ROCM_PATH=$HOME/rocm-test/install; export PATH=$ROCM_PATH/bin:$PATH LD_LIBRARY_PATH=$ROCM_PATH/lib
A=gfx1150; W=$(mktemp -d); H="hipcc -x hip --offload-arch=$A -std=c++17 -ffp-contract=off -w -Ishim -Iproj"
hipcc --offload-arch=$A -O3 -w vadd.hip -o $W/vadd 2>&1 | tail -5
for i in 1 2 3; do timeout 120 $W/vadd; echo "exit $?"; done
echo "== build project kernels ($(git -C proj log -1 --format=%h))"
gcc -O3 -march=native -fopenmp -c proj/src/kfold.c -o $W/kfold.o
gcc -O2 proj/tools/make_synth.c -o $W/make_synth -lm; (cd $W && ./make_synth syn)
for f in kfold_cuda kfold_cuda_screen; do $H -O3 -c proj/src/$f.cu -o $W/$f.o 2>&1 | grep -E 'error|note' | head -30; ls $W/$f.o >/dev/null 2>&1 && echo "$f compiled"; done
O="$W/kfold.o $W/kfold_cuda.o $W/kfold_cuda_screen.o"; L="-L$ROCM_PATH/lib -lamdhip64 -lgomp -lm"
for t in test_gpu_edges fold_gpu_check; do g++ -O2 -x c++ -w proj/tools/$t.cu -x none $O $L -o $W/$t 2>&1 | tail -5; echo "== $t"; (cd $W; timeout 600 ./$t); echo "exit $?"; done
g++ -O2 -fopenmp -Iproj bench_lap.cpp $O $L -o $W/bench 2>&1 | tail -5
echo "== bench, small sample"; (cd $W; timeout 900 ./bench 40 256); echo "exit $?"
rm -rf $W; true
