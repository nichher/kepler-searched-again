#!/bin/bash
# job 1: build the project's production search for this GPU, prepare 3 famous stars, search them, compare with earlier NVIDIA results
. ./env.sh; G=$PWD; cd proj; python3 -I ../piece_patch.py src/kfold_cuda_screen.cu || exit 1
for t in octave-cli mkoctfile bc /usr/bin/time curl flock; do command -v $t >/dev/null || echo "MISSING $t"; done
octave-cli --version | head -1; python3 -c 'import astropy,numpy;print("astropy",astropy.__version__)' 2>&1 | tail -1
octave-cli -q --eval 'pkg load statistics; pkg load signal; disp("octave packages ok")' 2>&1 | tail -1
scripts/get_nasa_code.sh 2>&1 | tail -1
t=$(date +%s); nice -n 19 make -j6 mex gapfill-mex prefold-shims kbonus-mex build/whiten.o build/kfold.o > $WK/build.log 2>&1 || { echo "build failed"; grep -iE 'error' $WK/build.log | head; }
echo "octave parts built in $(( $(date +%s)-t )) s"
H="nice -n 19 hipcc -x hip --offload-arch=gfx1150 -std=c++17 -O3 -ffp-contract=off -w -I$G/shim"
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o
for f in kfold_cuda kfold_cuda_screen; do $H -c src/$f.cu -o build/$f.o 2>&1 | grep error | head; done
O="build/kfold.o build/kfold_cuda.o build/kfold_cuda_screen.o"; L="-L$ROCM_PATH/lib -Wl,-rpath,$ROCM_PATH/lib -lamdhip64 -lgomp -lfftw3 -lm"
g++ -O3 -w -x c++ tools/kr_search.cu -x none $O build/whiten.o $L -o $WK/krs_gpu 2>&1 | tail -3
g++ -O2 -w -x c++ tools/fold_gpu_check.cu -x none $O $L -o $WK/fold_gpu_check 2>&1 | tail -3
g++ -O2 -w -fopenmp -DFOLD_CPU -x c++ tools/kr_search.cu -x none build/kfold.o build/whiten.o -o $WK/krs_cpu -lfftw3 -lm 2>&1 | tail -3
ls $WK | tr '\n' ' '; echo
nice -n 19 $WK/fold_gpu_check 2>/dev/null | grep -oE '^fold gpu check: (screening|short|exact|[0-9]+ periods).*' ; echo "fold check exit ${PIPESTATUS[0]}"
echo "== bit-exact gate of the Octave part"; OMP_NUM_THREADS=1 timeout 900 nice -n 19 octave-cli -q --eval "addpath('tests/octave/gapfill'); exit(test_gapfill_units('all') > 0);" > $WK/unit.log 2>&1; echo "gate exit $?"; grep -iE 'mismatch|PASS|FAIL' $WK/unit.log | cut -c1-160 | tail -12
# wrapper: keeps each star's prepared input and the full-precision record
cat > build/kr_search <<W
#!/bin/bash
k=\$(awk '\$1=="kic"{print \$2}' "\$1/meta.txt"); n=\${k}_\$(basename "\$1" | sed 's/dump_//')
rm -rf $WK/in/\$n; mkdir -p $WK/in $WK/rec_gpu; cp -r "\$1" $WK/in/\$n
KR_DUMP=$WK/rec_gpu/\$n $WK/krs_gpu "\$@" 2> >(tee $WK/rec_gpu/\$n.err >&2)
W
chmod +x build/kr_search
export KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=c WORK_ROOT=$WK/tmp KR_EXTRA_PATH=$PWD/build/mex_kbonus OCTAVE_PATH=$PWD/tests/octave/kbonus_shims
rm -rf $WK/out
for k in 5780885 11904151 6541920; do nice -n 19 bash scripts/combined_star.sh $k $WK/out; echo "== star $k exit $?"; s=$WK/out/stars/$k.txt
 head -1 $s | cut -c1-80; grep -E '^timing' $s; grep -E '^pass' $s | sed -E 's/tce_det [^ ]+ //'
 cat $WK/rec_gpu/${k}_real.err $WK/rec_gpu/${k}_flip.err 2>/dev/null | grep pieces
 while read a b h; do [ $a = $k ] && { x=$(norm $WK/out/p_$b/stars/$k.txt); [ "$x" = $h ] && echo "same as NVIDIA run ($b): PASS" || echo "same as NVIDIA run ($b): DIFFERENT"; }; done < $G/expect.txt
 [ -f $WK/out/fail/$k.log ] && tail -5 $WK/out/fail/$k.log; done
du -sh $WK | cut -f1; true
