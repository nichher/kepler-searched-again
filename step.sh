#!/bin/bash
. ./env.sh; G=$PWD; PSH=/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
T0=$(date +%s)
win(){ timeout 60 $PSH -NoProfile -Command "$1" 2>/dev/null | tr -d '\r' | tr '\n' ' '; echo; }
cond='$c=(Get-Counter "\Processor Information(_Total)\% Processor Performance").CounterSamples[0].CookedValue; $t=try{((Get-Counter "\Thermal Zone Information(*)\Temperature" -ErrorAction Stop).CounterSamples|%{[int]($_.CookedValue-273)}) -join ","}catch{"n/a"}; $b=(Get-CimInstance Win32_Battery|select -First 1).BatteryStatus; "cpu_speed_pct {0:N0} temp_C {1} battery_status {2}" -f $c,$t,$b'
cpu(){ # name dump extra : CPU version, then compare the full-precision records
 mkdir -p $WK/rec_cpu $WK/txt; rm -f $WK/rec_cpu/$1*; local s=$(date +%s.%N)
 KR_GPU_LOCK_DIR=none KR_DUMP=$WK/rec_cpu/$1 KR_EXTRA_DURATIONS=$2 nice -n 19 $WK/krs_cpu $WK/in/$1 > $WK/txt/$1.cpu 2>$WK/txt/$1.cpuerr; local r=$?
 echo "$1 CPU: exit $r, wall $(echo "$(date +%s.%N)-$s"|bc) s, $(grep -E '^(x )?star' $WK/txt/$1.cpu | grep -oE 'fold_s [0-9.]+' | tr '\n' ' ')"
 for x in "" ".x"; do [ -f $WK/rec_cpu/$1$x ] || continue; n=$(grep -c ^fold $WK/rec_cpu/$1$x); cmp -s $WK/rec_cpu/$1$x $WK/rec_gpu/$1$x && echo "$1$x GPU = CPU, every period of $n folds, bit for bit: PASS" || echo "$1$x: DIFFERENT, $(diff $WK/rec_cpu/$1$x $WK/rec_gpu/$1$x | grep -c '^<') lines"; done; }
gpu(){ KR_DUMP=$WK/again_$3 KR_EXTRA_DURATIONS=$2 nice -n 19 $WK/krs_gpu $WK/in/$1 > /dev/null 2>&1; }
echo "part $PART | $(win "$cond")"
case $PART in
 k10) cpu 11904151_real 18,21,24,30
  tar czf $WK/r.tgz -C $WK out rec_gpu && openssl cms -encrypt -binary -aes-256-cbc -outform DER -in $WK/r.tgz -out res.enc cert.pem; rm -f $WK/r.tgz;;
 both) # CPU version and GPU version at the same time, same input
  cpu 11904151_flip "" & p=$!; i=0; while kill -0 $p 2>/dev/null; do s=$(date +%s.%N); gpu 11904151_flip "" b; i=$((i+1)); kill -0 $p 2>/dev/null && echo "GPU search beside it, round $i: $(echo "$(date +%s.%N)-$s"|bc) s, $(cmp -s $WK/again_b $WK/rec_gpu/11904151_flip && echo same || echo DIFFERENT)"; done; wait $p
  s=$(date +%s.%N); gpu 11904151_flip "" b; echo "GPU search alone: $(echo "$(date +%s.%N)-$s"|bc) s";;
 k11r) cpu 6541920_real 18,21,24,30;;
 k11f) cpu 6541920_flip "";;
 k7r) cpu 5780885_real 18,21,24,30;;
 k7f) cpu 5780885_flip ""
  s=$(date +%s.%N); for k in 11904151 6541920 5780885; do gpu ${k}_flip "" $k & done; wait; echo "3 GPU searches started together, GPU used in turn: $(echo "$(date +%s.%N)-$s"|bc) s for 3"; for k in 11904151 6541920 5780885; do cmp -s $WK/again_$k $WK/rec_gpu/${k}_flip && echo same || echo DIFFERENT; done;;
 endure) cd proj; python3 -I ../piece_patch.py src/kfold_cuda_screen.cu || exit 1; mkdir -p build
  gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o; gcc -O2 tools/make_synth.c -o build/ms -lm
  for f in kfold_cuda kfold_cuda_screen; do nice -n 19 hipcc -x hip --offload-arch=gfx1150 -std=c++17 -O3 -ffp-contract=off -w -I$G/shim -c src/$f.cu -o build/$f.o; done; cd ..
  g++ -O2 -fopenmp endure.cpp proj/build/kfold*.o -L$ROCM_PATH/lib -Wl,-rpath,$ROCM_PATH/lib -lamdhip64 -lm -o $WK/endure || exit 1
  cd $WK; $G/proj/build/ms syn >/dev/null; (while sleep 240; do echo "   $(win "$cond")"; done) & m=$!
  nice -n 19 ./endure 1800; echo "exit $?"; kill $m; rm -f syn.*;;
esac
echo "after | $(win "$cond")"
echo "Windows display-driver resets during this job: $(win "(Get-WinEvent -FilterHashtable @{LogName='System';Id=4101;StartTime=(Get-Date).AddSeconds(-$(( $(date +%s)-T0 )))} -ErrorAction SilentlyContinue | Measure-Object).Count")"
true
