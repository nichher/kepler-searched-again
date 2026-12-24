#!/bin/bash
. ./env.sh; G=$PWD; PSH=/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
T0=$(date +%s); export KR_PASSES=1
win(){ timeout 60 $PSH -NoProfile -Command "$1" 2>/dev/null | tr -d '\r' | tr '\n' ' '; echo; }
cond='$c=(Get-Counter "\Processor Information(_Total)\% Processor Performance").CounterSamples[0].CookedValue; $t=try{((Get-Counter "\Thermal Zone Information(*)\Temperature" -ErrorAction Stop).CounterSamples|%{[int]($_.CookedValue-273)}) -join ","}catch{"n/a"}; $b=(Get-CimInstance Win32_Battery|select -First 1).BatteryStatus; "cpu_speed_pct {0:N0} temp_C {1} battery_status {2}" -f $c,$t,$b'
temp(){ timeout 40 $PSH -NoProfile -Command '[int](((Get-Counter "\Thermal Zone Information(*)\Temperature").CounterSamples.CookedValue | Measure-Object -Maximum).Maximum-273)' 2>/dev/null | tr -dc '0-9'; }
export OMP_NUM_THREADS=6
# heat guard: pause this job's own search programs at $HOT C or more, go on at 80 or less; keeps a list of readings
bat(){ timeout 40 $PSH -NoProfile -Command '$b=Get-CimInstance Win32_Battery|select -First 1; "$($b.BatteryStatus)"' 2>/dev/null | tr -dc '0-9'; }
plugged(){ b=$(bat); [ "$b" != 1 ] && [ -n "$b" ]; }
# only on mains power: wait up to 20 min, else leave
rm -f $WK/unplugged; for i in $(seq 1 25); do plugged && break; [ $i = 1 ] && echo "on battery (status $b): waiting"; [ $i = 25 ] && { echo "NOT RUN: laptop on battery"; exit 0; }; sleep 30; done; echo "on mains power (status $b)"
guard(){ local st=run n=0 mx=0; while :; do t=$(temp); t=${t:-0}; echo $t >> $WK/temps; n=$((n+1)); if [ $((n%4)) = 0 ] && ! plugged; then echo "STOPPED: laptop now on battery"; touch $WK/unplugged; pkill -CONT -f "^$WK/(krs_cpu|krs_gpu|endure)( |$)"; pkill -f "^$WK/(krs_cpu|krs_gpu|endure)( |$)"; fi; if [ $st = run ] && [ $t -ge $HOT ]; then pkill -STOP -f "^$WK/(krs_cpu|krs_gpu|endure)( |$)"; st=stop; echo "   heat pause at $t C"; elif [ $st = stop ] && [ $t -le 80 ]; then pkill -CONT -f "^$WK/(krs_cpu|krs_gpu|endure)( |$)"; st=run; echo "   goes on at $t C"; fi; sleep 12; done; }
heat(){ awk '{s+=$1;if($1>m)m=$1}END{printf "   heat in this step: mean %.0f C, highest %d C, %d readings\n",s/NR,m,NR}' $WK/temps; : > $WK/temps; }
now(){ date +%s.%N; }; el(){ printf %.0f "$(echo "$(now)-$1"|bc)"; }
one(){ [ -f $WK/unplugged ] && return 1; # version name extra -> record rec2_<version>/<name>
 mkdir -p $WK/rec2_$1; rm -f $WK/rec2_$1/$2*; KR_GPU_LOCK_DIR=$([ $1 = cpu ] && echo none) KR_DUMP=$WK/rec2_$1/$2 KR_EXTRA_DURATIONS=$3 nice -n 19 $WK/krs_$1 $WK/in/$2 > $WK/rec2_$1/$2.out 2>$WK/rec2_$1/$2.err || echo "$1 $2 exit $?"; }
same(){ [ -f $WK/unplugged ] && { echo "$1 not compared (stopped)"; return; }; for x in "" ".x"; do [ -f $WK/rec2_cpu/$1$x ] || continue; n=$(grep -c ^fold $WK/rec2_cpu/$1$x); cmp -s $WK/rec2_cpu/$1$x $WK/rec2_gpu/$1$x && echo "$1$x GPU = CPU, every period of $n folds, bit for bit: PASS" || echo "$1$x: DIFFERENT"; done; }
pair(){ s=$(now); one gpu $1 "$2"; g=$(el $s); echo "$1: GPU version $g s"; heat; s=$(now); one cpu $1 "$2"; echo "$1: CPU version (6 threads) $(el $s) s"; heat; same $1; }
echo "part $PART | $(win "$cond")"
HOT=90; [ $PART = endure ] && HOT=96; : > $WK/temps; guard & GP=$!
case $PART in
 k11) pair 6541920_real 18,21,24,30; pair 6541920_flip "";;
 k7) pair 5780885_real 18,21,24,30; pair 5780885_flip ""
  s=$(now); for k in 11904151 6541920 5780885; do one gpu ${k}_flip "" & w="$w $!"; done; wait $w; echo "3 GPU searches started together, GPU used in turn: $(el $s) s for all 3"; heat;;
 endure) cd proj; python3 -I ../piece_patch.py src/kfold_cuda_screen.cu || exit 1; mkdir -p build
  gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o; gcc -O2 tools/make_synth.c -o build/ms -lm
  for f in kfold_cuda kfold_cuda_screen; do nice -n 19 hipcc -x hip --offload-arch=gfx1150 -std=c++17 -O3 -ffp-contract=off -w -I$G/shim -c src/$f.cu -o build/$f.o; done; cd ..
  g++ -O2 -fopenmp endure.cpp proj/build/kfold*.o -L$ROCM_PATH/lib -Wl,-rpath,$ROCM_PATH/lib -lamdhip64 -lm -o $WK/endure || exit 1
  cd $WK; $G/proj/build/ms syn >/dev/null; (while sleep 120; do echo "   $(win "$cond")"; done) & m=$!
  nice -n 19 $WK/endure 1800; echo "exit $?"; kill $m; heat; rm -f syn.*;;
esac
kill $GP; pkill -CONT -f "^$WK/(krs_cpu|krs_gpu|endure)( |$)"
echo "after | $(win "$cond")"
echo "Windows display-driver resets during this job: $(win "(Get-WinEvent -FilterHashtable @{LogName='System';Id=4101;StartTime=(Get-Date).AddSeconds(-$(( $(date +%s)-T0 )))} -ErrorAction SilentlyContinue | Measure-Object).Count")"
true
