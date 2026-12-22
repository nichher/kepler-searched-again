#!/bin/bash
# TESS FFI search on a rented Vast GPU machine (pipeline "tess"; called by scripts/pilot_pod_run.sh, which execs here).
# Inputs in /root/kepler (src tarball from scripts/kbonus_vast_machine.sh): stars.txt (TIC ids), pod.env, tessffi.tar
# (git archive of branch tess-pack: kr_search.cu with the TESS vetoes, tools/tess), tess_keys.txt ("pNNN hexkey", the
# packs' AES keys, delivered encrypted to the workflow runner; never printed) and data/tess/pack_index.txt ("TIC pNNN").
# Packs: https://github.com/$TESS_REPO/releases/download/$TESS_TAG/pNNN.tar.enc (public, encrypted; no token).
# Bands (TESS_RUN_BANDS, default A): A = 30-100 d, durations 3-15 h, pilot5 settings; B = 100-400 d, durations 4.5-15 h,
# pilot6 settings. Same 2-h dump for both. Result per star: /root/out/stars/TIC.txt, first line "status TIC ok|fail ...",
# then kr_search's tce/star/veto/vetoend lines with " band X". run.log carries counts and timings only (it is shown in
# the public workflow log).
# Usage: tess_pod_run.sh STARLIST MODE PIPELINE STOP_NEW VCPU
set -o pipefail
trap 'rc=$?; echo "$rc" > /root/exit_status; echo "exit $rc $(date -u)"; touch /root/done' EXIT
touch /root/started
cd /root/kepler || exit 1
LIST=$1; STOP_NEW=${4:-0}; VCPU=${5:-0}; OUT=/root/out
[ -f pod.env ] && { set -a; source pod.env; set +a; echo "pod.env sets: $(cut -d= -f1 pod.env | tr '\n' ' ')"; }
mkdir -p "$OUT/stars" "$OUT/tmp" "$OUT/fail" /root/packs /root/tw
export DEBIAN_FRONTEND=noninteractive
echo "start $(date -u); stop starting new stars at $( [ "$STOP_NEW" -gt 0 ] && date -u -d "@$STOP_NEW" || echo never)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
for a in 1 2 3 4; do apt-get update -q >/tmp/apt_update.log 2>&1 && break; sleep $((20 * a)); done
for a in 1 2; do
  apt-get install -y -q --no-install-recommends build-essential curl bc ca-certificates libfftw3-dev openssl >/tmp/apt_install.log 2>&1 && break
  [ $a = 2 ] && { echo "apt failed"; tail -5 /tmp/apt_install.log; exit 1; }; sleep 30; apt-get update -q >/dev/null 2>&1
done
T=/root/tessffi; mkdir -p $T && tar xf tessffi.tar -C $T || { echo "tessffi.tar missing"; exit 1; }
cd $T && mkdir -p build
{ gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o && gcc -O3 -march=native -c src/whiten.c -o build/whiten.o \
  && nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 \
  && nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/fold_gpu_check.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o -o build/fold_gpu_check -lgomp; } > /root/build.log 2>&1 \
  || { echo "build failed"; tail -20 /root/build.log; exit 1; }
[ "${FLIP:-0}" != 1 ] || gcc -O2 -o /root/flip_dump tools/tess/flip_dump.c -lm || { echo "flip_dump build failed"; exit 1; }
OMP_NUM_THREADS=4 ./build/fold_gpu_check > /root/gpucheck.log 2>&1 || { echo "GPU fold differs from the CPU reference on this machine"; tail -5 /root/gpucheck.log; exit 3; }
echo "build + GPU fold check ok"
cd /root/kepler
# packs this machine needs
grep -E '^[0-9]+$' "$LIST" | awk '!s[$0]++' > /root/stars_canon.txt
awk 'NR == FNR { w[$1] = 1; next } ($1 in w) { print $2 }' /root/stars_canon.txt data/tess/pack_index.txt | sort -u > /root/packs.txt
echo "$(wc -l < /root/stars_canon.txt) stars in $(wc -l < /root/packs.txt) packs"
umask 077
getpack() {   # download + decrypt + unpack one pack (key from tess_keys.txt; never printed)
  local p=$1 k t
  k=$(awk -v p="$p" '$1 == p { print $2 }' /root/kepler/tess_keys.txt); [ -n "$k" ] || { echo "no key for $p"; return 0; }
  printf '%s\n' "$k" > /root/k.$p
  for t in 1 2 3 4; do
    curl -sfL --retry 3 --connect-timeout 20 --max-time 1200 -o /root/$p.enc "https://github.com/${TESS_REPO:-nichher/kepler-searched-again}/releases/download/${TESS_TAG:-tess-ffi-packs-v1}/$p.tar.enc" \
      && mkdir -p /root/packs/$p.tmp && openssl enc -d -aes-256-cbc -pbkdf2 -in /root/$p.enc -pass file:/root/k.$p | tar xf - -C /root/packs/$p.tmp \
      && mv /root/packs/$p.tmp /root/packs/$p && break
    echo "pack $p download/decrypt failed (try $t)"; rm -rf /root/packs/$p.tmp; sleep 20
  done
  rm -f /root/$p.enc /root/k.$p
}
export -f getpack
xargs -P 4 -I{} bash -c 'getpack "$1"' _ {} < /root/packs.txt
rm -f tess_keys.txt
umask 022
echo "packs ready $(date -u): $(ls /root/packs/*/ 2>/dev/null | grep -c 'b1.tgz$') star dumps"
export KR_GPU_LOCK_DIR=/root/gpulock KR_GPU_SLOTS=${KR_GPU_SLOTS:-1} OMP_NUM_THREADS=1; mkdir -p "$KR_GPU_LOCK_DIR"
Q=$(awk '{ if ($1 == "max") print 0; else print int($1 / $2) }' /sys/fs/cgroup/cpu.max 2>/dev/null)
[ "${Q:-0}" -ge 1 ] 2>/dev/null || Q=$(OMP_NUM_THREADS= nproc)
[ "$VCPU" -ge 1 ] 2>/dev/null && [ "$VCPU" -lt "$Q" ] && Q=$VCPU
NJOBS=${NJOBS:-$Q}
export FLIP=${FLIP:-0} OUT STOP_NEW TESS_RUN_BANDS=${TESS_RUN_BANDS:-A} STAR_TIMEOUT=${STAR_TIMEOUT:-3600}
echo "$NJOBS parallel stars, bands $TESS_RUN_BANDS, GPU slots $KR_GPU_SLOTS"
# band settings (pilot5 = 30-100 d, pilot6 = 100-400 d; tess-ffi plan.md 4d/4e)
COMMON="KR_PASSES=3 KR_VETO_WO=7 KR_VETO_WO3=7 KR_VETO_NEV_P=150 KR_VETO_MAX=30 KR_VETO_CHI=7 KR_VETO_CHI_MINEV=9 KR_VETO_DEPTH=4 KR_VETO_CANDS=20 KR_VETO_REFOLDS=2"
export BAND_A="KR_MIN_PERIOD=30 KR_MAX_PERIOD=100 KR_DURATIONS=3,4.5,6,9,12,15 KR_VETO_EDGE_D=0.3 $COMMON"
export BAND_B="KR_MIN_PERIOD=100 KR_MAX_PERIOD=400 KR_DURATIONS=4.5,6,9,12,15 KR_VETO_EDGE_D=1.0 KR_VETO_EDGE_MINGAP_D=0.5 $COMMON"
one() {
  local tic=$1 d=/root/tw/$1 f p b env t0 t1 rc st=ok
  [ "$STOP_NEW" -gt 0 ] && [ "$(date +%s)" -ge "$STOP_NEW" ] && return 0
  f=$(ls /root/packs/*/$tic.b1.tgz 2>/dev/null | head -1)
  if [ -z "$f" ]; then echo "status $tic fail no-pack" > $OUT/tmp/$tic.txt; mv $OUT/tmp/$tic.txt $OUT/stars/$tic.txt; return 0; fi
  mkdir -p $d && tar xzf "$f" -C $d || { echo "status $tic fail untar" > $OUT/tmp/$tic.txt; mv $OUT/tmp/$tic.txt $OUT/stars/$tic.txt; rm -rf $d; return 0; }
  if [ "${FLIP:-0}" = 1 ]; then /root/flip_dump $d/dump1 || { echo "status $tic fail flip" > $OUT/tmp/$tic.txt; mv $OUT/tmp/$tic.txt $OUT/stars/$tic.txt; rm -rf $d; return 0; }; fi   # flux-flipped control
  : > $d/res
  for b in ${TESS_RUN_BANDS//,/ }; do
    env=BAND_$b; t0=$(date +%s)
    ( export ${!env}; timeout -k 30 $STAR_TIMEOUT /root/tessffi/build/kr_search $d/dump1 7.1 2> $d/err.$b ) | grep -E '^(tce|star|veto|vetoend) ' | sed "s/\$/ band $b/" >> $d/res
    rc=${PIPESTATUS[0]}; t1=$(date +%s)
    # any "star TIC <status>" line = searched (dropout-check / no-valid-durations are kr_search outcomes, as in the pilots)
    grep -q "^star $tic [a-z-]* .* band $b\$" $d/res || { st=fail; echo "bandfail $tic $b rc $rc $(tail -c 150 $d/err.$b | tr '\n' ' ')" >> $d/res; }
    echo "time $tic band $b wall_s $((t1 - t0))" >> $d/res
  done
  { echo "status $tic $st bands $TESS_RUN_BANDS"; cat $d/res; } > $OUT/tmp/$tic.txt && mv $OUT/tmp/$tic.txt $OUT/stars/$tic.txt
  rm -rf $d
}
export -f one
xargs -P "$NJOBS" -I{} bash -c 'one "$1"' _ {} < /root/stars_canon.txt
xrc=$?
n=$(ls $OUT/stars | wc -l); ok=$(grep -l '^status [0-9]* ok' $OUT/stars/*.txt 2>/dev/null | wc -l)
echo "result files $n of $(wc -l < /root/stars_canon.txt) stars ($ok ok); end $(date -u)"
# timing summary (no search content): mean wall and fold seconds per band
cat $OUT/stars/*.txt 2>/dev/null | awk '$1 == "time" { w[$4] += $6; n[$4]++ } $1 == "star" { f[$NF] += $7; g[$NF] += $(NF-2) }
  END { for (b in n) printf "band %s: %d stars, mean wall %.1f s, mean fold %.1f s, mean gpu wait %.1f s\n", b, n[b], w[b] / n[b], f[b] / n[b], g[b] / n[b] }'
[ "$xrc" = 0 ] || exit 5
exit 0
