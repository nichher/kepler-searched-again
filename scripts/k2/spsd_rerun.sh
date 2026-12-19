#!/bin/bash
# SPSD port check and rerun of K2 star-campaigns (one shard, CPU only; .github/workflows/k2-spsd.yml).
# For each job line "EPIC CAMPAIGN key [key]" of $1: download, dump (tools/k2/k2_dump.py), then
#   real    : build/kr_search_cpu (SPSD port) with KR_SPSD_DUMP, and NASA's Octave reference on its statistics
#             (tests/octave/spsd/spsd_compare.m); build/kr_search_base (the code before the port) too when the
#             port flagged SPSD cadences (otherwise the fold inputs are unchanged by construction);
#   flip    : the same on the inverted flux (K2_INVERT=1, false alarms);
#   inj     : one injected box transit (tools/k2/spsd_inject.py, SNR $SNR) into the real dump.
#   forced  : (MODE=known) KR_SPSD_THR=$FORCE_THR runs the whole SPSD path on every star.
# Output: $2/<epic>-c<camp>.<variant>.{new,base}.txt (k2dump/inj/spsd/tce/best/star lines), $2/compare.txt.
# Env: P (parallel stars, default nproc), MODE (dropout | known), SNR (12), FORCE_THR (10).
set -u -o pipefail
JOBS=$1; OUT=$2; mkdir -p "$OUT"; R=$PWD; W=${W:-/tmp/spsdw}; mkdir -p $W
export OMP_NUM_THREADS=1 KR_GPU_LOCK_DIR=none R W OUT MODE=${MODE:-dropout} SNR=${SNR:-12} FORCE_THR=${FORCE_THR:-10}
one() {
  set -u; local line="$1" e c keys k f d
  e=$(echo "$line" | awk '{print $1}'); c=$(echo "$line" | awk '{print $2}'); keys=$(echo "$line" | cut -d' ' -f3-)
  d=$W/$e-c$c; mkdir -p $d/fits; f=""
  for k in $keys; do curl -sf --retry 4 --retry-delay 5 --max-time 300 -o $d/fits/$(basename $k) https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/$k \
    && f="$f $d/fits/$(basename $k)" || echo "nofile $k" >> $OUT/$e-c$c.err; done
  [ -n "$f" ] || return 0
  srch() {   # $1 variant, $2 dump dir; extra env passed through
    local v=$1 dd=$2 o=$OUT/$e-c$c.$1
    { cat $dd/k2dump.txt; cat $dd/inj.txt 2>/dev/null; timeout 900 $R/build/kr_search_cpu $dd 7.1 2> $o.new.err | grep -E '^(spsd|tce|best|star) '; } > $o.new.txt
    if grep -q '^spsd .* cadences [1-9]' $o.new.txt || [ "$MODE" = known ]; then
      { cat $dd/k2dump.txt; cat $dd/inj.txt 2>/dev/null; KR_SPSD_THR= timeout 900 $R/build/kr_search_base $dd 7.1 2>/dev/null | grep -E '^(tce|best|star) '; } > $o.base.txt; fi
  }
  python3 -I $R/tools/k2/k2_dump.py $d/real $e $f > $d/real.k2dump 2>&1; grep '^k2dump' $d/real.k2dump > $d/real/k2dump.txt 2>/dev/null || { cat $d/real.k2dump >> $OUT/$e-c$c.err; rm -rf $d; return 0; }
  if [ "$MODE" = known ]; then
    srch real $d/real
    cp $d/real/k2dump.txt $d/k2d; ( export KR_SPSD_THR=$FORCE_THR; o=$OUT/$e-c$c.forced
      { cat $d/k2d; timeout 900 $R/build/kr_search_cpu $d/real 7.1 2>/dev/null | grep -E '^(spsd|tce|best|star) '; } > $o.new.txt )
    rm -rf $d; return 0
  fi
  KR_SPSD_DUMP=$d/sd srch real $d/real
  [ -f $d/sd/cadences_c.u8 ] && echo "$e-c$c $d/sd" >> $W/compare.list.$$
  [ -f $d/sd/cadences_c.u8 ] && mkdir -p $OUT/sd && cp -r $d/sd $OUT/sd/$e-c$c
  K2_INVERT=1 python3 -I $R/tools/k2/k2_dump.py $d/flip $e $f 2>&1 | grep '^k2dump' > $d/flip.k2 && mkdir -p $d/flip && mv $d/flip.k2 $d/flip/k2dump.txt && srch flip $d/flip
  cp -r $d/real $d/inj && python3 -I $R/tools/k2/spsd_inject.py $d/inj $e $SNR > $d/inj/inj.txt && srch inj $d/inj
  rm -rf $d/fits $d/real $d/flip $d/inj $d/sd
}
export -f one
xargs -a "$JOBS" -d '\n' -P "${P:-$(nproc)}" -I{} bash -c 'one "{}"'
# Octave reference on the saved SPSD statistics (one Octave process)
if [ -d "$OUT/sd" ]; then
  octave-cli -q --eval "addpath('$R/tests/octave/spsd'); d = dir('$OUT/sd'); for i = 3:numel(d), try, spsd_compare(fullfile('$OUT/sd', d(i).name)); catch err, printf('spsd_compare %s error %s\n', d(i).name, err.message); end, end" 2>/dev/null | grep '^spsd_compare' > $OUT/compare.txt
  for x in $OUT/sd/*; do rm -f $x/drop.f64 $x/flare.f64 $x/trans.f64 $x/dflux.f64; done
fi
echo "shard done $(ls $OUT/*.real.new.txt 2>/dev/null | wc -l) stars"
