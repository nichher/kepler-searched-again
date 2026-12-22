#!/bin/bash
# TESS FFI search of one shard of jobs on a CPU machine (free GitHub runner), run from the repo root after
# build/kr_search_cpu is built. Job lines: "MODE TIC s1,s2,..." with MODE n (normal), g (finished dump flipped), f (flux flipped:
# false-alarm control), i:P:t0:depth:dur_h (injected box transit, BTJD t0) or p (pack: keep each band's binned
# dump as $PACKDIR/TIC.bB.tgz, no search); sectors are QLP sectors.
# Per job: download the QLP light curves from the public STScI S3 bucket, tools/tess/tess_dump.py, then
# build/kr_search_cpu; keep the tessdump/tce/star lines (prefixed by the job id), delete the inputs.
# Usage: tess_shard.sh JOBS OUTFILE NPAR STOP_EPOCH
set -u -o pipefail
JOBS=$1; OUT=$2; NPAR=${3:-4}; STOP=${4:-0}
export R=$PWD W=/tmp/tw STOP PACKDIR=${PACKDIR:-/tmp/o/packs}; mkdir -p $W; : > "$OUT"
export OMP_NUM_THREADS=1 KR_GPU_LOCK_DIR=none
one() {   # $1 = job number, $2.. = job line
  local j=$1 mode=$2 tic=$3 secs=$4 d=$W/$1 T k s t0 t1 t2
  if [ "$STOP" -gt 0 ] && [ "$(date +%s)" -ge "$STOP" ]; then echo "J$j skip stop-time"; return; fi
  mkdir -p $d/f; T=$(printf %016d "$tic"); t0=$(date +%s)
  for s in ${secs//,/ }; do S=$(printf s%04d $s)
    echo "mast/hlsp/qlp/$S/${T:0:4}/${T:4:4}/${T:8:4}/${T:12:4}/hlsp_qlp_tess_ffi_$S-${T}_tess_v01_llc.fits"; done |
    xargs -P 16 -I{} sh -c 'curl -sf --retry 4 --retry-delay 3 --connect-timeout 20 --max-time 120 -o '"$d"'/f/$(basename {}) https://stpubdata.s3.amazonaws.com/{} || true'
  t1=$(date +%s)
  # TESS_BANDS="PMIN:PMAX[:BIN_MIN[:DUR/DUR/..]] ...": search each period band separately (own dump, bins,
  # durations and KR_PASSES), so long-period junk cannot use up the short band's passes; lines get " band B".
  # Unset: one search over everything, as before.
  local bands=${TESS_BANDS:-"0:0"} b=0 bd pmin pmax bmin bdur
  for bd in $bands; do b=$((b + 1)); IFS=: read -r pmin pmax bmin bdur <<< "$bd"
    ( v=KR_ENV_BAND$b; [ -n "${!v:-}" ] && export ${!v}   # per-band settings
      [ -n "$bmin" ] && export TESS_BIN_MIN=$bmin; [ -n "$bdur" ] && export TESS_DURATIONS=${bdur//\//,}
      [ "$pmin" != 0 ] && export KR_MIN_PERIOD=$pmin; [ "$pmax" != 0 ] && export KR_MAX_PERIOD=$pmax
      case $mode in
        f) export TESS_INVERT=1 ;;
        i:*) IFS=: read -r _ P E D H <<< "$mode"; export TESS_INJ="$P $E $D $H" ;;
      esac
      python3 -I $R/tools/tess/tess_dump.py $d/dump$b $tic $d/f/*.fits > $d/dump$b.txt 2>&1
      # mode g: flip the finished dump (tools/tess/flip_dump.c), as the packed-dump control does
      [ "$mode" = g ] && grep -q ' ok$' $d/dump$b.txt && { $R/build/flip_dump $d/dump$b || echo "star $tic fail flip" > $d/dump$b.txt; }
      if [ "$mode" = p ]; then   # pack only: keep the binned dump for a later (GPU) search, no search here
        if grep -q ' ok$' $d/dump$b.txt; then mkdir -p "$PACKDIR"
          tar czf "$PACKDIR/$tic.b$b.tgz" -C $d dump$b && echo "pack $tic ok bytes $(stat -c %s "$PACKDIR/$tic.b$b.tgz")" >> $d/res$b
        fi
      elif grep -q ' ok$' $d/dump$b.txt; then
        timeout ${TESS_STAR_TIMEOUT:-5400} $R/build/kr_search_cpu $d/dump$b 7.1 2> $d/err | grep -E '^(tce|star|veto|vetoend) ' > $d/res$b \
          || echo "star $tic fail rc $? $(tail -c 150 $d/err | tr '\n' ' ')" >> $d/res$b
      fi
      cat $d/dump$b.txt $d/res$b 2>/dev/null | sed "s/\$/ band $b/"; rm -rf $d/dump$b $d/res$b $d/dump$b.txt ) >> $d/out
  done
  t2=$(date +%s)
  { cat $d/out 2>/dev/null; echo "time $tic dl_s $((t1 - t0)) search_s $((t2 - t1)) files $(ls $d/f | wc -l)"; } | sed "s/^/J$j $mode /"
  rm -rf $d
}
export -f one
nl -ba -w1 -s' ' "$JOBS" | xargs -P "$NPAR" -L1 bash -c 'one "$@"' _ >> "$OUT"
echo "shard done: jobs $(wc -l < "$JOBS"), searched ok $(grep -c ' star .* ok ' "$OUT"), skipped $(grep -c ' skip ' "$OUT")"
