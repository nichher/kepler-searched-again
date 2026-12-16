#!/bin/bash
# One star, pipeline v1: MAST light curves -> NASA TPS up to the fold inputs (Octave, with the C
# gap-filling mex; tests/octave/pilot/prefold_dump.m) -> GPU fold (tools/fold_star.cu)
# -> $OUT/stars/KIC.txt (format: scripts/star_common.sh).
# Usage: scripts/pilot_star.sh KIC OUTDIR   (env: KR_GAPFILL_MODE c|check|m, STOP_NEW, OCT_TIMEOUT)
KIC=$1; OUT=$2
source "$(dirname "$0")/star_common.sh"
t0=$(now)
download
t1=$(now)
python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || fail export
rm -rf "$W/fits"
timeout -k 30 "${OCT_TIMEOUT:-5400}" /usr/bin/time -f "rss_kb %M" -o "$W/octave.rss" octave-cli -q --eval \
  "addpath('$PWD/tests/octave/pilot'); prefold_dump('$W/table.txt', $KIC, '$W/dump');" > "$W/octave.log" 2>&1 || fail octave
[ -f "$W/dump/meta.txt" ] || fail octave-output
t2=$(now)
timeout -k 30 1800 ./build/fold_star "$W/dump" > "$W/fold.txt" 2> "$W/fold.err" || fail fold
t3=$(now)
grep 'gapfill-check\|astro-check\|fill_short_gaps.mex\|identify_astrophysical_events.mex' "$W/octave.log" > "$W/check.txt"
nchk=$(grep -c 'gapfill-check' "$W/octave.log"); nbad=$(grep -c 'MISMATCH\|declined' "$W/octave.log")
secs=$(grep '^seconds' "$W/dump/meta.txt" | cut -d' ' -f2-)
finish "$(printf 'ok download %.1f prefold %.1f fold %.1f | %s | gapfill calls %s bad %s | files %s rss_mb octave %s' \
  "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$(echo "$t3 - $t2" | bc)" "$secs" "$nchk" "$nbad" \
  "$NFILES" "$(rss_mb "$W/octave.rss")")"
