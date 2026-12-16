#!/bin/bash
# One star, pipeline v2: MAST light curves -> NASA TPS through quarter stitching and the first
# duration's positive-outlier haircut (Octave + the C gap-filling mex; tests/octave/pilot/stitch_dump.m)
# -> C whitening, dropout check, de-emphasis, GPU fold and the multiple-planet search passes
# (tools/kr_search.cu) -> $OUT/stars/KIC.txt (format: scripts/star_common.sh).
# Usage: scripts/search_star.sh KIC OUTDIR   (env: KR_GAPFILL_MODE c|check|m, STOP_NEW, OCT_TIMEOUT, SEARCH_TIMEOUT, KR_THRESH = detection threshold, default 7.1)
KIC=$1; OUT=$2
# KR_THRESH, when set, must be a plain positive decimal number (kr_search also refuses anything else)
if [ -n "${KR_THRESH:-}" ] && ! [[ "$KR_THRESH" =~ ^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$ && ! "$KR_THRESH" =~ ^[0.]+([eE].*)?$ ]]; then
  echo "search_star.sh: KR_THRESH must be a number > 0, got '$KR_THRESH'" >&2; exit 2
fi
source "$(dirname "$0")/star_common.sh"
t0=$(now)
download
t1=$(now)
python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || fail export
rm -rf "$W/fits"
timeout -k 30 "${OCT_TIMEOUT:-2400}" /usr/bin/time -f "rss_kb %M" -o "$W/octave.rss" octave-cli -q --eval \
  "addpath('$PWD/tests/octave/pilot'); stitch_dump('$W/table.txt', $KIC, '$W/dump');" > "$W/octave.log" 2>&1 || fail octave
[ -f "$W/dump/meta.txt" ] || fail octave-output
t2=$(now)
# injection runs: kr_search also reports each injection's expected (whitened) and measured MES (injmes lines)
INJF=""; [ -s "$W/table.txt.inject" ] && INJF="$W/table.txt.inject"
KR_INJ_FILE="$INJF" timeout -k 30 "${SEARCH_TIMEOUT:-1800}" /usr/bin/time -f "rss_kb %M" -o "$W/search.rss" ./build/kr_search "$W/dump" ${KR_THRESH:+"$KR_THRESH"} \
  > "$W/fold.txt" 2> "$W/fold.err" || fail search
[ -s "$W/table.txt.inject" ] && cat "$W/table.txt.inject" >> "$W/fold.txt"   # injection tests: "inj kic P t0 depth dur"
t3=$(now)
st=$(awk -v k="$KIC" '$1 == "star" && $2 == k { print $3 }' "$W/fold.txt")
grep 'gapfill-check\|astro-check\|fill_short_gaps.mex\|identify_astrophysical_events.mex' "$W/octave.log" > "$W/check.txt"
nchk=$(grep -c 'gapfill-check' "$W/octave.log"); nbad=$(grep -c 'MISMATCH\|declined' "$W/octave.log")
secs=$(grep '^seconds' "$W/dump/meta.txt" | cut -d' ' -f2-)
res=ok; [ "$st" = ok ] || { res="fallback ${st:-no-star-line}"; cp "$W/fold.err" "$OUT/fail/$KIC.search.err" 2>/dev/null; }
finish "$(printf '%s download %.1f stitch %.1f search %.1f | %s | gapfill calls %s bad %s | files %s rss_mb octave %s search %s' \
  "$res" "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$(echo "$t3 - $t2" | bc)" "$secs" "$nchk" "$nbad" \
  "$NFILES" "$(rss_mb "$W/octave.rss")" "$(rss_mb "$W/search.rss")")"
