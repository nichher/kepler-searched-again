#!/bin/bash
# One star, pipeline v2: MAST light curves -> NASA TPS through quarter stitching and the first
# duration's positive-outlier haircut (Octave + the C gap-filling mex; tests/octave/pilot/stitch_dump.m)
# -> C whitening, dropout check, de-emphasis and GPU fold (tools/kr_search.cu) -> $OUT/fold.txt.
# Usage: scripts/search_star.sh KIC OUTDIR      (env: KR_GAPFILL_MODE c|check|m)
KIC=$1; OUT=$2
KICP=$(printf '%09d' "$KIC")
W=/root/work/$KIC
rm -rf "$W"; mkdir -p "$W/fits"
now() { date +%s.%N; }
append() {   # append files/lines to the shared outputs under one lock
  ( flock 9
    [ -s "$W/fold.txt" ] && cat "$W/fold.txt" >> "$OUT/fold.txt"
    [ -s "$W/check.txt" ] && cat "$W/check.txt" >> "$OUT/check.txt"
    echo "$1" >> "$OUT/status.txt"
  ) 9> "$OUT/.lock"
}
fail() {
  { echo "== $KIC failed at $1"; tail -n 60 "$W/octave.log" 2>/dev/null; cat "$W/fold.err" "$W/export.log" 2>/dev/null; } > "$OUT/fail/$KIC.log"
  rm -f "$W/fold.txt" "$W/check.txt"
  append "$KIC fail $1"
  rm -rf "$W"; exit 1
}
t0=$(now)
url=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
files=$(curl -fsSL --retry 5 --retry-delay 5 --max-time 120 "$url" | grep -o "kplr${KICP}-[0-9]*_llc.fits" | sort -u)
[ -n "$files" ] || fail download-list
for f in $files; do
  curl -fsSL --retry 5 --retry-delay 5 --max-time 300 -o "$W/fits/$f" "$url$f" || fail download
done
t1=$(now)
python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 > "$W/export.log" 2>&1 || fail export
rm -rf "$W/fits"
octave-cli -q --eval "addpath('$PWD/tests/octave/pilot'); stitch_dump('$W/table.txt', $KIC, '$W/dump');" > "$W/octave.log" 2>&1 \
  || fail octave
[ -f "$W/dump/meta.txt" ] || fail octave-output
t2=$(now)
./build/kr_search "$W/dump" > "$W/fold.txt" 2> "$W/fold.err" || fail search
grep -q '^star .* ok ' "$W/fold.txt" || cp "$W/fold.txt" "$OUT/fail/$KIC.search.txt"
t3=$(now)
secs=$(grep '^seconds' "$W/dump/meta.txt" | cut -d' ' -f2-)
grep 'gapfill-check\|fill_short_gaps.mex' "$W/octave.log" | sed "s/^/$KIC /" > "$W/check.txt"
nchk=$(grep -c 'gapfill-check' "$W/octave.log"); nbad=$(grep -c 'MISMATCH\|declined' "$W/octave.log")
line=$(printf '%s ok download %.1f stitch %.1f search %.1f | %s | gapfill calls %s bad %s' "$KIC" \
  "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$(echo "$t3 - $t2" | bc)" "$secs" "$nchk" "$nbad")
append "$line"
rm -rf "$W"
