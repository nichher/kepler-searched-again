#!/bin/bash
# One star, short cadence (docs/short_cadence.md): MAST 1-minute light curves (kplr<KIC>-*_slc.fits)
# -> tools/sc/sc_dump.py (per-month normalisation and slow-trend removal, 2-minute bins, gaps filled and
# de-emphasised; months split into blocks at long gaps) -> tools/kr_search.cu on each block, with the
# short-period settings from the environment (KR_MIN_PERIOD, KR_MAX_PERIOD, KR_DUTY_MAX, KR_DURATIONS,
# KR_PASSES) -> $OUT/stars/KIC.txt (format: scripts/star_common.sh). Each block's search output follows a
# line "block bNN months NCAD SPAN_D T0_BKJD QUARTERS".
# Usage: scripts/sc_star.sh KIC OUTDIR   (env: SC_BIN, SC_MAX_GAP_D, SC_MAX_SPAN_D, SEARCH_TIMEOUT, KR_THRESH)
KIC=$1; OUT=$2
source "$(dirname "$0")/star_common.sh"
download() {   # short-cadence files of $KIC into $W/fits (S3 mirror of MAST; MAST fallback)
  local s3=https://stpubdata.s3.amazonaws.com mast=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
  local pre=kepler/public/lightcurves/${KICP:0:4}/$KICP/ files="" f
  DLSRC=s3
  if curl -fsSL --retry 4 --retry-delay 3 --max-time 60 -o "$W/listing.xml" "$s3/?list-type=2&prefix=$pre" \
     && grep -q '<IsTruncated>false</IsTruncated>' "$W/listing.xml"; then
    files=$(grep -o "<Key>${pre}kplr${KICP}-[0-9]*_slc.fits</Key>" "$W/listing.xml" | sed -E 's#</?Key>##g; s#.*/##' | sort -u)
  fi
  if [ -z "$files" ]; then
    DLSRC=mast
    curl -fsSL --retry 5 --retry-delay 5 --max-time 120 -o "$W/listing.html" "$mast" || fail download-list
    files=$(grep -o "kplr${KICP}-[0-9]*_slc.fits" "$W/listing.html" | sort -u)
  fi
  [ -n "$files" ] || fail download-list-empty
  NFILES=0; local tdl=$(date +%s)
  for f in $files; do
    curl -fsSL --retry 5 --retry-delay 3 --max-time 300 -o "$W/fits/$f" "$s3/$pre$f" \
      || curl -fsSL --retry 5 --retry-delay 5 --max-time 300 -o "$W/fits/$f" "$mast$f" || fail download
    NFILES=$((NFILES + 1))
    [ $(( $(date +%s) - tdl )) -lt "${DL_TIMEOUT:-1800}" ] || fail download-slow
  done
}
t0=$(now)
download
t1=$(now)
python3 tools/sc/sc_dump.py "$W/fits" "$W/dump" "$KIC" > "$W/export.log" 2>&1 || fail sc-dump
rm -rf "$W/fits"
t2=$(now)
: > "$W/fold.txt"; nb=0; nok=0
while read -r b months ncad span rest; do
  nb=$((nb + 1))
  echo "block $b $months $ncad $span $rest" >> "$W/fold.txt"
  timeout -k 30 "${SEARCH_TIMEOUT:-3600}" ./build/kr_search "$W/dump/$b" ${KR_THRESH:+"$KR_THRESH"} > "$W/fold_$b.txt" 2>> "$W/fold.err"
  cat "$W/fold_$b.txt" >> "$W/fold.txt"
  grep -q "^star $KIC ok" "$W/fold_$b.txt" && nok=$((nok + 1))
done < "$W/dump/blocks.txt"
t3=$(now)
[ "$nb" -gt 0 ] || fail sc-no-blocks
res=ok; [ "$nok" = "$nb" ] || { res="partial blocks_ok $nok of $nb"; cp "$W/fold.err" "$OUT/fail/$KIC.search.err" 2>/dev/null; }
[ "$nok" = 0 ] && fail search
finish "$(printf '%s download %.1f dump %.1f search %.1f | blocks %s | files %s' "$res" \
  "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$(echo "$t3 - $t2" | bc)" "$nb" "$NFILES")"
