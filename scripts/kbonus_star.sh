#!/bin/bash
# One KBonus background source through the unchanged TPS path of scripts/search_star.sh (export_tps.py ->
# NASA stitching in Octave -> kr_search). Stretch goal: stars nobody targeted (docs/background_stars.md).
# Usage: scripts/kbonus_star.sh PID OUTDIR   env: KB_LIST (default data/lists/kbonus_pilot.txt, lines
#   "pid gaia_source_id mast_path ..."), KB_FLUX psf|sap|auto, plus search_star.sh's (KR_THRESH, KR_INVERT, ...).
# The converted per-quarter files are kept in $KB_CACHE/<pid09>/ (default /root/kbcache) for the vetter.
KIC=$1; OUT=$2
if [ -n "${KR_THRESH:-}" ] && ! [[ "$KR_THRESH" =~ ^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$ && ! "$KR_THRESH" =~ ^[0.]+([eE].*)?$ ]]; then
  echo "kbonus_star.sh: KR_THRESH must be a number > 0, got '$KR_THRESH'" >&2; exit 2
fi
source "$(dirname "$0")/star_common.sh"
download() {   # KBonus file -> pseudo llc quarters in $W/fits (+ a copy in the vetter cache)
  local list=${KB_LIST:-data/lists/kbonus_pilot.txt} path url c
  path=$(awk -v p="$KIC" '$1 == p { print $3; exit }' "$list")
  [ -n "$path" ] || fail kb-not-in-list
  url="https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path"
  curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$W/kb.fits" "$url" \
    || curl -fsSL --retry 3 --retry-delay 5 --max-time 600 -o "$W/kb.fits" "https://archive.stsci.edu/hlsps/kbonus-bkg/$path" \
    || fail download
  c=${KB_CACHE:-/root/kbcache}/$KICP
  python3 -I tools/kbonus/kbonus_to_llc.py "$W/kb.fits" "$W/fits" "$KIC" --flux "${KB_FLUX:-auto}" > "$W/convert.log" 2>&1 || fail convert
  rm -f "$W/kb.fits"
  mkdir -p "$c" && cp "$W"/fits/*_llc.fits "$W/fits/MANIFEST" "$c/" && rm -f "$W/fits/MANIFEST"
  NFILES=$(ls "$W"/fits/*_llc.fits | wc -l); DLSRC=kbonus
}
t0=$(now)
download
t1=$(now)
python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || fail export
rm -rf "$W/fits"
timeout -k 30 "${OCT_TIMEOUT:-2400}" /usr/bin/time -f "rss_kb %M" -o "$W/octave.rss" octave-cli -q --eval \
  "addpath('$PWD/tests/octave/pilot'); stitch_dump('$W/table.txt', $KIC, '$W/dump');" > "$W/octave.log" 2>&1 || fail octave
[ -f "$W/dump/meta.txt" ] || fail octave-output
t2=$(now)
timeout -k 30 "${SEARCH_TIMEOUT:-3600}" /usr/bin/time -f "rss_kb %M" -o "$W/search.rss" ${KR_SEARCH_BIN:-./build/kr_search} "$W/dump" ${KR_THRESH:+"$KR_THRESH"} \
  > "$W/fold.txt" 2> "$W/fold.err" || fail search
t3=$(now)
st=$(awk -v k="$KIC" '$1 == "star" && $2 == k { print $3 }' "$W/fold.txt")
secs=$(grep '^seconds' "$W/dump/meta.txt" | cut -d' ' -f2-)
res=ok; [ "$st" = ok ] || { res="fallback ${st:-no-star-line}"; cp "$W/fold.err" "$OUT/fail/$KIC.search.err" 2>/dev/null; }
finish "$(printf '%s download %.1f stitch %.1f search %.1f | %s | files %s rss_mb octave %s search %s' \
  "$res" "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$(echo "$t3 - $t2" | bc)" "$secs" \
  "$NFILES" "$(rss_mb "$W/octave.rss")" "$(rss_mb "$W/search.rss")")"
