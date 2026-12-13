# Shared by scripts/search_star.sh (pipeline v2) and scripts/pilot_star.sh (v1); source it with
# KIC and OUT set. Every star ends in exactly one result file, $OUT/stars/KIC.txt, written in
# $OUT/tmp and renamed into place, so a file that exists is complete:
#   status KIC ok|fail|fallback ...     (first line)
#   fold / peak / tce / best / star     (the search's output; kept for fallback, dropped for fail)
#   check ...                           (gap-filling check lines from the Octave log)
# Exit 99 (no file) = not started because STOP_NEW has passed.
set -o pipefail
case "$KIC" in ''|*[!0-9]*) echo "bad KIC '$KIC'" >&2; exit 2;; esac
KIC=$((10#$KIC))
[ "${STOP_NEW:-0}" -gt 0 ] && [ "$(date +%s)" -ge "$STOP_NEW" ] && exit 99
KICP=$(printf '%09d' "$KIC")
W=/root/work/$KIC
rm -rf "$W"; mkdir -p "$W/fits" "$OUT/stars" "$OUT/tmp" "$OUT/fail"
now() { date +%s.%N; }
finish() {   # finish "STATUS ...": write the result file whole, then clean up
  { echo "status $KIC $1"; [ -s "$W/fold.txt" ] && cat "$W/fold.txt"
    [ -s "$W/check.txt" ] && sed 's/^/check /' "$W/check.txt"; true; } > "$OUT/tmp/$KIC.txt" \
    && mv -f "$OUT/tmp/$KIC.txt" "$OUT/stars/$KIC.txt" || { echo "$KIC: cannot write the result file" >&2; exit 1; }
  rm -rf "$W"
}
fail() {     # fail STAGE: keep a log, record the failure, no search output
  { echo "== $KIC failed at $1"; tail -n 60 "$W/octave.log" 2>/dev/null; cat "$W/fold.err" "$W/export.log" 2>/dev/null; } > "$OUT/fail/$KIC.log"
  rm -f "$W/fold.txt" "$W/check.txt"
  finish "fail $1"; exit 1
}
download() { # MAST long-cadence light curves of $KIC into $W/fits; sets NFILES
  local url=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/ f
  curl -fsSL --retry 5 --retry-delay 5 --max-time 120 -o "$W/listing.html" "$url" || fail download-list
  grep -qi '</html>' "$W/listing.html" || fail download-list-truncated
  local files; files=$(grep -o "kplr${KICP}-[0-9]*_llc.fits" "$W/listing.html" | sort -u)
  [ -n "$files" ] || fail download-list-empty
  NFILES=0; local tdl=$(date +%s)
  for f in $files; do
    curl -fsSL --retry 5 --retry-delay 5 --max-time 300 -o "$W/fits/$f" "$url$f" || fail download
    NFILES=$((NFILES + 1))
    [ $(( $(date +%s) - tdl )) -lt "${DL_TIMEOUT:-1800}" ] || fail download-slow
  done
}
rss_mb() { [ -s "$1" ] && awk '/^rss_kb/ { printf "%.0f", $2 / 1024 }' "$1" || echo "?"; }
