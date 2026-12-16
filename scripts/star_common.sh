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
mkdir -p "$OUT/stars" "$OUT/tmp" "$OUT/fail" "$OUT/locks"
# One run per KIC at a time (two runs would share the work folder and result names): hold a lock for the
# whole script; a second run of the same KIC exits 3 without touching anything.
exec 9>"$OUT/locks/$KIC.lock"
flock -n 9 || { echo "$KIC: already running in another process" >&2; exit 3; }
# A finished ok/partial result is kept: a rerun (diagnostics) must set FORCE=1 to replace it.
if [ "${FORCE:-0}" != 1 ] && [ -f "$OUT/stars/$KIC.txt" ] && head -1 "$OUT/stars/$KIC.txt" | grep -qE '^status [0-9]+ (ok|partial)'; then
  echo "$KIC: result exists (FORCE=1 to rerun)" >&2; exit 0
fi
W=${WORK_ROOT:-/root/work}/$KIC
rm -rf "$W"; mkdir -p "$W/fits"
now() { date +%s.%N; }
finish() {   # finish "STATUS ...": write the result file whole, then clean up
  { echo "status $KIC $1"; [ -s "$W/fold.txt" ] && cat "$W/fold.txt"
    [ -s "$W/check.txt" ] && sed 's/^/check /' "$W/check.txt"; true; } > "$OUT/tmp/$KIC.txt" \
    && mv -f "$OUT/tmp/$KIC.txt" "$OUT/stars/$KIC.txt" || { echo "$KIC: cannot write the result file" >&2; exit 1; }
  rm -rf "$W"
}
fail() {     # fail STAGE: keep a log, record the failure, no search output
  { echo "== $KIC failed at $1 (pid $$, $(date -u +%FT%TZ))"; tail -n 60 "$W/octave.log" 2>/dev/null; cat "$W/fold.err" "$W/export.log" 2>/dev/null; } > "$OUT/fail/$KIC.log"
  rm -f "$W/fold.txt" "$W/check.txt"
  finish "fail $1"; exit 1
}
download() { # long-cadence light curves of $KIC into $W/fits; sets NFILES and DLSRC
  # Primary: STScI's public AWS mirror of MAST (s3://stpubdata, same files, built for bulk access);
  # fallback: MAST's web archive. The file list is all kplr<KIC>-<stamp>_llc.fits of the star.
  local s3=https://stpubdata.s3.amazonaws.com mast=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
  local pre=kepler/public/lightcurves/${KICP:0:4}/$KICP/ files="" f base
  DLSRC=s3
  if curl -fsSL --retry 4 --retry-delay 3 --max-time 60 -o "$W/listing.xml" "$s3/?list-type=2&prefix=$pre" \
     && grep -q '<IsTruncated>false</IsTruncated>' "$W/listing.xml"; then
    files=$(grep -o "<Key>${pre}kplr${KICP}-[0-9]*_llc.fits</Key>" "$W/listing.xml" | sed -E 's#</?Key>##g; s#.*/##' | sort -u)
  fi
  if [ -z "$files" ]; then
    DLSRC=mast
    curl -fsSL --retry 5 --retry-delay 5 --max-time 120 -o "$W/listing.html" "$mast" || fail download-list
    grep -qi '</html>' "$W/listing.html" || fail download-list-truncated
    files=$(grep -o "kplr${KICP}-[0-9]*_llc.fits" "$W/listing.html" | sort -u)
  fi
  [ -n "$files" ] || fail download-list-empty
  NFILES=0; local tdl=$(date +%s)
  for f in $files; do
    if [ "$DLSRC" = s3 ]; then
      curl -fsSL --retry 5 --retry-delay 3 --max-time 300 -o "$W/fits/$f" "$s3/$pre$f" \
        || curl -fsSL --retry 5 --retry-delay 5 --max-time 300 -o "$W/fits/$f" "$mast$f" || fail download
    else
      curl -fsSL --retry 5 --retry-delay 5 --max-time 300 -o "$W/fits/$f" "$mast$f" || fail download
    fi
    NFILES=$((NFILES + 1))
    [ $(( $(date +%s) - tdl )) -lt "${DL_TIMEOUT:-1800}" ] || fail download-slow
  done
}
rss_mb() { [ -s "$1" ] && awk '/^rss_kb/ { printf "%.0f", $2 / 1024 }' "$1" || echo "?"; }
# Other light-curve sources (opt-in): KR_DOWNLOAD_HOOK names a file that redefines download() with the same
# contract (quarter files shaped like Kepler llc files in $W/fits; sets NFILES and DLSRC), e.g.
# scripts/kbonus_download.sh for KBonus background sources. Unset: MAST Kepler light curves as above.
if [ -n "${KR_DOWNLOAD_HOOK:-}" ]; then source "$KR_DOWNLOAD_HOOK" || fail download-hook; fi
