#!/bin/bash
# Big background-star run (docs/bigrun_plan.md): ONE download of a KBonus source, then every search pass on the
# same converted light curve, then CPU add-ons, so a source is fetched once for the whole calibrated set.
# Usage: scripts/bigrun_star.sh PID OUTDIR
# Passes (BR_PASSES, default "normal flip scramble inject"), each the unchanged scripts/search_star.sh with the
# cached light curve as its download step (scripts/bigrun_cached.sh):
#   normal   -> OUTDIR/p_normal/stars/PID.txt
#   flip     -> OUTDIR/p_flip/...      KR_INVERT=1 (DR25-style inverted false-alarm control)
#   scramble -> OUTDIR/p_scramble/...  KR_SCRAMBLE=1 (season-preserving year scramble)
#   inject   -> OUTDIR/p_inject/...    KR_INJECT_RANDOM=1, only for 1 source in BR_INJ_MOD (default 4 = 25 %),
#                                      chosen by cksum(PID) so the selection is reproducible
# Search grid: BR_LONGDUR=1 (default) adds 18, 21, 24, 30 h to DR25's 14 trial durations (KR_DURATIONS;
#   docs/extensions_longdur.md on branch stretch-ext). P max, minimum transit count and threshold are untouched.
# Add-ons (CPU, on the cached light curve, after the passes):
#   BR_ANOM=1 (default)   anomaly / weirdness features -> OUTDIR/anom/PID.json (tools/bigrun/anom_addon.py)
#   BR_SINGLE=0 (default) single/double-transit pass (tools/bigrun/single_addon.sh): OFF, its pilot did not validate
# Summary: OUTDIR/stars/PID.txt, first line "status PID ok|fail ...", one "pass NAME STATUS..." line per pass,
#   so the pod runner's retry and batching logic works unchanged. Cache: BR_CACHE/<pid09>/ is kept only when a pass
#   has a detection at MES >= BR_KEEP_MES (default 7.1), for on-machine vetting; otherwise deleted.
set -u -o pipefail
PID=$1; OUT=$2
case "$PID" in ''|*[!0-9]*) echo "bad PID '$PID'" >&2; exit 2;; esac
PID=$((10#$PID)); P9=$(printf '%09d' "$PID")
[ "${STOP_NEW:-0}" -gt 0 ] && [ "$(date +%s)" -ge "$STOP_NEW" ] && exit 99
HERE=$(cd "$(dirname "$0")" && pwd)
CACHE=${BR_CACHE:-/root/brcache}; C=$CACHE/$P9
mkdir -p "$OUT/stars" "$OUT/tmp" "$OUT/fail" "$CACHE"
# A complete summary ends the source. A summary with an unfinished pass, or a transient download / convert failure,
# is redone: passes whose result already exists are skipped by search_star.sh's own check (no rework on this machine).
if [ "${FORCE:-0}" != 1 ] && [ -f "$OUT/stars/$PID.txt" ] \
   && ! grep -qE '^pass [a-z]+ (no-result|not-started)' "$OUT/stars/$PID.txt" \
   && ! grep -qE '^status [0-9]+ fail (download|convert)' "$OUT/stars/$PID.txt"; then
  echo "$PID: summary exists" >&2; exit 0
fi
now() { date +%s.%N; }
summ() {   # summ STATUS [extra lines file]: write the summary whole
  { echo "status $PID $1"; [ -n "${2:-}" ] && cat "$2"; true; } > "$OUT/tmp/$PID.bigrun" && mv -f "$OUT/tmp/$PID.bigrun" "$OUT/stars/$PID.txt"
}
PASSES=$(echo "${BR_PASSES:-normal flip scramble inject}" | tr "," " ")   # commas allowed (POD_ENV is split on spaces)
INJ_MOD=${BR_INJ_MOD:-4}
inject_sel=0; [ $(( $(printf '%s' "$PID" | cksum | cut -d' ' -f1) % INJ_MOD )) = 0 ] && inject_sel=1

# 1. one download + conversion into the cache (same steps and gates as scripts/kbonus_download.sh)
t0=$(now)
if [ ! -s "$C/MANIFEST" ]; then
  rm -rf "$C"; mkdir -p "$C"
  path=$(awk -v p="$PID" '$1 == p { print $3; exit }' "${KB_LIST:-data/lists/kbonus_pilot.txt}")
  if [ -z "$path" ]; then rm -rf "$C"; summ "fail kb-not-in-list"; exit 1; fi
  if ! { curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$C/kb.fits" \
           "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" \
         || curl -fsSL --retry 3 --retry-delay 5 --max-time 600 -o "$C/kb.fits" "https://archive.stsci.edu/hlsps/kbonus-bkg/$path"; }; then
    rm -rf "$C"; summ "fail download"; exit 1
  fi
  crc=0
  python3 tools/kbonus/kbonus_to_llc.py "$C/kb.fits" "$C" "$PID" --flux "${KB_FLUX:-flat}" \
    --min-psffrac "${KB_MIN_PSFFRAC:-0.5}" --min-quarters "${KB_MIN_QUARTERS:-2}" > "$C/convert.log" 2>&1 || crc=$?
  rm -f "$C/kb.fits"
  if [ "$crc" = 3 ]; then rm -rf "$C"; summ "fail kb-few-good-quarters"; exit 0; fi
  if [ "$crc" != 0 ]; then cp "$C/convert.log" "$OUT/fail/$PID.convert.log" 2>/dev/null; rm -rf "$C"; summ "fail convert"; exit 1; fi
  awk '/^good quarters/ { print $3 }' "$C/convert.log" > "$C/GOODQ"
  echo "${KB_FLUX:-flat}" > "$C/KBFLUX"
fi
t1=$(now)

# 2. passes, each on the cached light curve
export KR_DOWNLOAD_HOOK=$HERE/bigrun_cached.sh BR_CACHE=$CACHE
DR25_DURS="1.5,2,2.5,3,3.5,4.5,5,6,7.5,9,10.5,12,12.5,15"
[ "${BR_LONGDUR:-1}" = 1 ] && export KR_DURATIONS="$DR25_DURS,18,21,24,30"
lines=$(mktemp); keep=0
for p in $PASSES; do
  envs=()
  case "$p" in
    normal) ;;
    flip) envs=(KR_INVERT=1) ;;
    scramble) envs=(KR_SCRAMBLE=1) ;;
    inject)
      [ "$inject_sel" = 1 ] || { echo "pass inject not-selected" >> "$lines"; continue; }
      envs=(KR_INJECT_RANDOM=1 "KR_INJ_PMIN=${BR_INJ_PMIN:-0.5}" "KR_INJ_PMAX=${BR_INJ_PMAX:-30}" "KR_INJ_MES=${BR_INJ_MES:-5.5,12}") ;;
    *) echo "pass $p unknown" >> "$lines"; continue ;;
  esac
  [ "${STOP_NEW:-0}" -gt 0 ] && [ "$(date +%s)" -ge "$STOP_NEW" ] && { echo "pass $p not-started stop-new" >> "$lines"; continue; }
  tp=$(now)
  env "${envs[@]}" STOP_NEW=0 bash "$HERE/search_star.sh" "$PID" "$OUT/p_$p" > /dev/null 2>&1
  r="$OUT/p_$p/stars/$PID.txt"
  st=$(head -1 "$r" 2>/dev/null | cut -d' ' -f3- | cut -c1-160)
  printf 'pass %s %s secs %.1f\n' "$p" "${st:-no-result}" "$(echo "$(now) - $tp" | bc)" >> "$lines"
  # keep the cache for vetting when any detection the search acted on reaches BR_KEEP_MES
  [ -f "$r" ] && awk -v m="${BR_KEEP_MES:-7.1}" '$1 == "tce" && $5 + 0 >= m { f = 1 } END { exit !f }' "$r" && keep=1
done
t2=$(now)

# 3. CPU add-ons on the same light curve
if [ "${BR_ANOM:-1}" = 1 ]; then
  mkdir -p "$OUT/anom"
  ta=$(now)
  timeout 600 python3 tools/bigrun/anom_addon.py "$C" "$PID" "$OUT/anom/$PID.json" > /dev/null 2>"$OUT/tmp/$PID.anom.err" \
    && echo "addon anom ok secs $(printf '%.1f' "$(echo "$(now) - $ta" | bc)")" >> "$lines" \
    || { echo "addon anom fail" >> "$lines"; mv -f "$OUT/tmp/$PID.anom.err" "$OUT/fail/$PID.anom.err" 2>/dev/null; }
  rm -f "$OUT/tmp/$PID.anom.err"
fi
if [ "${BR_SINGLE:-0}" = 1 ]; then
  mkdir -p "$OUT/single"
  timeout 600 bash tools/bigrun/single_addon.sh "$C" "$PID" "$OUT/single/$PID.txt" > /dev/null 2>&1 \
    && echo "addon single ok" >> "$lines" || echo "addon single fail" >> "$lines"
fi
printf 'timing download %.1f passes %.1f addons %.1f\n' "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$(echo "$(now) - $t2" | bc)" >> "$lines"
[ "$keep" = 1 ] || [ "${BR_KEEP_CACHE:-0}" = 1 ] || rm -rf "$C"
summ "ok bigrun passes $(echo $PASSES | tr ' ' ,) inject_sel $inject_sel longdur ${BR_LONGDUR:-1}" "$lines"
rm -f "$lines"
