#!/bin/bash
# Combined pass (docs/combined_pass.md): one Kepler target, ONE download, then the real and the inverted
# (sign-flipped) search, each on the 14 DR25 trial durations and on the extended grid (+ 18, 21, 24, 30 h).
# Usage: scripts/combined_star.sh KIC OUTDIR
# Steps:
#   1. download the star's long-cadence files once (scripts/star_common.sh download: STScI's S3 mirror, MAST fallback)
#   2. tools/export_tps.py twice from the same files: the plain table and KR_INVERT=1 (flux reflected about each
#      quarter's median BEFORE stitching: exactly the fainv10k / fainv29k flipped runs and DR25's inverted runs)
#   3. one Octave session stitches both tables (tests/octave/pilot/stitch_dump.m, unchanged; the KBonus speed shims
#      build/mex_kbonus + tests/octave/kbonus_shims are on by default, CMB_FAST_SHIMS=0 turns them off: same numbers)
#   4. tools/kr_search with KR_EXTRA_DURATIONS (default 18,21,24,30): one whitening for all 18 durations, output
#      section 1 = the 14-duration search (identical to scripts/search_star.sh), section 2 ("x " lines) = the
#      18-duration search, reusing section 1's folds wherever its masks are the same
# Results (each in scripts/search_star.sh's format: status line, search output, check lines):
#   OUTDIR/p_real/stars/KIC.txt    real, 14 durations   (what the main run / coverage stages produce)
#   OUTDIR/p_ext/stars/KIC.txt     real, 18 durations   (long-duration extension, docs/long_duration.md)
#   OUTDIR/p_flip/stars/KIC.txt    inverted, 14         (noise calibration, comparable with fainv10k / fainv29k)
#   OUTDIR/p_flipx/stars/KIC.txt   inverted, 18         (self-lensing search; calibration of p_ext)
#   OUTDIR/stars/KIC.txt           summary, written last: "status KIC ok combined ...", one "pass NAME STATUS ..."
#                                  line per pass, one "timing ..." line (download / export / stitch / search seconds)
# CMB_REDACT_REAL=1: real-pass results reduced to status/timing lines (public runners; see below).
# CMB_PASSES (default "real flip") picks the searches; CMB_EXTRA_DURATIONS="" gives section 1 only; CMB_FLIP_EXTRA (default = CMB_EXTRA_DURATIONS)
# overrides it for the inverted pass only (CMB_FLIP_EXTRA="" = no flipx).
# Env as scripts/search_star.sh: KR_GAPFILL_MODE, STOP_NEW, OCT_TIMEOUT, SEARCH_TIMEOUT, KR_THRESH, WORK_ROOT.
set -u -o pipefail
KIC=$1; OUT=$2
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE/.." || exit 2   # repo root: tools/, build/ and tests/ are used by relative path below
case "$KIC" in ''|*[!0-9]*) echo "bad KIC '$KIC'" >&2; exit 2;; esac
KIC=$((10#$KIC))
if [ -n "${KR_THRESH:-}" ] && ! [[ "$KR_THRESH" =~ ^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$ && ! "$KR_THRESH" =~ ^[0.]+([eE].*)?$ ]]; then
  echo "combined_star.sh: KR_THRESH must be a number > 0, got '$KR_THRESH'" >&2; exit 2
fi
for v in KR_INVERT KR_SCRAMBLE KR_INJECT KR_INJECT_RANDOM KR_DURATIONS KR_EXTRA_DURATIONS KR_REWHITEN; do
  [ -z "${!v:-}" ] || [ "${!v}" = 0 ] || { echo "combined_star.sh: $v is set by this script's passes, not from outside" >&2; exit 2; }
done
PASSES=$(echo "${CMB_PASSES:-real flip}" | tr ',' ' ')
EXTRA=${CMB_EXTRA_DURATIONS-18,21,24,30}
[ "${STOP_NEW:-0}" -gt 0 ] && [ "$(date +%s)" -ge "$STOP_NEW" ] && exit 99
mkdir -p "$OUT/stars" "$OUT/tmp" "$OUT/fail" "$OUT/locks"
exec 9>"$OUT/locks/$KIC.lock"
flock -n 9 || { echo "$KIC: already running in another process" >&2; exit 3; }
if [ "${FORCE:-0}" != 1 ] && [ -f "$OUT/stars/$KIC.txt" ] && awk 'NR == 1 { exit !/^status [0-9]+ ok/ }' "$OUT/stars/$KIC.txt"; then
  echo "$KIC: summary exists (FORCE=1 to rerun)" >&2; exit 0
fi
KICP=$(printf '%09d' "$KIC")
W=${WORK_ROOT:-/root/work}/$KIC
rm -rf "$W"; mkdir -p "$W/fits"
now() { date +%s.%N; }
dt() { printf '%.1f' "$(echo "$2 - $1" | bc)"; }
summ() {   # summ STATUS [lines file]: the summary, written whole (rename)
  { echo "status $KIC $1"; [ -n "${2:-}" ] && [ -f "$2" ] && cat "$2"; true; } > "$OUT/tmp/$KIC.cmb" && mv -f "$OUT/tmp/$KIC.cmb" "$OUT/stars/$KIC.txt"
}
# star_common.sh's fail(): the download failed; one summary for the star, no pass result
finish() { summ "$1"; rm -rf "$W"; }
fail() {
  { echo "== $KIC failed at $1 (pid $$, $(date -u +%FT%TZ))"; cat "$W/export.log" 2>/dev/null; } > "$OUT/fail/$KIC.log"
  finish "fail $1"; exit 1
}
# the download step of scripts/star_common.sh (same mirror, fallback, file list and timeouts), without its locking
# and result handling (this script has its own)
eval "$(sed -n '/^download() {/,/^}/p' "$HERE/star_common.sh")"
declare -F download > /dev/null || { echo "combined_star.sh: download() not found in star_common.sh" >&2; exit 2; }
rss_mb() { [ -s "$1" ] && awk '/^rss_kb/ { printf "%.0f", $2 / 1024 }' "$1" || echo "?"; }

# CMB_EQUIV_LIST=FILE (correctness gate on the rented GPUs): for the KICs in FILE, also run the unchanged
# scripts/search_star.sh four times (real; KR_INVERT=1; 14 + extra durations; both), each with its own download, no
# speed shims and KR_DUMP, into OUTDIR/p_eq{real,flip,ext,flipx}/ (dumps in .../dumps/KIC.dump); this script's own
# kr_search dumps go to OUTDIR/p_eqcmb{real,flip}/dumps/ (KIC.dump = 14 durations, KIC.x.dump = 18). The dumps must be
# byte-identical pairwise (tools/combined/equiv_check.py). Timing of these extra runs: "equiv ... secs" summary line.
EQ=0; [ -n "${CMB_EQUIV_LIST:-}" ] && [ -f "$CMB_EQUIV_LIST" ] && grep -qxF "$KIC" "$CMB_EQUIV_LIST" && EQ=1
t0=$(now)
download
t1=$(now)
# 2. tables (plain, inverted) from the same files
declare -A TBL DUMPD; names=()
for p in $PASSES; do
  case "$p" in
    real) TBL[real]=$W/table.txt; DUMPD[real]=$W/dump_real
          KR_TABLE_BIN=1 python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || fail export ;;
    flip) TBL[flip]=$W/table_inv.txt; DUMPD[flip]=$W/dump_flip
          KR_INVERT=1 KR_TABLE_BIN=1 python3 tools/export_tps.py "$W/fits" "$W/table_inv.txt" 1105 72531 "$KIC" > "$W/export_inv.log" 2>&1 \
            || { cat "$W/export_inv.log" >> "$W/export.log"; fail export-inv; } ;;
    *) echo "combined_star.sh: unknown pass '$p'" >&2; exit 2 ;;
  esac
  names+=("$p")
done
rm -rf "$W/fits"
# data span (flags only): quarters with data and the baseline in days, from the plain (or inverted) table's quarter
# and mid-time columns over cadences with data (target-gap flag column 7 = 0)
tb=${TBL[real]:-${TBL[flip]}}
dspan=$(awk '$9 >= 0 && $7 == 0 { q[$9] = 1; if (!n++) a = $3; b = $3 } END { printf "quarters %d baseline_d %.1f", length(q), (n ? b - a : 0) }' "$tb")
t2=$(now)
# 3. both stitches in one Octave session (each in its own try: one failing does not stop the other)
ev="addpath('$PWD/tests/octave/pilot');"
for p in "${names[@]}"; do
  ev="$ev disp('==CMB-STITCH-BEGIN $p'); t_=tic; try, stitch_dump('${TBL[$p]}', $KIC, '${DUMPD[$p]}'); disp(sprintf('==CMB-STITCH-END $p ok %.2f', toc(t_))); catch e_, disp(['==CMB-STITCH-END $p error ' e_.message]); end;"
done
fast=()
if [ "${CMB_FAST_SHIMS:-1}" = 1 ] && [ -f build/mex_kbonus/piecewise_robustfit_timeseries.mex ]; then
  fast=(env "KR_EXTRA_PATH=$PWD/build/mex_kbonus" "OCTAVE_PATH=$PWD/tests/octave/kbonus_shims")
fi
timeout -k 30 "${OCT_TIMEOUT:-2400}" /usr/bin/time -f "rss_kb %M" -o "$W/octave.rss" "${fast[@]}" octave-cli -q --eval "$ev" > "$W/octave.log" 2>&1
orc=$?
t3=$(now)
# 4. searches
DR25_DUR_LIST="1.50,2.00,2.50,3.00,3.50,4.50,5.00,6.00,7.50,9.00,10.50,12.00,12.50,15.00"
lines=$(mktemp)
tsearch=0; bad=""   # passes that failed or have no result file: the summary then says "fail", so the star is retried
for p in "${names[@]}"; do
  case "$p" in real) n1=real; n2=ext;; flip) n1=flip; n2=flipx;; esac
  D=${DUMPD[$p]}
  # this pass's part of the Octave log (gap-filling check lines)
  awk -v p="$p" '$0 == "==CMB-STITCH-BEGIN " p { f = 1; next } index($0, "==CMB-STITCH-END " p " ") == 1 { f = 0 } f' "$W/octave.log" > "$W/oct_$p.log"
  grep 'gapfill-check\|astro-check\|fill_short_gaps.mex\|identify_astrophysical_events.mex' "$W/oct_$p.log" > "$W/check_$p.txt"
  nchk=$(grep -c 'gapfill-check' "$W/oct_$p.log"); nbad=$(grep -c 'MISMATCH\|declined' "$W/oct_$p.log")
  ost=$(grep -m1 "^==CMB-STITCH-END $p " "$W/octave.log" | cut -d' ' -f3-)
  XP=$EXTRA; [ "$p" = flip ] && XP=${CMB_FLIP_EXTRA-$EXTRA}   # CMB_FLIP_EXTRA="" : inverted pass without the extra durations (no flipx)
  sec_names="$n1"; [ -n "$XP" ] && sec_names="$n1 $n2"
  if [ ! -f "$D/meta.txt" ] || [ "${ost%% *}" != ok ]; then   # stitch failed (or Octave died): every section of this pass fails at octave
    for nm in $sec_names; do
      mkdir -p "$OUT/p_$nm/stars" "$OUT/p_$nm/tmp" "$OUT/p_$nm/fail"
      { echo "== $KIC failed at octave (pass $nm, octave exit $orc, $(date -u +%FT%TZ))"; tail -n 60 "$W/oct_$p.log"; grep -m1 "^==CMB-STITCH-END $p " "$W/octave.log"; } > "$OUT/p_$nm/fail/$KIC.log"
      echo "status $KIC fail octave" > "$OUT/p_$nm/tmp/$KIC.txt" && mv -f "$OUT/p_$nm/tmp/$KIC.txt" "$OUT/p_$nm/stars/$KIC.txt"
      echo "pass $nm fail octave" >> "$lines"; bad="$bad $nm"
    done
    continue
  fi
  INJF=""; [ "$p" = real ] && [ -s "${TBL[real]}.inject" ] && INJF="${TBL[real]}.inject"
  ts=$(now)
  dmp=""; [ "$EQ" = 1 ] && { dmp=$OUT/p_eqcmb$p/dumps; mkdir -p "$dmp"; }
  KR_DUMP="$dmp" KR_INJ_FILE="$INJF" KR_EXTRA_DURATIONS="$XP" timeout -k 30 "${SEARCH_TIMEOUT:-1800}" /usr/bin/time -f "rss_kb %M" -o "$W/search_$p.rss" \
    ./build/kr_search "$D" ${KR_THRESH:+"$KR_THRESH"} > "$W/fold_$p.txt" 2> "$W/fold_$p.err"
  src=$?
  te=$(now); tsearch=$(echo "$tsearch + $te - $ts" | bc)
  secs=$(grep '^seconds' "$D/meta.txt" | cut -d' ' -f2-)
  for nm in $sec_names; do
    mkdir -p "$OUT/p_$nm/stars" "$OUT/p_$nm/tmp" "$OUT/p_$nm/fail"
    # section 2 without its "split" bookkeeping line (a separate 18-duration run prints none; it goes to the summary)
    if [ "$nm" = "$n1" ]; then grep -v '^x ' "$W/fold_$p.txt" > "$W/sec.txt"; else sed -n 's/^x //p' "$W/fold_$p.txt" | grep -v '^split ' > "$W/sec.txt"; fi
    if [ "$src" != 0 ]; then
      { echo "== $KIC failed at search (pass $nm, exit $src, $(date -u +%FT%TZ))"; cat "$W/fold_$p.err"; } > "$OUT/p_$nm/fail/$KIC.log"
      st="fail search"; body=/dev/null
    else
      kst=$(awk -v k="$KIC" '$1 == "star" && $2 == k { print $3 }' "$W/sec.txt")
      st=ok; [ "$kst" = ok ] || { st="fallback ${kst:-no-star-line}"; cp "$W/fold_$p.err" "$OUT/p_$nm/fail/$KIC.search.err" 2>/dev/null; }
      body=$W/sec.txt
    fi
    durlist=$DR25_DUR_LIST; [ "$nm" = "$n2" ] && durlist="$DR25_DUR_LIST,$XP"
    stl=$(printf '%s download %.1f stitch %.1f search %.1f | %s | gapfill calls %s bad %s | files %s rss_mb octave %s search %s | combined %s durations %s' \
      "$st" "$(echo "$t1 - $t0" | bc)" "$(echo "$t3 - $t1" | bc)" "$(echo "$te - $ts" | bc)" "$secs" "$nchk" "$nbad" \
      "$NFILES" "$(rss_mb "$W/octave.rss")" "$(rss_mb "$W/search_$p.rss")" "$p" "$durlist")
    # CMB_REDACT_REAL=1 (runs whose results land on a public runner / artifact, e.g. the 500-star price test): the real
    # passes keep only their status and "star" lines (timings, status) for stars not in CMB_EQUIV_LIST; no detections
    if [ "${CMB_REDACT_REAL:-0}" = 1 ] && [ "$p" = real ] && [ "$EQ" != 1 ] && [ "$body" != /dev/null ]; then
      grep -E '^(star|split) ' "$body" > "$W/sec_red.txt"; echo "redacted real-pass output (CMB_REDACT_REAL=1): $(grep -c '^tce ' "$body") tce lines removed" >> "$W/sec_red.txt"
      body=$W/sec_red.txt
    fi
    { echo "status $KIC $stl"; cat "$body"; [ -s "$W/check_$p.txt" ] && sed 's/^/check /' "$W/check_$p.txt"; true; } > "$OUT/p_$nm/tmp/$KIC.txt" \
      && mv -f "$OUT/p_$nm/tmp/$KIC.txt" "$OUT/p_$nm/stars/$KIC.txt"
    if [ "$src" = 0 ]; then
      ntce=$(awk '$1 == "tce" && $12 == 1' "$W/sec.txt" | wc -l)
      [ "${CMB_REDACT_REAL:-0}" = 1 ] && [ "$p" = real ] && [ "$EQ" != 1 ] && ntce=redacted
      sl=$(awk '$1 == "star"' "$W/sec.txt" | head -1)
      echo "pass $nm $st tce_det $ntce fold_s $(echo "$sl" | awk '{ for (i = 1; i < NF; i++) if ($i == "fold_s") print $(i + 1) }') whiten_s $(echo "$sl" | awk '{ for (i = 1; i < NF; i++) if ($i == "whiten_s") print $(i + 1) }') gpu_wait_s $(echo "$sl" | awk '{ for (i = 1; i < NF; i++) if ($i == "gpu_wait_s") print $(i + 1) }')" >> "$lines"
    else echo "pass $nm fail search" >> "$lines"; bad="$bad $nm"; fi
    [ -s "$OUT/p_$nm/stars/$KIC.txt" ] || { echo "pass $nm no-result-file" >> "$lines"; bad="$bad $nm"; }
  done
  grep -h '^x split ' "$W/fold_$p.txt" | sed "s/^x split /reuse $p /" >> "$lines"
  # Flags for detections (no effect on the search; KIC 7059987: MES 17 from two correlated red-giant dips): per detected
  # TCE of each result, f1 = largest single event / (MES x sqrt(events)) (its share of the MES sum), few = 1-2 events,
  # dom1 = MES without the largest event below threshold. Not written for redacted real passes.
  if [ "$src" = 0 ] && ! { [ "${CMB_REDACT_REAL:-0}" = 1 ] && [ "$p" = real ] && [ "$EQ" != 1 ]; }; then
    for nm in $sec_names; do
      awk -v nm="$nm" -v thr="${KR_THRESH:-7.1}" '$1 == "tce" && $12 == 1 {
        mes = $5; nev = $8; smax = $9; wo = $10; f1 = (mes > 0 && nev > 0) ? smax / (mes * sqrt(nev)) : 1
        printf "flag %s pass %d dur %s period %s mes %s events %d f1 %.3f few %d dom1 %d carried12 %d\n", nm, $3, $4, $6, mes, nev, f1,
          (nev <= 2), (wo < thr), (nev <= 2 || wo < thr || f1 >= 0.5) }' "$OUT/p_$nm/stars/$KIC.txt" >> "$lines"
    done
  fi
done
echo "data $dspan" >> "$lines"
printf 'timing download %s export %s stitch %s search %s total %s files %s octave_rss_mb %s\n' "$(dt "$t0" "$t1")" "$(dt "$t1" "$t2")" \
  "$(dt "$t2" "$t3")" "$(printf '%.1f' "$tsearch")" "$(dt "$t0" "$(now)")" "$NFILES" "$(rss_mb "$W/octave.rss")" >> "$lines"
grep '^==CMB-STITCH-END' "$W/octave.log" | sed 's/^==CMB-STITCH-END /stitch /' >> "$lines"
if [ "$EQ" = 1 ]; then
  te0=$(now); X=${EXTRA:-18,21,24,30}
  for spec in "real|" "flip|KR_INVERT=1" "ext|KR_DURATIONS=$DR25_DUR_LIST,$X" "flipx|KR_INVERT=1 KR_DURATIONS=$DR25_DUR_LIST,$X"; do
    nm=${spec%%|*}; ev=${spec#*|}; mkdir -p "$OUT/p_eq$nm/dumps"
    ( [ -n "$ev" ] && export $ev; KR_DUMP=$OUT/p_eq$nm/dumps STOP_NEW=0 FORCE=1 WORK_ROOT=${WORK_ROOT:-/root/work}/eq \
        timeout -k 30 "${STAR_TIMEOUT:-3600}" bash "$HERE/search_star.sh" "$KIC" "$OUT/p_eq$nm" > /dev/null 2>&1 )
    echo "equiv $nm $(head -1 "$OUT/p_eq$nm/stars/$KIC.txt" 2>/dev/null | cut -d' ' -f3-4)" >> "$lines"
  done
  echo "equiv secs $(dt "$te0" "$(now)")" >> "$lines"
fi
if [ -n "$bad" ]; then summ "fail passes $(echo $bad | tr ' ' ,) combined" "$lines"; rm -f "$lines"; rm -rf "$W"; exit 1; fi
summ "ok combined passes $(echo "${names[@]}" | tr ' ' ,) extra ${EXTRA:-none}" "$lines"
rm -f "$lines"; rm -rf "$W"
