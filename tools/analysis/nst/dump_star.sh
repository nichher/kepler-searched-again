#!/bin/bash
# Null signal templates, step 1: one star's fold inputs (de-emphasised corr / norm^2 for every trial
# duration), exactly as the search folds them: MAST light curves -> tools/export_tps.py -> NASA's quarter
# stitching (tests/octave/pilot/stitch_dump.m) -> kr_search (CPU build) with KR_DUMP_FOLD and no fold.
# Usage: tools/analysis/nst/dump_star.sh KIC OUTDIR    -> OUTDIR/KIC/{meta.txt,durations.f64,dNN_corr.f32,dNN_norm.f32}
# env: KR_INVERT=1 (flipped light curve), KR_INJECT='P,t0,depth,dur' etc. are passed to export_tps.py unchanged;
#      KR_SEARCH_CPU (default build/kr_search_cpu); WORK_ROOT (default $TMPDIR or /tmp).
set -euo pipefail
# production Octave settings (scripts/pilot_pod_run.sh): identical results, faster
export KR_FAST_MEX=${KR_FAST_MEX:-1} KR_GAPFILL_MEX=${KR_GAPFILL_MEX:-1} KR_GAPFILL_MODE=${KR_GAPFILL_MODE:-c}
KIC=$((10#$1)); OUTD=$2
ROOT=$(cd "$(dirname "$0")/../../.." && pwd); cd "$ROOT"
KRS=${KR_SEARCH_CPU:-$ROOT/build/kr_search_cpu}
KICP=$(printf '%09d' "$KIC")
DEST=$OUTD/$KIC
[ -s "$DEST/meta.txt" ] && [ -s "$DEST/d01_corr.f32" ] && { echo "$KIC: dump exists"; exit 0; }
W=${WORK_ROOT:-${TMPDIR:-/tmp}}/nstw_${KIC}_$$; rm -rf "$W"; mkdir -p "$W/fits"
trap 'rm -rf "$W"' EXIT
if [ "${NST_KBONUS:-0}" = 1 ]; then
  # KBonus background source (pid instead of KIC): the search's own KBonus download + conversion
  # (scripts/kbonus_download.sh; may export KR_MAX_PERIOD / KR_PASSES as the KBonus run did). env KB_LIST, KB_FLUX.
  export KB_LIST=${KB_LIST:-data/lists/kbonus_full.txt} KB_CACHE=${KB_CACHE:-none}
  fail() { echo "$KIC: kbonus download failed at $1" >&2; exit 1; }
  set +u; source scripts/kbonus_download.sh; download || true; set -u   # its last test returns 1
else
s3=https://stpubdata.s3.amazonaws.com; pre=kepler/public/lightcurves/${KICP:0:4}/$KICP/
mast=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
files=""
if curl -fsSL --retry 4 --retry-delay 3 --max-time 60 -o "$W/l.xml" "$s3/?list-type=2&prefix=$pre"; then
  files=$(grep -o "<Key>${pre}kplr${KICP}-[0-9]*_llc.fits</Key>" "$W/l.xml" | sed -E 's#</?Key>##g; s#.*/##' | sort -u || true)
fi
src=s3
if [ -z "$files" ]; then
  src=mast; curl -fsSL --retry 5 --retry-delay 5 --max-time 120 -o "$W/l.html" "$mast"
  files=$(grep -o "kplr${KICP}-[0-9]*_llc.fits" "$W/l.html" | sort -u)
fi
[ -n "$files" ] || { echo "$KIC: no light curves" >&2; exit 1; }
for f in $files; do
  if [ $src = s3 ]; then curl -fsSL --retry 5 --retry-delay 3 --max-time 300 -o "$W/fits/$f" "$s3/$pre$f" || curl -fsSL --retry 5 --max-time 300 -o "$W/fits/$f" "$mast$f"
  else curl -fsSL --retry 5 --retry-delay 5 --max-time 300 -o "$W/fits/$f" "$mast$f"; fi
done
fi
python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || { cat "$W/export.log" >&2; exit 1; }
rm -rf "$W/fits"
timeout -k 30 "${OCT_TIMEOUT:-2400}" octave-cli -q --eval \
  "addpath('$ROOT/tests/octave/pilot'); stitch_dump('$W/table.txt', $KIC, '$W/dump');" > "$W/octave.log" 2>&1 || { tail -30 "$W/octave.log" >&2; exit 1; }
[ -f "$W/dump/meta.txt" ] || { echo "$KIC: no stitch output" >&2; exit 1; }
# NST_FULLFOLD=1: also run the full search (first pass only) to get the star's strongest detection
if [ "${NST_FULLFOLD:-0}" = 1 ]; then
  KR_PASSES=1 KR_DUMP_FOLD="$W/fold" "$KRS" "$W/dump" > "$W/fold.txt" 2> "$W/fold.err" || true
else
  KR_NO_FOLD=1 KR_DUMP_FOLD="$W/fold" "$KRS" "$W/dump" > "$W/fold.txt" 2> "$W/fold.err" || true
fi
grep -qE "^star $KIC (ok|no-fold)" "$W/fold.txt" || { echo "$KIC: kr_search status: $(grep '^star' "$W/fold.txt" || echo none)" >&2; cat "$W/fold.err" >&2; }
mkdir -p "$DEST.part"
cp "$W/dump/meta.txt" "$W/dump/durations.f64" "$DEST.part/"
cp "$W"/fold/d*_corr.f32 "$W"/fold/d*_norm.f32 "$DEST.part/"
grep '^star\|^fold\|^tce\|^best' "$W/fold.txt" > "$DEST.part/kr_status.txt" || true
[ -n "${KR_MAX_PERIOD:-}" ] && echo "max_period_d $KR_MAX_PERIOD" > "$DEST.part/nst_env.txt"
[ -s "$W/table.txt.inject" ] && cp "$W/table.txt.inject" "$DEST.part/inject.txt" || true
rm -rf "$DEST"; mv "$DEST.part" "$DEST"
echo "$KIC: dump ok ($(ls "$DEST" | wc -l) files)"
