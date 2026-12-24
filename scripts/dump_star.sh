#!/bin/bash
# One star: light curves -> NASA quarter stitching (Octave) -> whitened single-event series, no fold.
# Usage: scripts/dump_star.sh KIC MODE OUTDIR   MODE: inv | scr | real   -> OUTDIR/{d0?_corr,d0?_norm}.f32, t0.txt
set -u -o pipefail
KIC=$((10#$1)); MODE=$2; DEST=$3; HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE/.."
KICP=$(printf '%09d' "$KIC"); W=${WORK_ROOT:?}/$KIC.$MODE; rm -rf "$W"; mkdir -p "$W/fits" "$DEST"
fail() { echo "fail $1" >&2; tail -n 15 "$W/octave.log" "$W/export.log" "$W/fold.err" >&2 2>/dev/null; rm -rf "$W"; exit 1; }
eval "$(sed -n '/^download() {/,/^}/p' "$HERE/star_common.sh")"
if [ -n "${FITS_KEEP:-}" ] && ls "$FITS_KEEP/$KICP"/*_llc.fits > /dev/null 2>&1; then cp "$FITS_KEEP/$KICP"/*_llc.fits "$W/fits/"
else download; [ -n "${FITS_KEEP:-}" ] && mkdir -p "$FITS_KEEP/$KICP" && cp "$W/fits"/*.fits "$FITS_KEEP/$KICP/"; fi
V=(); [ "$MODE" = inv ] && V=(KR_INVERT=1); [ "$MODE" = scr ] && V=(KR_SCRAMBLE=1)
env "${V[@]}" KR_TABLE_BIN=1 python3 "${EXPORT:-tools/export_tps.py}" "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || fail export
rm -rf "$W/fits"
fast=(); [ -f build/mex_kbonus/piecewise_robustfit_timeseries.mex ] && fast=(env "KR_EXTRA_PATH=$PWD/build/mex_kbonus" "OCTAVE_PATH=$PWD/tests/octave/kbonus_shims")
KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=c OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout -k 30 2400 "${fast[@]}" octave-cli -q --eval \
  "addpath('$PWD/tests/octave/pilot'); stitch_dump('$W/table.txt', $KIC, '$W/dump');" > "$W/octave.log" 2>&1 || fail octave
[ -f "$W/dump/meta.txt" ] || fail octave-output
KR_DUMP_FOLD="$DEST" KR_DURATIONS=2.5,4.5,7.5 KR_NO_FOLD=1 KR_GPU_LOCK_DIR=none OMP_NUM_THREADS=1 timeout -k 30 1800 ./build/kr_search "$W/dump" > "$W/fold.txt" 2> "$W/fold.err" || fail search
awk '$1 == "t0start_mjd" { printf "%.8f\n", $2 - 54832.5 }' "$W/dump/meta.txt" > "$DEST/t0.txt"
[ "$(ls "$DEST"/d0[123]_corr.f32 "$DEST"/d0[123]_norm.f32 2>/dev/null | wc -l)" = 6 ] || fail "dump-incomplete"
[ -n "${KEEP_META:-}" ] && cp "$W/dump/meta.txt" "$W/fold.txt" "$DEST/"
rm -rf "$W"
