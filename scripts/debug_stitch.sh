#!/usr/bin/env bash
# NASA's quarter stitching on one star, with a non-finite check after each step.
# Usage: scripts/debug_stitch.sh <kepler id> [fits dir]
set -euo pipefail
cd "$(dirname "$0")/.."
KIC=${1:?kepler id}; KICP=$(printf '%09d' "$KIC")
OUT=build/debug-stitch/$KIC; mkdir -p "$OUT"
DIR=${2:-$OUT/fits}
if [ ! -d "$DIR" ] || [ -z "$(ls "$DIR"/*_llc.fits 2>/dev/null)" ]; then
  mkdir -p "$DIR"
  url=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
  for f in $(curl -fsSL "$url" | grep -o "kplr${KICP}-[0-9]*_llc.fits" | sort -u); do curl -fsSL -o "$DIR/$f" "$url$f"; done
fi
NASA=$(realpath "${KEPLER_PIPELINE:-third_party/kepler-pipeline}"); export KEPLER_PIPELINE=$NASA
export KR_DBG_OUT=$PWD/$OUT
python3 tools/export_tps.py "$DIR" "$OUT/table.txt" 1105 72531
cat > "$OUT/run.m" <<M
addpath('$PWD/tests/octave/gate3b'); addpath('$PWD/tests/octave/debug');
pkg load statistics
s = make_tps_input('$OUT/table.txt', '$NASA/parameters/tps_dv/Q01-to-Q17_TPS_PID_12605_pipeline_report.txt', $KIC);
save('-binary', '$OUT/input.mat', 's');
dbg_stitch('$OUT/input.mat');
M
octave-cli -q "$OUT/run.m" 2>&1 | grep --line-buffered -v -E '^warning|shadows a core|^    /usr|load_packages|pkg at line|called from|^$'
