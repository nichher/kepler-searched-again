#!/usr/bin/env bash
# Whitening-port gate: NASA's TPS (unmodified, Octave) through compute_cdpp_time_series on one
# Kepler star, then the C port on the same stitched inputs, compared duration by duration.
# Usage: scripts/whiten_golden.sh [kepler id, default 5780885 = Kepler-7] [fits dir]
# Env: KEPLER_PIPELINE (NASA checkout), KR_FAST_MEX=1 (identical O(n log n) median_filter mex)
set -euo pipefail
cd "$(dirname "$0")/.."
KIC=${1:-5780885}; KICP=$(printf '%09d' "$KIC")
OUT=build/whiten-golden/$KIC; mkdir -p "$OUT"
DIR=${2:-$OUT/fits}
if [ ! -d "$DIR" ] || [ -z "$(ls "$DIR"/*_llc.fits 2>/dev/null)" ]; then
  mkdir -p "$DIR"
  url=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
  for f in $(curl -fsSL "$url" | grep -o "kplr${KICP}-[0-9]*_llc.fits" | sort -u); do
    curl -fsSL -o "$DIR/$f" "$url$f"
  done
fi
NASA=$(realpath "${KEPLER_PIPELINE:-third_party/kepler-pipeline}")
export KEPLER_PIPELINE=$NASA
python3 tools/export_tps.py "$DIR" "$OUT/table.txt" 1105 72531
cat > "$OUT/run.m" <<M
addpath('$PWD/tests/octave/gate3b'); addpath('$PWD/tests/octave/whiten');
pkg load statistics
s = make_tps_input('$OUT/table.txt', '$NASA/parameters/tps_dv/Q01-to-Q17_TPS_PID_12605_pipeline_report.txt', $KIC);
save('-binary', '$OUT/input.mat', 's');
dump_golden('$OUT/input.mat', '$OUT/golden');
M
octave-cli -q "$OUT/run.m" 2>&1 | grep --line-buffered -v -E '^warning|shadows a core|^    /usr|load_packages|pkg at line|called from|^$'
build/whiten_golden "$OUT/golden"
