#!/usr/bin/env bash
# NASA's TPS under Octave on one star and a few trial durations, with per-phase profiles.
# Usage: scripts/profile_tps.sh <kepler id> "<durations in hours>" [fits dir]
set -euo pipefail
cd "$(dirname "$0")/.."
KIC=${1:?kepler id}; DUR=${2:-15}; KICP=$(printf '%09d' "$KIC")
OUT=build/profile/$KIC; mkdir -p "$OUT"
DIR=${3:-$OUT/fits}
if [ ! -d "$DIR" ] || [ -z "$(ls "$DIR"/*_llc.fits 2>/dev/null)" ]; then
  mkdir -p "$DIR"
  url=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
  for f in $(curl -fsSL "$url" | grep -o "kplr${KICP}-[0-9]*_llc.fits" | sort -u); do curl -fsSL -o "$DIR/$f" "$url$f"; done
fi
NASA=$(realpath "${KEPLER_PIPELINE:-third_party/kepler-pipeline}"); export KEPLER_PIPELINE=$NASA
FO="$NASA/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m"   # bug 7 fix
grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$FO" || \
  sed -i '0,/    noiseEstimationByQuarterEnabled)/s//    noiseEstimationByQuarterEnabled, fittedTrend)/' "$FO"
python3 tools/export_tps.py "$DIR" "$OUT/table.txt" 1105 72531
cat > "$OUT/run.m" <<M
addpath('$PWD/tests/octave/gate3b'); addpath('$PWD/tests/octave/debug');
pkg load statistics
s = make_tps_input('$OUT/table.txt', '$NASA/parameters/tps_dv/Q01-to-Q17_TPS_PID_12605_pipeline_report.txt', $KIC);
save('-binary', '$OUT/input.mat', 's');
profile_tps('$OUT/input.mat', [$DUR]);
M
octave-cli -q "$OUT/run.m" 2>&1 | grep --line-buffered -v -E '^warning|shadows a core|^    /usr|load_packages|pkg at line|called from|^$'
