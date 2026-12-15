#!/usr/bin/env bash
# Gate 3b: NASA's full TPS (unmodified, under Octave) on one Kepler star.
# Usage: scripts/gate3b_nasa_tps.sh <kepler id> [fits dir]   (downloads Q0-Q17 LC files if no dir)
set -euo pipefail
cd "$(dirname "$0")/.."
KIC=${1:?kepler id}; KICP=$(printf '%09d' "$KIC")
OUT=build/gate3b/$KIC; mkdir -p "$OUT"
DIR=${2:-$OUT/fits}
if [ ! -d "$DIR" ] || [ -z "$(ls "$DIR"/*_llc.fits 2>/dev/null)" ]; then
  mkdir -p "$DIR"
  url=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/
  s3=https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/${KICP:0:4}/$KICP/
  fl=$(curl -fsSL --retry 4 "https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=kepler/public/lightcurves/${KICP:0:4}/$KICP/" | grep -o "kplr${KICP}-[0-9]*_llc.fits" | sort -u)
  [ -n "$fl" ] || fl=$(curl -fsSL --retry 4 "$url" | grep -o "kplr${KICP}-[0-9]*_llc.fits" | sort -u)
  for f in $fl; do
    curl -fsSL --retry 5 -o "$DIR/$f" "$s3$f" || curl -fsSL --retry 5 -o "$DIR/$f" "$url$f"
  done
  [ -n "$(ls "$DIR"/*_llc.fits 2>/dev/null)" ] || { echo "no light curves from $url"; exit 1; }
fi
echo "$(ls "$DIR"/*_llc.fits | wc -l) light-curve files"
NASA=${KEPLER_PIPELINE:-third_party/kepler-pipeline}
# Release-skew fix (NASA bug #7): augment_outlier_vectors calls fill_outliers with 6 arguments,
# but the released fill_outliers declares 5 while its body reads the 6th (fittedTrend), so the
# search crashes after its first detection. Adding the parameter changes nothing else; with
# DR25's noiseEstimationByQuarterEnabled = true the body overwrites fittedTrend anyway.
FO="$NASA/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m"
grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$FO" || \
  sed -i '0,/    noiseEstimationByQuarterEnabled)/s//    noiseEstimationByQuarterEnabled, fittedTrend)/' "$FO"
grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$FO" || { echo "fill_outliers patch failed"; exit 1; }
python3 tools/export_tps.py "$DIR" "$OUT/table.txt" 1105 72531
cat > "$OUT/run.m" <<M
addpath('$PWD/tests/octave/gate3b');
setenv('KEPLER_PIPELINE','$(realpath "$NASA")');
pkg load statistics
s = make_tps_input('$OUT/table.txt', '$(realpath "$NASA")/parameters/tps_dv/Q01-to-Q17_TPS_PID_12605_pipeline_report.txt', $KIC);
save('-binary', '$OUT/input.mat', 's');
out = run_nasa_tps('$OUT/input.mat');
save('-binary', '$OUT/nasa_tps_out.mat', 'out');
r = out.tpsResults;
fid = fopen('$OUT/summary.txt', 'w');
for i = 1:numel(r)
  fprintf(fid, 'dur %5.2f h  maxMES %8.2f  period %10.5f d  epochMjd %12.5f  candidate %d\n', ...
    r(i).trialTransitPulseInHours, r(i).maxMultipleEventStatistic, r(i).detectedOrbitalPeriodInDays, ...
    r(i).timeOfFirstTransitInMjd, r(i).isPlanetACandidate);
end
fclose(fid);
type('$OUT/summary.txt');
M
octave-cli -q "$OUT/run.m" 2>&1 | grep --line-buffered -v -E '^warning|shadows a core|^    /usr|load_packages|pkg at line|called from|^$'
