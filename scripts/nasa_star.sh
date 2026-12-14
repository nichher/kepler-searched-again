#!/bin/bash
# One star, pipeline "nasa": NASA's full TPS (unmodified m-files under Octave, with its vetoes, feature
# removal and candidate loop) with the fold on the GPU (src/mex/fold_periods_gpu.c, KR_GPU_FOLD=1) and the
# fast shims (tests/octave/fast_shims, KR_FAST_TPS=1: same results, Octave's slow loops replaced).
# Light curves -> tools/export_tps.py (KR_INVERT honoured) -> make_tps_input + run_nasa_tps
# -> $OUT/stars/KIC.txt (format: scripts/star_common.sh), search lines:
#   nasa <kic> <dur_h> <max_mes> <period_d> <epoch_mjd> <candidate 0|1> <rs> <chi2> <chigof> <n_transits> <max_ses>
#   nasatce <kic> <dur_h> <mes> <period_d> <epoch_mjd>   (TPS's detection: the candidate duration with the
#                                                          largest MES; none if no duration is a candidate)
#   star <kic> ok|fail search_s <s> folds <n> gpu_fold_s <s> fallbacks <n>
# First search pass only (DV's later-planet passes: to add). Usage: scripts/nasa_star.sh KIC OUTDIR
KIC=$1; OUT=$2
source "$(dirname "$0")/star_common.sh"
NASA=$(realpath "${KEPLER_PIPELINE:-third_party/kepler-pipeline}")
t0=$(now)
download
t1=$(now)
python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || fail export
rm -rf "$W/fits"
cat > "$W/run.m" <<M
addpath('$PWD/tests/octave/gate3b');
setenv('KEPLER_PIPELINE', '$NASA');
pkg load statistics
s = make_tps_input('$W/table.txt', '$NASA/parameters/tps_dv/Q01-to-Q17_TPS_PID_12605_pipeline_report.txt', $KIC);
save('-binary', '$W/input.mat', 's');
t = tic; out = run_nasa_tps('$W/input.mat'); ts = toc(t);
r = out.tpsResults;
fid = fopen('$W/fold.txt', 'w');
best = 0; bmes = -Inf;
for i = 1:numel(r)
  fprintf(fid, 'nasa %d %.2f %.4f %.8f %.6f %d %.4f %.4f %.4f %d %.4f\n', $KIC, r(i).trialTransitPulseInHours, ...
    r(i).maxMultipleEventStatistic, r(i).detectedOrbitalPeriodInDays, r(i).timeOfFirstTransitInMjd, ...
    r(i).isPlanetACandidate, fieldnum(r(i), 'robustStatistic'), fieldnum(r(i), 'chiSquare2'), ...
    fieldnum(r(i), 'chiSquareGof'), fieldnum(r(i), 'numSesInMes'), fieldnum(r(i), 'maxSingleEventStatistic'));
  if r(i).isPlanetACandidate && r(i).maxMultipleEventStatistic > bmes, bmes = r(i).maxMultipleEventStatistic; best = i; end
end
if best > 0
  fprintf(fid, 'nasatce %d %.2f %.4f %.8f %.6f\n', $KIC, r(best).trialTransitPulseInHours, ...
    r(best).maxMultipleEventStatistic, r(best).detectedOrbitalPeriodInDays, r(best).timeOfFirstTransitInMjd);
end
fprintf(fid, 'search_s %.1f\n', ts);
fclose(fid);
function v = fieldnum(s, f)
  if isfield(s, f) && ~isempty(s.(f)) && isnumeric(s.(f)), v = double(s.(f)(1)); else, v = NaN; end
end
M
timeout -k 30 "${OCT_TIMEOUT:-5400}" /usr/bin/time -f "rss_kb %M" -o "$W/octave.rss" octave-cli -q "$W/run.m" \
  > "$W/octave.log" 2>&1 || fail octave
t2=$(now)
grep -q '^nasa ' "$W/fold.txt" 2>/dev/null || fail octave-output
ss=$(awk '$1 == "search_s" { print $2 }' "$W/fold.txt"); sed -i '/^search_s /d' "$W/fold.txt"
nf=$(grep -c 'fold_periods_gpu: n ' "$W/octave.log"); nfb=$(grep -c 'NASA fold_periods' "$W/octave.log")
gs=$(grep -o 'fold [0-9.]* s rc' "$W/octave.log" | awk '{ s += $2 } END { printf "%.2f", s }')
echo "star $KIC ok search_s ${ss:-?} folds $nf gpu_fold_s ${gs:-0} fallbacks $nfb" >> "$W/fold.txt"
grep 'gapfill-check\|astro-check' "$W/octave.log" > "$W/check.txt"
finish "$(printf 'ok download %.1f tps %.1f | folds %s fallbacks %s | files %s rss_mb octave %s' \
  "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$nf" "$nfb" "$NFILES" "$(rss_mb "$W/octave.rss")")"
