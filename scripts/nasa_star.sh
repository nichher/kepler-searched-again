#!/bin/bash
# One star, pipeline "nasa": NASA's full TPS (unmodified m-files under Octave, with its vetoes, feature
# removal and candidate loop) with the fold on the GPU (src/mex/fold_periods_gpu.c, KR_GPU_FOLD=1) and the
# fast shims (tests/octave/fast_shims, KR_FAST_TPS=1: same results, Octave's slow loops replaced).
# Light curves -> tools/export_tps.py (KR_INVERT honoured) -> make_tps_input + run_nasa_tps
# -> $OUT/stars/KIC.txt (format: scripts/star_common.sh), search lines:
#   nasa <kic> <dur_h> <max_mes> <period_d> <epoch_mjd> <candidate 0|1> <rs> <chi2> <chigof> <n_transits> <max_ses>
#   nasatce <kic> <dur_h> <mes> <period_d> <epoch_mjd>   (TPS's detection: the candidate duration with the
#                                                          largest MES; none if no duration is a candidate)
#   star <kic> ok|partial search_s <s> folds <n> gpu_fold_s <s> fallbacks <n>
# Status "ok" only when every expected duration has exactly one line with finite MES/period/epoch and the
# Octave log has "TPS: done"; a run with a skipped duration (NASA's -1 sentinel) or a missing field is
# "partial" (output kept, never counted as a clean search). Expected durations: the 14 of DR25, or the
# list in KR_TPS_DURATIONS (diagnostics only: the status then says "durations-subset"; NOT a full-run piece:
# TPS computes its positive-outlier haircut only at the first duration of the list and carries the filled flux
# forward, and the dropout detection uses all durations). Split-by-duration jobs use KR_TPS_SEARCH_DURATIONS
# instead: the full 14-duration front end (stitching, CDPP, haircut, dropouts) and a search of only the listed
# durations (tests/octave/gate3b/shims/get_min_search_period_days.m); only those get 'nasa' lines, status
# "durations-split". Haircut lines of the Octave log go to the result as 'check Haircut: ...' lines.
# First search pass only (DV's later-planet passes: to add). Usage: scripts/nasa_star.sh KIC OUTDIR
KIC=$1; OUT=$2
export LC_ALL=C   # decimal points everywhere (Octave, awk, bc, Python)
source "$(dirname "$0")/star_common.sh"
NASA=$(realpath "${KEPLER_PIPELINE:-third_party/kepler-pipeline}")
# NASA bug #7 must be patched (scripts/get_nasa_code.sh does it); unpatched, every star dies after its first detection
grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$NASA/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m" \
  || fail nasa-code-unpatched-run-get_nasa_code.sh
[ -n "${KR_TPS_SEARCH_DURATIONS:-}" ] && [ -n "${KR_TPS_DURATIONS:-}" ] && fail split-and-subset-both-set
t0=$(now)
download
t1=$(now)
python3 tools/export_tps.py "$W/fits" "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 || fail export
rm -rf "$W/fits"
cat > "$W/run.m" <<M
1;  % script file: functions must be defined before they are used
function n = ntran(s)   % transits combined into the MES (NASA: nnz of sesCombinedToYieldMes)
  if isfield(s, 'sesCombinedToYieldMes') && ~isempty(s.sesCombinedToYieldMes), n = nnz(s.sesCombinedToYieldMes); else, n = NaN; end
end
function v = fieldnum(s, f)
  if isfield(s, f) && ~isempty(s.(f)) && (isnumeric(s.(f)) || islogical(s.(f))), v = double(s.(f)(1)); else, v = NaN; end
end
addpath('$PWD/tests/octave/gate3b');
setenv('KEPLER_PIPELINE', '$NASA');
pkg load statistics
s = make_tps_input('$W/table.txt', '$NASA/parameters/tps_dv/Q01-to-Q17_TPS_PID_12605_pipeline_report.txt', $KIC);
save('-binary', '$W/input.mat', 's');
t = tic; out = run_nasa_tps('$W/input.mat'); ts = toc(t);
r = out.tpsResults;
sd = getenv('KR_TPS_SEARCH_DURATIONS'); sd = str2num(sd);   % split job: report only the searched durations
fid = fopen('$W/fold.txt', 'w');
best = 0; bmes = -Inf;
for i = 1:numel(r)
  if ~isempty(sd) && ~any(abs(sd - r(i).trialTransitPulseInHours) < 1e-6), continue, end
  fprintf(fid, 'nasa %d %.2f %.4f %.8f %.6f %g %.4f %.4f %.4f %g %.4f\n', $KIC, r(i).trialTransitPulseInHours, ...
    r(i).maxMultipleEventStatistic, r(i).detectedOrbitalPeriodInDays, r(i).timeOfFirstTransitInMjd, ...
    fieldnum(r(i), 'isPlanetACandidate'), fieldnum(r(i), 'robustStatistic'), fieldnum(r(i), 'chiSquare2'), ...
    fieldnum(r(i), 'chiSquareGof'), ntran(r(i)), fieldnum(r(i), 'maxSingleEventStatistic'));
  if isequal(fieldnum(r(i), 'isPlanetACandidate'), 1) && r(i).maxMultipleEventStatistic > bmes, bmes = r(i).maxMultipleEventStatistic; best = i; end
end
if best > 0
  fprintf(fid, 'nasatce %d %.2f %.4f %.8f %.6f\n', $KIC, r(best).trialTransitPulseInHours, ...
    r(best).maxMultipleEventStatistic, r(best).detectedOrbitalPeriodInDays, r(best).timeOfFirstTransitInMjd);
end
fprintf(fid, 'search_s %.1f\n', ts);
fclose(fid);
M
TIMECMD=(); [ -x /usr/bin/time ] && TIMECMD=(/usr/bin/time -f "rss_kb %M" -o "$W/octave.rss")   # absent on some hosts
timeout -k 30 "${OCT_TIMEOUT:-5400}" "${TIMECMD[@]}" octave-cli -q "$W/run.m" \
  > "$W/octave.log" 2>&1 || fail octave
t2=$(now)
grep -q '^nasa ' "$W/fold.txt" 2>/dev/null || fail octave-output
grep -q '^search_s ' "$W/fold.txt" || fail octave-output-truncated
ss=$(awk '$1 == "search_s" { print $2 }' "$W/fold.txt"); sed -i '/^search_s /d' "$W/fold.txt"
# Completeness: one line per expected duration, finite MES/period/epoch/candidate, no -1 sentinel.
if [ -n "${KR_TPS_SEARCH_DURATIONS:-}" ]; then
  nexp=$(echo "$KR_TPS_SEARCH_DURATIONS" | tr ',;' '  ' | wc -w); why=durations-split
elif [ -n "${KR_TPS_DURATIONS:-}" ]; then nexp=$(echo "$KR_TPS_DURATIONS" | tr ',;' '  ' | wc -w); why=durations-subset
else nexp=14; why=""; fi
bad=$(awk -v n="$nexp" '$1 == "nasa" { d[$3]++; nd++
        for (i = 4; i <= 7; i++) if ($i !~ /^-?[0-9.eE+-]+$/) bad = "nonfinite-field"
        if ($4 + 0 == -1 && $5 + 0 == -1) bad = "skipped-duration" }
      END { if (!bad && length(d) != n) bad = "durations-" length(d) "-of-" n
            for (k in d) if (d[k] > 1) bad = "duplicate-duration"; print bad }' "$W/fold.txt")
grep -q '^TPS: done' "$W/octave.log" || bad="${bad:+$bad,}no-done-marker"
[ -n "$why" ] && bad="${bad:+$bad,}$why"
state=ok; [ -n "$bad" ] && state=partial
nf=$(grep -c 'fold_periods_gpu: n ' "$W/octave.log"); nfb=$(grep -c 'NASA fold_periods' "$W/octave.log")
gs=$(grep -o 'fold [0-9.]* s rc' "$W/octave.log" | awk '{ s += $2 } END { printf "%.2f", s }')
echo "star $KIC $state search_s ${ss:-?} folds $nf gpu_fold_s ${gs:-0} fallbacks $nfb" >> "$W/fold.txt"
{ grep 'gapfill-check\|astro-check' "$W/octave.log"
  grep -o 'Haircut: *removed [0-9]* outlier cadences in [0-9]* iterations' "$W/octave.log"; } > "$W/check.txt"
finish "$(printf '%s download %.1f tps %.1f | folds %s fallbacks %s | files %s rss_mb octave %s%s' "$state" \
  "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)" "$nf" "$nfb" "$NFILES" "$(rss_mb "$W/octave.rss")" "${bad:+ | why $bad}")"
