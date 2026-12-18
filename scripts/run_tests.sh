#!/usr/bin/env bash
# One command for gates 1-2: kernel equivalence, regression tests (C + Octave), ASan demo,
# and the whitening-port unit checks against NASA's code.
# The tests are independent, so they run at the same time; results print in a fixed order.
# Env: KEPLER_PIPELINE (NASA checkout), STRIDE (grid stride for equivalence; 1 = full grids),
#      OMP_NUM_THREADS (threads for the equivalence test; default: all cores), SERIAL=1 (one at a time).
set -uo pipefail
cd "$(dirname "$0")/.."
B=build; STRIDE="${STRIDE:-60}"; LOG="$B/test-logs"; mkdir -p "$LOG"; rm -f "$LOG"/*.res
NCPU=$(nproc 2>/dev/null || echo 2)
declare -a NAMES EXPECT PIDS
start() {  # name, expected (pass|fail), command...  [MUST_MATCH=regex: a fail only counts if the log matches]
  local name="$1" expect="$2"; shift 2
  NAMES+=("$name"); EXPECT+=("$expect")
  (
    t0=$(date +%s)
    if "$@" >"$LOG/$name.log" 2>&1; then got=pass; else got=fail; fi
    if [ "$got" = fail ] && [ -n "${MUST_MATCH:-}" ] && ! grep -Eq "$MUST_MATCH" "$LOG/$name.log"; then got="fail-for-another-reason"; fi
    echo "$got $(( $(date +%s) - t0 ))" > "$LOG/$name.res"
  ) &
  PIDS+=($!)
  [ "${SERIAL:-0}" = 1 ] && wait $!
}
echo "Kepler TPS rewrite tests -- $(date -u +%Y-%m-%dT%H:%MZ), stride $STRIDE, $NCPU cores"
start octave_regressions      pass octave-cli -q tests/octave/run_all.m                     # longest single-threaded job first
start regression_phase_count  pass "$B/test_regression_phase_count"
start gapskip                pass "$B/test_gapskip"
start api_edges               pass env ASAN_OPTIONS=detect_leaks=0 timeout 60 "$B/test_api_edges"
MUST_MATCH='heap-buffer-overflow.*' start asan_nasa_overflow_demo fail env ASAN_OPTIONS=detect_leaks=0 "$B/asan_overflow_demo"
start kernel_equivalence      pass env OMP_NUM_THREADS="${OMP_NUM_THREADS:-$NCPU}" "$B/test_kernel_equiv" "$STRIDE"
start whiten_units            pass bash -c "octave-cli -q tests/octave/whiten/whiten_units.m $B/whiten-units && $B/whiten_units $B/whiten-units"
start median_filter_fast      pass octave-cli -q tests/octave/whiten/test_median_filter_fast.m
wait "${PIDS[@]}"
bad=0
for i in "${!NAMES[@]}"; do
  name=${NAMES[$i]}; expect=${EXPECT[$i]}; read -r got secs < "$LOG/$name.res" 2>/dev/null || { got=missing; secs=?; }
  res=OK; [ "$got" = "$expect" ] || res=PROBLEM
  if [ "$name" = asan_nasa_overflow_demo ] && ! grep -q 'fold_time_series_algorithm.h:190' "$LOG/$name.log"; then
    res=PROBLEM; got="$got (overflow not at the expected NASA line)"
  fi
  printf '%-34s %-6s (expected %s) %-7s %5ss\n' "$name" "$got" "$expect" "$res" "$secs"
  [ $res = OK ] || bad=$((bad+1))
done
echo; grep -h "GAPSKIP\|API EDGES\|KERNEL EQUIVALENCE\|kfold:\|original:\|OCTAVE REGRESSIONS\|ERROR: AddressSanitizer\|moving_circular_mad:\|reflection fill:\|trial pulses:\|cases, .* mismatches" "$LOG"/*.log | sed 's/^/  /'
echo; [ $bad -eq 0 ] && echo "ALL GATE 1-2 TESTS: OK" || echo "PROBLEMS: $bad (logs in $LOG)"
exit $bad
