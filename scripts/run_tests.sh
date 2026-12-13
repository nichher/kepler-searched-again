#!/usr/bin/env bash
# One command for gates 1-2: kernel equivalence, regression tests (C + Octave), ASan demo.
# Env: KEPLER_PIPELINE (NASA checkout), STRIDE (grid stride for equivalence; 1 = full grids).
set -uo pipefail
cd "$(dirname "$0")/.."
B=build; STRIDE="${STRIDE:-60}"; LOG="$B/test-logs"; mkdir -p "$LOG"
declare -a NAMES RESULTS
run() {  # name, expected (pass|fail), command...  [MUST_MATCH=regex: a fail only counts if the log matches]
  local name="$1" expect="$2"; shift 2
  printf '%-34s ' "$name"
  if "$@" >"$LOG/$name.log" 2>&1; then got=pass; else got=fail; fi
  if [ "$got" = fail ] && [ -n "${MUST_MATCH:-}" ] && ! grep -Eq "$MUST_MATCH" "$LOG/$name.log"; then
    got="fail-for-another-reason"
  fi
  if [ "$got" = "$expect" ]; then res=OK; else res=PROBLEM; fi
  printf '%-6s (expected %s) %s\n' "$got" "$expect" "$res"
  NAMES+=("$name"); RESULTS+=("$res")
}
echo "Kepler TPS rewrite tests -- $(date -u +%Y-%m-%dT%H:%MZ), stride $STRIDE"
run kernel_equivalence      pass env OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}" "$B/test_kernel_equiv" "$STRIDE"
run regression_phase_count  pass "$B/test_regression_phase_count"
run api_edges               pass env ASAN_OPTIONS=detect_leaks=0 timeout 60 "$B/test_api_edges"
MUST_MATCH='heap-buffer-overflow.*' run asan_nasa_overflow_demo fail env ASAN_OPTIONS=detect_leaks=0 "$B/asan_overflow_demo"
grep -q 'fold_time_series_algorithm.h:190' "$LOG/asan_nasa_overflow_demo.log" || { echo "  asan demo: overflow not at the expected NASA line"; RESULTS[-1]=PROBLEM; }
run octave_regressions      pass octave-cli -q tests/octave/run_all.m
bad=0; for r in "${RESULTS[@]}"; do [ "$r" = OK ] || bad=$((bad+1)); done
echo; grep -h "API EDGES\|KERNEL EQUIVALENCE\|kfold:\|original:\|OCTAVE REGRESSIONS\|ERROR: AddressSanitizer" "$LOG"/*.log | sed 's/^/  /'
echo; [ $bad -eq 0 ] && echo "ALL GATE 1-2 TESTS: OK" || echo "PROBLEMS: $bad (logs in $LOG)"
exit $bad
