#!/bin/bash
# PR #13 final evaluation at vet-v24 0a01c46d on the Oracle runner, after the main06-09 re-vet step of this job:
# fainv10k inverted false alarms (v2.3 vs v2.4), the held-out DR25 check, and the scorecard (8 per quiet star).
set -o pipefail
for s in fa heldout scorecard; do
  echo "################ $s"
  mkdir -p "$OUT/$s"; OUT=$OUT/$s bash scripts/analysis/${s}_oracle.sh 2>&1 | tail -60
done
