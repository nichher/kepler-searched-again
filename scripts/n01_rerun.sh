#!/bin/bash
# Rerun the NASA-vs-GPU comparison (n01) with whatever NASA stars exist on branch nasa-results now.
# Usage: scripts/n01_rerun.sh [extra n01_compare.py args, e.g. --gpu-extra /tmp/n01b_run/out2]
# Output: docs/n01_nasa_vs_gpu_table.md (aggregate only; no candidate IDs: pass --private-skip FILE for any candidate KICs).
set -e
cd "$(dirname "$0")/.."
git fetch -q origin nasa-results pilot-results
python3 scripts/n01_compare.py --repo . --out docs/n01_nasa_vs_gpu_table.md "$@"
