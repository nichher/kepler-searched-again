#!/bin/bash
# Glow follow-up on the 5 lowest-mass glow survivors on the Oracle runner: the background-stars Claude's
# glow_followup.py (glow-followup 53fc26a5). Full JSON printed to the log ("GLOWFU_JSON <kic> ..."), since
# artifacts can't be downloaded by the reader. Uses the kr-fpp-site packages (numpy, scipy, astropy, matplotlib).
set -o pipefail
export PYTHONPATH=$RUNNER_TOOL_CACHE/kr-fpp-site
python3 -c "import numpy, scipy, astropy, matplotlib; print('deps ok')" || exit 1
mkdir -p "$OUT"
tail -n +2 data/lists/glow_followup5.csv | cut -d, -f1,2 | while IFS=, read K P; do
  (head -1 data/lists/glow_followup5.csv; grep "^$K," data/lists/glow_followup5.csv) > /tmp/glowfu_c.csv
  python3 tools/analysis/glow_vet.py --candidates /tmp/glowfu_c.csv --cache "$CACHE" --out "$OUT/vet_$K.csv" --known data/known/dr25_koi_ephem.csv 2>&1 | tail -3
  echo "GLOWVET_CSV $K"; cat "$OUT/vet_$K.csv" 2>/dev/null
  mkdir -p "$OUT/$K"
  python3 tools/analysis/glow_followup.py --stars "$K:$P" --cache "$CACHE" --out "$OUT/$K" 2>&1 | tail -3 | cut -c1-200
  [ -f "$OUT/$K/glow_followup.json" ] && echo "GLOWFU_JSON $K $(python3 -c 'import json,sys;print(json.dumps(json.load(open(sys.argv[1]))))' "$OUT/$K/glow_followup.json")"
done
exit 0
