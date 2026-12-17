#!/usr/bin/env bash
# Glow follow-up on the 5 lowest-mass glow survivors: the background-stars Claude's glow_followup.py
# (branch glow-followup 53fc26a5) rerun here so the full JSON lands on `collected` (its own run kept only artifacts).
set -u
pip install --quiet numpy scipy astropy matplotlib
mkdir -p "$OUT"
tail -n +2 data/lists/glow_followup5.csv | cut -d, -f1,2 | while IFS=, read K P; do
  (head -1 data/lists/glow_followup5.csv; grep "^$K," data/lists/glow_followup5.csv) > /tmp/c.csv
  python3 tools/analysis/glow_vet.py --candidates /tmp/c.csv --cache /tmp/cache --out "$OUT/vet_$K.csv" --known data/known/dr25_koi_ephem.csv 2>&1 | tail -3
  mkdir -p "$OUT/$K"
  python3 tools/analysis/glow_followup.py --stars "$K:$P" --cache /tmp/cache --out "$OUT/$K" 2>&1 | tail -3 | cut -c1-300
done
ls -R "$OUT" | head -40
