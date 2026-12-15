#!/bin/bash
# ExoMiner (Valizadegan et al. 2022, ApJ 926, 120) Table 3: per-TCE scores for Kepler Q1-Q17 DR25 TCEs.
# The machine-readable table is saved to OUT as data; parsing and cross-matching run elsewhere.
set -u
U="https://content.cld.iop.org/journals/0004-637X/926/2/120/revision1/apjac4399t3_mrt.txt"
curl -sSL --max-time 300 -o "$OUT/apjac4399t3_mrt.txt" "$U"; echo "curl exit $?"
ls -la "$OUT"; wc -l "$OUT/apjac4399t3_mrt.txt"
echo "== header"; awk '{print} /^-----/{n++} n>=4{exit}' "$OUT/apjac4399t3_mrt.txt" | head -80
echo "== last lines"; tail -3 "$OUT/apjac4399t3_mrt.txt"
