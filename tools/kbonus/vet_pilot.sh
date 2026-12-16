#!/bin/bash
# Vet one KBonus pilot run's candidates with the unchanged tools/analysis/vet_periodic.py.
# Usage: vet_pilot.sh CANDS.csv OUTDIR [invert]   (CANDS from tools/kbonus/pilot_summary.py; vets class 'new',
#   passes <= 3, P < 30 d). Light curves: KBonus file -> kbonus_to_llc.py (flat flux, PSFFRAC gate, and --invert
#   for KR_INVERT runs) in OUTDIR/cache/<pid09>/, the layout vet_periodic.py's cache expects.
set -u
C=$1; O=$2; INV=${3:-}; mkdir -p "$O/cache"
python3 - "$C" "$O/tovet.csv" <<'PY'
import csv, sys
r = [x for x in csv.DictReader(open(sys.argv[1])) if x['class'] == 'new' and int(x['pass']) <= 3 and float(x['period_d']) < 30]
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), fieldnames=list(r[0].keys())); w.writeheader(); w.writerows(r)
print(len(r), 'candidates on', len({x['kic'] for x in r}), 'sources', file=sys.stderr)
PY
fetch() {   # pid -> converted quarters in the cache
  local p=$1 path d; d=$O/cache/$(printf %09d "$p"); [ -s "$d/MANIFEST" ] && return 0
  path=$(awk -v p="$p" '$1 == p { print $3; exit }' "${KB_LIST:-data/lists/kbonus_pilot.txt}")
  curl -fsSL --retry 4 --max-time 300 -o "$O/cache/$p.fits" "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" || return 1
  python3 tools/kbonus/kbonus_to_llc.py "$O/cache/$p.fits" "$d" "$p" --flux flat --min-psffrac 0.5 --min-quarters 2 ${INV:+--invert} > /dev/null
  rm -f "$O/cache/$p.fits"
}
export -f fetch; export O INV
tail -n +2 "$O/tovet.csv" | cut -d, -f1 | sort -u | xargs -P 6 -I{} bash -c 'fetch {}'
# VET_JOBS parallel vetters (default 1), each on every VET_JOBS-th source's rows (vet_periodic.py is serial)
J=${VET_JOBS:-1}
for j in $(seq 0 $((J - 1))); do
  python3 - "$O/tovet.csv" "$O/part$j.csv" "$J" "$j" <<'PY'
import csv, sys, zlib
rows = list(csv.DictReader(open(sys.argv[1]))); n, i = int(sys.argv[3]), int(sys.argv[4])
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), fieldnames=list(rows[0].keys()) if rows else ['kic']); w.writeheader()
w.writerows(r for r in rows if zlib.crc32(r['kic'].encode()) % n == i)
PY
  python3 tools/analysis/vet_periodic.py "$O/part$j.csv" --outdir "$O/vet" --cache "$O/cache" --kbonus > "$O/vet$j.log" 2>&1 &
done
wait
cat "$O"/vet[0-9]*.log > "$O/vet.log"; rm -f "$O"/part[0-9]*.csv "$O"/vet[0-9]*.log
[ -n "${KEEP_CACHE:-}" ] || rm -rf "$O/cache"
