#!/bin/bash
# Vet one KBonus pilot run's candidates with the unchanged tools/analysis/vet_periodic.py.
# Usage: vet_pilot.sh CANDS.csv OUTDIR [invert]   (CANDS from tools/kbonus/pilot_summary.py; vets class 'new',
#   passes <= 3, P < 30 d; each row with its source's earlier passes cut out, KB_VET_SIBLINGS=0: off). Light curves: KBonus file -> kbonus_to_llc.py (flat flux, PSFFRAC gate, and --invert
#   for KR_INVERT runs) in OUTDIR/cache/<pid09>/, the layout vet_periodic.py's cache expects.
# Outputs: OUTDIR/tovet.csv (rows vetted), OUTDIR/vet/ (PNGs + one merged metrics.csv), OUTDIR/vet.log,
#   OUTDIR/fetch_failed.txt (sources that could not be fetched/converted; their rows are not vetted).
# Exit status: 0 only if every step and every vetter worker succeeded.
set -uo pipefail
die() { echo "vet_pilot: $*" >&2; exit 1; }
[ $# -ge 2 ] || die "usage: vet_pilot.sh CANDS.csv OUTDIR [invert]"
C=$1; O=$2; INV=${3:-}; mkdir -p "$O/cache" "$O/vet" || die "mkdir $O"
J=${VET_JOBS:-1}
[[ "$J" =~ ^[1-9][0-9]*$ ]] || die "VET_JOBS must be an integer >= 1 (got '$J')"
NP=$(nproc 2>/dev/null || echo 1); [ "$J" -le "$NP" ] || J=$NP

python3 - "$C" "$O/tovet_all.csv" <<'PY' || die "candidate filter failed"
import csv, sys
rd = csv.DictReader(open(sys.argv[1])); fn = rd.fieldnames or ['kic']
r = [x for x in rd if x['class'] == 'new' and int(x['pass']) <= 3 and float(x['period_d']) < 30]
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), fieldnames=fn); w.writeheader(); w.writerows(r)
print(len(r), 'candidates on', len({x['kic'] for x in r}), 'sources', file=sys.stderr)
PY

fetch() {   # pid -> converted quarters in the cache; nonzero on any failure
  local p=$1 path d mode=${INV:+invert}; mode=${mode:-normal}; d=$O/cache/$(printf %09d "$p")
  [ -s "$d/MANIFEST" ] && [ "$(cat "$d/KBMODE" 2>/dev/null)" = "$mode" ] && return 0   # never reuse the other mode
  rm -rf "$d"
  path=$(awk -v p="$p" '$1 == p { print $3; exit }' "${KB_LIST:-data/lists/kbonus_pilot.txt}")
  [ -n "$path" ] || { echo "fetch $p: not in list" >&2; return 1; }
  curl -fsSL --retry 4 --max-time 300 -o "$O/cache/$p.fits" "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" \
    || { echo "fetch $p: download failed" >&2; rm -f "$O/cache/$p.fits"; return 1; }
  python3 tools/kbonus/kbonus_to_llc.py "$O/cache/$p.fits" "$d" "$p" --flux flat --min-psffrac 0.5 --min-quarters 2 ${INV:+--invert} > /dev/null \
    || { echo "fetch $p: convert failed" >&2; rm -f "$O/cache/$p.fits"; rm -rf "$d"; return 1; }
  rm -f "$O/cache/$p.fits"
  echo "$mode" > "$d/KBMODE"
}
export -f fetch; export O INV
tail -n +2 "$O/tovet_all.csv" | cut -d, -f1 | sort -u > "$O/sources.txt"
xargs -P 6 -I{} bash -c 'fetch {}' < "$O/sources.txt"   # status checked per source below, not via xargs
: > "$O/fetch_failed.txt"
while read -r p; do [ -s "$O/cache/$(printf %09d "$p")/MANIFEST" ] || echo "$p" >> "$O/fetch_failed.txt"; done < "$O/sources.txt"
NF=$(wc -l < "$O/fetch_failed.txt"); [ "$NF" = 0 ] || echo "vet_pilot: $NF sources not fetched (fetch_failed.txt); their rows are skipped" >&2

# keep only rows whose source has a complete cache entry, then split by CRC of the source id
python3 - "$O/tovet_all.csv" "$O/fetch_failed.txt" "$O/tovet.csv" "$O" "$J" <<'PY' || die "split failed"
import csv, sys, zlib
src, bad, out, o, n = sys.argv[1], set(open(sys.argv[2]).read().split()), sys.argv[3], sys.argv[4], int(sys.argv[5])
rd = csv.DictReader(open(src)); fn = rd.fieldnames or ['kic']
rows = [r for r in rd if r['kic'] not in bad]
csv.DictWriter(open(out, 'w', newline=''), fieldnames=fn).writeheader()
with open(out, 'a', newline='') as f: csv.DictWriter(f, fieldnames=fn).writerows(rows)
for i in range(n):
    w = csv.DictWriter(open(f'{o}/part{i}.csv', 'w', newline=''), fieldnames=fn); w.writeheader()
    w.writerows(r for r in rows if zlib.crc32(r['kic'].encode()) % n == i)
PY
rm -f "$O/tovet_all.csv" "$O/sources.txt"

# Each row is vetted with its source's earlier search passes cut out (vet_periodic.py --siblings), as the search masked
# them; the siblings come from the whole CANDS file (all classes), not only the rows vetted. KB_VET_SIBLINGS=0: off
# (the behaviour before 2026-12-19). Needs CANDS's pass column.
SIBS=""
if [ "${KB_VET_SIBLINGS:-1}" != 0 ] && head -1 "$C" | tr -d '\r' | tr ',' '\n' | grep -qx pass; then
  cp "$C" "$O/siblings.csv" || die "copy siblings"; SIBS=$O/siblings.csv
fi
NROWS=$(($(wc -l < "$O/tovet.csv") - 1)); RC=0
if [ "$NROWS" -gt 0 ]; then
  pids=()
  for j in $(seq 0 $((J - 1))); do      # each worker gets its own outdir: vet_periodic.py writes one metrics.csv per outdir
    python3 tools/analysis/vet_periodic.py "$O/part$j.csv" --outdir "$O/vet$j" --cache "$O/cache" --kbonus --top 1000000000 \
      ${SIBS:+--siblings "$SIBS"} > "$O/vet$j.log" 2>&1 &
    pids+=($!)
  done
  for j in "${!pids[@]}"; do wait "${pids[$j]}" || { echo "vet_pilot: worker $j failed (see vet$j.log)" >&2; RC=1; }; done
  cat "$O"/vet[0-9]*.log > "$O/vet.log"
  NERR=$(grep -c ' error: ' "$O/vet.log" || true)   # vet_periodic.py catches per-candidate exceptions and still exits 0
  [ "$NERR" = 0 ] || { echo "vet_pilot: $NERR candidates ended in an error (e.g. a missing module); see vet.log" >&2; RC=1; }
  python3 - "$O" "$J" "$NROWS" <<'PY' || { echo "vet_pilot: metrics merge failed" >&2; RC=1; }
import csv, os, sys, glob, shutil
o, n, want = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); rows, fn = [], []
for j in range(n):
    d = f'{o}/vet{j}'; m = f'{d}/metrics.csv'
    if not os.path.isdir(d): continue
    if os.path.exists(m):
        with open(m, newline='') as f:
            rd = csv.DictReader(f)
            fn += [k for k in (rd.fieldnames or []) if k not in fn]   # union: workers' columns can differ
            rows += list(rd)
    for p in glob.glob(f'{d}/*.png'): shutil.move(p, f'{o}/vet/{os.path.basename(p)}')
if fn:
    with open(f'{o}/vet/metrics.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fn, restval=''); w.writeheader(); w.writerows(rows)
print(len(rows), 'metric rows merged of', want, file=sys.stderr)
sys.exit(0 if len(rows) == want else 1)                # every vetted row must come back exactly once
PY
  [ "$RC" = 0 ] && rm -rf "$O"/vet[0-9]* || true   # keep per-worker dirs and logs if anything failed
else
  echo "vet_pilot: no candidates to vet" >&2; : > "$O/vet.log"
fi
rm -f "$O"/part[0-9]*.csv
[ -n "${KEEP_CACHE:-}" ] || rm -rf "$O/cache"
exit $RC
