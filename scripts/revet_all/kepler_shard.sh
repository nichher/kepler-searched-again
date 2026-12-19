#!/bin/bash
# Re-vet one shard of the Kepler search batches (main run, pilot, coverage retries, fa* controls) with this tree's
# vet_periodic.py: every robust row (batch_candidates.py) with --siblings (all the star's detections of the batch),
# plus the rows that have siblings again without. Usage: kepler_shard.sh NSHARDS SHARD OUTDIR PROCS STAGES...
# Nothing star-level is printed: per-row lines go to OUTDIR (encrypted by the workflow).
set -uo pipefail
N=$1; I=$2; O=$(realpath -m "$3"); P=$4; shift 4; STAGES="$*"
ROOT=$(cd "$(dirname "$0")/../.." && pwd); cd "$ROOT"
PY=${PY:-python3}; W=$(mktemp -d); C=$W/lc; mkdir -p "$O/rows" "$O/logs" "$C"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
VET_ARGS="--min-events 3 --known data/known/dr25_koi_ephem.csv"
git fetch -q --filter=blob:none --depth=1 origin +pilot-results:refs/ra/res || exit 1
git fetch -q --filter=blob:none --depth=1 origin +data:refs/ra/data || exit 1
git cat-file blob refs/ra/data:data/dr25_tce.csv > "$W/tce.csv" && git cat-file blob refs/ra/data:data/dr25_koi.csv > "$W/koi.csv" || exit 1
git ls-tree -r -l refs/ra/res -- results/ > "$W/tree.txt"
# the duration-vs-density check's DR25 stellar table, fetched once (vet_periodic would silently switch the check off
# when a fetch fails; 4 processes fetching at once would race)
export VET_STELLAR=$W/dr25_stellar.csv
for t in 1 2 3 4 5; do
  $PY -c "import sys; sys.path.insert(0, 'tools/analysis'); import stellar_density as sd; sd.fetch_dr25_stellar('$VET_STELLAR')" 2>/dev/null && [ -s "$VET_STELLAR" ] && break
  sleep $((t * 20))
done
[ -s "$VET_STELLAR" ] || { echo "DR25 stellar table unavailable"; exit 1; }
$PY scripts/revet_all/assign.py "$W/tree.txt" "$N" "$I" $STAGES > "$O/keys.txt"
echo "shard $I/$N: $(wc -l < "$O/keys.txt") batches"
nb=0; nfail=0
while read -r key; do
  stage=${key%%/*}; b=${key##*/}; pod=${key#*/}; pod=${pod%/*}; tag=$(echo "$key" | tr '/' '_')
  [ -s "$O/rows/$tag.sib.csv" ] && continue
  B=$W/b; rm -rf "$B"; mkdir -p "$B/stage/$pod/batches" "$B/v"
  if ! git cat-file blob "refs/ra/res:results/$stage/$pod/batches/$b.tgz" > "$B/stage/$pod/batches/$b.tgz" ||
     ! bash tools/analysis/unpack_results.sh "$B/stage" "$B/un" > "$O/logs/$tag.unpack" 2>&1 ||
     ! $PY tools/analysis/batch_candidates.py "$B/un" --tce "$W/tce.csv" --koi "$W/koi.csv" --out "$B/cands.csv" 2> "$O/logs/$tag.cands" ||
     ! $PY scripts/revet_all/sibrows.py "$B/un" "$B/sib.csv"; then echo "$key prep" >> "$O/failed.txt"; nfail=$((nfail+1)); continue; fi
  $PY - "$B/cands.csv" "$B/robust.csv" <<'PY'
import csv, sys
r = list(csv.DictReader(open(sys.argv[1]))); fn = list(r[0].keys()) if r else ['kic']
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), fieldnames=fn); w.writeheader(); w.writerows(x for x in r if x['robust'] == '1')
PY
  read -r nrow nns < <($PY scripts/revet_all/split.py "$B/robust.csv" "$B/sib.csv" "$B/v" "$P")
  case "$stage" in fainv*) export VET_TRANSFORM=invert ;; fascr*) export VET_TRANSFORM=scramble ;; *) unset VET_TRANSFORM ;; esac
  for mode in sib nosib; do
    if [ "$mode" = sib ]; then pre=in; extra="--siblings $B/sib.csv"; else pre=nosib; extra=""; fi
    for j in $(seq 0 $((P - 1))); do
      [ "$(wc -l < "$B/v/$pre$j.csv")" -gt 1 ] || continue
      $PY scripts/revet_all/runvet.py "$B/v/$pre$j.csv" --outdir "$B/v/o_$pre$j" --cache "$C" $VET_ARGS $extra > /dev/null 2> "$B/v/log_$pre$j" &
    done; wait
    for j in $(seq 0 $((P - 1))); do
      [ "$(wc -l < "$B/v/$pre$j.csv")" -gt 1 ] || continue
      $PY scripts/revet_all/join.py "$B/v/$pre$j.csv" "$B/v/o_$pre$j/metrics.csv" "$B/v/j_$pre$j.csv" stage="$stage" key="$key" sib="$mode" > /dev/null \
        || { echo "$key join $mode $j" >> "$O/failed.txt"; nfail=$((nfail+1)); }
    done
  done
  cat "$B"/v/log_* > "$O/logs/$tag.vet" 2>/dev/null
  $PY - "$O/rows/$tag" "$B"/v/j_*.csv <<'PY'
import csv, sys
o = sys.argv[1]; rows = {'sib': [], 'nosib': []}
for f in sys.argv[2:]:
    for r in csv.DictReader(open(f)): rows[r['sib']].append(r)
for m, rr in rows.items():
    keys = []
    for r in rr: keys += [k for k in r if k not in keys]
    with open(f'{o}.{m}.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys or ['kic'], restval=''); w.writeheader(); w.writerows(rr)
PY
  cp "$B/sib.csv" "$O/rows/$tag.allsib.csv"
  rm -rf "$C"/*; nb=$((nb + 1))
  echo "batch $nb done: $nrow robust rows, $nns with siblings"
done < "$O/keys.txt"
rm -rf "$W"
echo "shard $I: $nb batches vetted, $nfail failures"
