#!/bin/bash
# Re-vet one shard of KBonus background-source rows (class 'new', pass <= 3, P < 30 d, as vet_pilot.sh / vet_shard.sh)
# with this tree's vet_periodic.py --kbonus --siblings CANDS, plus the rows with siblings again without.
# Usage: kb_shard.sh CANDS.csv MODE NSHARDS SHARD OUTDIR PROCS     MODE: normal (real), invert (flip), scramble
# Light curves as before: kbonus_to_llc.py (flat, psffrac >= 0.5, >= 2 quarters), then cache_variant.py for invert /
# scramble (the B02 vetting, tools/bigrun/vet_shard.sh). Nothing star-level is printed.
set -uo pipefail
CANDS=$(realpath "$1"); MODE=$2; N=$3; I=$4; O=$(realpath -m "$5"); P=$6
ROOT=$(cd "$(dirname "$0")/../.." && pwd); cd "$ROOT"
PY=${PY:-python3}; LIST=$(realpath data/lists/kbonus_full.txt); W=$(mktemp -d); mkdir -p "$O/rows" "$O/logs" "$W/real" "$W/prep" "$W/v"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
$PY - "$CANDS" "$W/shard.csv" "$N" "$I" <<'PY' || exit 1
import csv, sys, zlib
src, out, n, i = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rd = csv.DictReader(open(src)); fn = rd.fieldnames
keep = [r for r in rd if r['class'] == 'new' and int(r['pass']) <= 3 and float(r['period_d']) < 30
        and zlib.crc32(r['kic'].encode()) % n == i]
w = csv.DictWriter(open(out, 'w', newline=''), fieldnames=fn); w.writeheader(); w.writerows(keep)
print(len(keep), 'rows on', len({r['kic'] for r in keep}), 'sources in this shard')
PY
fetch1() {
  local pid=$1 path d=$W/real/$(printf %09d "$1")
  path=$(awk -v p="$pid" '$1 == p { print $3; exit }' "$LIST"); [ -n "$path" ] || return 1
  mkdir -p "$d" && curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$d/kb.fits" \
    "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" || { rm -rf "$d"; return 1; }
  $PY tools/kbonus/kbonus_to_llc.py "$d/kb.fits" "$d" "$pid" --flux flat --min-psffrac 0.5 --min-quarters 2 > /dev/null 2>&1 || { rm -rf "$d"; return 1; }
  rm -f "$d/kb.fits"
  $PY scripts/revet_all/cache_variant.py "$d" "$W/prep" "$MODE" > /dev/null 2>&1 || return 1
  rm -rf "$d"
}
export -f fetch1; export W LIST MODE PY
tail -n +2 "$W/shard.csv" | cut -d, -f1 | sort -u > "$W/src.txt"
xargs -P 6 -I{} bash -c 'fetch1 {}' < "$W/src.txt"
: > "$O/fetch_failed.txt"
while read -r p; do [ -s "$W/prep/$(printf %09d "$p")/MANIFEST" ] || echo "$p" >> "$O/fetch_failed.txt"; done < "$W/src.txt"
echo "sources $(wc -l < "$W/src.txt"), fetch failed $(wc -l < "$O/fetch_failed.txt")"
$PY - "$W/shard.csv" "$O/fetch_failed.txt" "$W/ok.csv" <<'PY'
import csv, sys
bad = set(open(sys.argv[2]).read().split()); rd = csv.DictReader(open(sys.argv[1])); fn = rd.fieldnames
w = csv.DictWriter(open(sys.argv[3], 'w', newline=''), fieldnames=fn); w.writeheader(); w.writerows(r for r in rd if r['kic'] not in bad)
PY
read -r nrow nns < <($PY scripts/revet_all/split.py "$W/ok.csv" "$CANDS" "$W/v" "$P")
echo "rows $nrow, with siblings $nns"
for mode in sib nosib; do
  if [ "$mode" = sib ]; then pre=in; extra="--siblings $CANDS"; else pre=nosib; extra=""; fi
  for j in $(seq 0 $((P - 1))); do
    [ "$(wc -l < "$W/v/$pre$j.csv")" -gt 1 ] || continue
    $PY scripts/revet_all/runvet.py "$W/v/$pre$j.csv" --outdir "$W/v/o_$pre$j" --cache "$W/prep" --kbonus --top 1000000000 $extra \
      > /dev/null 2> "$O/logs/vet_$pre$j.log" &
  done; wait
  for j in $(seq 0 $((P - 1))); do
    [ "$(wc -l < "$W/v/$pre$j.csv")" -gt 1 ] || continue
    $PY scripts/revet_all/join.py "$W/v/$pre$j.csv" "$W/v/o_$pre$j/metrics.csv" "$O/rows/${mode}_$j.csv" set=kb mode="$MODE" sib="$mode" > /dev/null \
      || echo "join $mode $j" >> "$O/failed.txt"
  done
done
rm -rf "$W"
echo "shard $I done"
