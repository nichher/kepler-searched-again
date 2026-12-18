#!/bin/bash
# Vet one shard of a big-run false-alarm pass on a free runner (docs/bigrun_plan.md, post-processing step 2-3).
# Usage: vet_shard.sh CANDS.csv MODE OUTDIR NSHARDS SHARD   (MODE: invert for the flip pass, scramble, normal)
#   CANDS: tools/kbonus/pilot_summary.py output for the pass, classified on the whole stage set (the 'systematic'
#   class depends on the ensemble). Rows of every NSHARDS-th source (CRC32 of the id) are vetted: the source's KBonus
#   file is downloaded and converted once (same settings as the search), transformed with tools/bigrun/cache_variant.py
#   exactly as the pass searched it, then tools/kbonus/vet_pilot.sh (vet_periodic.py --kbonus) runs on the prepared
#   cache. VET_TREES (default ".") lists source trees to run vet_pilot.sh from (e.g. ". vq" for v2.4 and v2.5);
#   each writes OUTDIR/<tree name>/.
# env: KB_LIST (paths), KB_FLUX, KB_MIN_PSFFRAC, KB_MIN_QUARTERS, VET_JOBS
set -uo pipefail
C=$(realpath "$1"); MODE=$2; O=$(realpath -m "$3"); N=$4; I=$5
LIST=$(realpath "${KB_LIST:-data/lists/kbonus_full.txt}")
mkdir -p "$O/real" "$O/prep"
python3 - "$C" "$O/shard.csv" "$N" "$I" <<'PY' || exit 1
import csv, sys, zlib
src, out, n, i = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rd = csv.DictReader(open(src)); fn = rd.fieldnames
keep = [r for r in rd if r['class'] == 'new' and int(r['pass']) <= 3 and float(r['period_d']) < 30
        and zlib.crc32(r['kic'].encode()) % n == i]
w = csv.DictWriter(open(out, 'w', newline=''), fieldnames=fn); w.writeheader(); w.writerows(keep)
print(len(keep), 'rows on', len({r['kic'] for r in keep}), 'sources in this shard', file=sys.stderr)
PY
fetch1() {   # pid: real converted quarters in $O/real/<pid09>, then the pass's transformation in $O/prep/<pid09>
  local pid=$1 path d=$O/real/$(printf %09d "$1")
  path=$(awk -v p="$pid" '$1 == p { print $3; exit }' "$LIST"); [ -n "$path" ] || { echo "fetch $pid: not in list" >&2; return 1; }
  mkdir -p "$d" && curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$d/kb.fits" \
    "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" || { echo "fetch $pid: download failed" >&2; rm -rf "$d"; return 1; }
  python3 tools/kbonus/kbonus_to_llc.py "$d/kb.fits" "$d" "$pid" --flux "${KB_FLUX:-flat}" --min-psffrac "${KB_MIN_PSFFRAC:-0.5}" \
    --min-quarters "${KB_MIN_QUARTERS:-2}" > "$d/convert.log" 2>&1 || { echo "fetch $pid: convert failed" >&2; rm -rf "$d"; return 1; }
  rm -f "$d/kb.fits"
  python3 tools/bigrun/cache_variant.py "$d" "$O/prep" "$MODE" || { echo "fetch $pid: cache_variant failed" >&2; return 1; }
  rm -rf "$d"
}
export -f fetch1; export O LIST MODE
tail -n +2 "$O/shard.csv" | cut -d, -f1 | sort -u | xargs -P 6 -I{} bash -c 'fetch1 {}'
rc=0
for t in ${VET_TREES:-.}; do
  name=$(basename "$(cd "$t" && pwd)"); [ "$t" = . ] && name=v24
  D=$O/$name; mkdir -p "$D"; cp -r "$O/prep" "$D/cache"
  ( cd "$t" && KB_VET_MODE=$MODE KB_LIST=$LIST KEEP_CACHE=1 bash tools/kbonus/vet_pilot.sh "$O/shard.csv" "$D" $([ "$MODE" = invert ] && echo invert) ) \
    > "$D/driver.log" 2>&1 || { echo "vet_shard: vet_pilot failed in $t (see $D/driver.log)" >&2; rc=1; }
  rm -rf "$D/cache"
  tail -2 "$D/driver.log"
done
rm -rf "$O/prep" "$O/real"
exit $rc
