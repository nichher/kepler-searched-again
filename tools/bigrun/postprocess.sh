#!/bin/bash
# Post-processing for a big-run output directory (scripts/bigrun_star.sh; docs/bigrun_plan.md). Runs on the GPU
# machine once its stars are done (BR_VET=1 in scripts/pilot_pod_run.sh) or later on a CPU runner (free GitHub
# runner / Oracle) from the collected results plus a fresh fetch. Per pass (normal, flip, scramble):
#   1. tools/kbonus/pilot_summary.py --chance-coinc: classify detections (leak / target / systematic / new);
#      known signals from KNOWN (scripts/analysis/known_signals_all.sh output, incl. the confirmed-planet table)
#   2. vetter caches prepared from the big-run cache with the SAME transformation the pass searched
#      (tools/bigrun/cache_variant.py: normal | invert | scramble), so nothing is downloaded again and a false-alarm
#      pass is never vetted on the real light curve
#      (off-machine, a source whose cache is gone is downloaded and converted once more, the same way)
#   3. tools/kbonus/vet_pilot.sh (vet_periodic.py v2.4 --kbonus) on the 'new' detections
# Then: tools/bigrun/glitch_veto.py on all passes; injection-recovery table from p_inject; tools/bigrun/gostop.py
# (flipped / scrambled control vs real, by period and MES bin). Self-lensing filter (tools/bigrun/slb/) runs on the
# vetted flip pass off-machine (needs Gaia stellar parameters; see docs/bigrun_plan.md).
# Usage: postprocess.sh OUTDIR LIST [KNOWN.csv]   env: BR_CACHE (default /root/brcache), VET_JOBS
set -uo pipefail
OUT=$1; LIST=$2; KNOWN=${3:-data/known/all_known_signals.csv}
CACHE=${BR_CACHE:-/root/brcache}; P=$OUT/post; mkdir -p "$P"
refetch() {   # refetch PID DIR: the source's KBonus file -> converted quarters in DIR (same settings as the search)
  local pid=$1 d=$2 path
  path=$(awk -v p="$pid" '$1 == p { print $3; exit }' "$LIST"); [ -n "$path" ] || return 1
  mkdir -p "$d" && curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$d/kb.fits" \
    "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" || { rm -rf "$d"; return 1; }
  python3 tools/kbonus/kbonus_to_llc.py "$d/kb.fits" "$d" "$pid" --flux "${KB_FLUX:-flat}" --min-psffrac "${KB_MIN_PSFFRAC:-0.5}" \
    --min-quarters "${KB_MIN_QUARTERS:-2}" > "$d/convert.log" 2>&1 || { rm -rf "$d"; return 1; }
  rm -f "$d/kb.fits"
}
rc=0
for pass in normal flip scramble; do
  R=$OUT/p_$pass; [ -d "$R/stars" ] || continue
  D=$P/$pass; mkdir -p "$D/cache"
  python3 tools/kbonus/pilot_summary.py "$LIST" "$R" --known "$KNOWN" --chance-coinc --out "$D/cands.csv" > "$D/summary.txt" 2>&1 \
    || { echo "postprocess: summary failed for $pass" >&2; rc=1; continue; }
  # 'new' rows at a known signal's period (any epoch): never claim these without a look (known-list epochs and
  # durations are not all reliable, EB secondaries are not listed)
  python3 - "$D/cands.csv" > "$D/new_at_known_period.csv" <<'PY'
import csv, sys
rows = [r for r in csv.DictReader(open(sys.argv[1])) if r['class'] == 'new' and r.get('known_period_only')]
w = csv.writer(sys.stdout); w.writerow(['kic', 'pass', 'mes', 'period_d', 'epoch_mjd', 'known_period_only'])
for r in rows: w.writerow([r[k] for k in ('kic', 'pass', 'mes', 'period_d', 'epoch_mjd', 'known_period_only')])
print(f'{len(rows)} new rows at a known period', file=sys.stderr)
PY
  mode=normal; [ "$pass" = flip ] && mode=invert; [ "$pass" = scramble ] && mode=scramble
  python3 - "$D/cands.csv" > "$D/vet_sources.txt" <<'PY'
import csv, sys
print('\n'.join(sorted({r['kic'] for r in csv.DictReader(open(sys.argv[1]))
                        if r['class'] == 'new' and int(r['pass']) <= 3 and float(r['period_d']) < 30})))
PY
  while read -r pid; do
    [ -n "$pid" ] || continue
    src=$CACHE/$(printf %09d "$pid")
    # off-machine (cache gone): download and convert once, exactly as scripts/bigrun_star.sh did, then transform
    [ -s "$src/MANIFEST" ] || refetch "$pid" "$src" || { echo "postprocess: cannot fetch $pid ($pass)" >&2; continue; }
    python3 tools/bigrun/cache_variant.py "$src" "$D/cache" "$mode" || echo "postprocess: cache_variant failed for $pid ($pass)" >&2
  done < "$D/vet_sources.txt"
  KB_VET_MODE=$mode KB_LIST=$LIST bash tools/kbonus/vet_pilot.sh "$D/cands.csv" "$D" $([ "$pass" = flip ] && echo invert) \
    > "$D/driver.log" 2>&1 || { echo "postprocess: vetting failed for $pass (see $D/driver.log)" >&2; rc=1; }
done
python3 tools/bigrun/glitch_veto.py "$OUT" --cache "$CACHE" --out "$P/glitch_veto.csv" || rc=1
if [ -d "$OUT/p_inject/stars" ]; then
  grep -h '^injmes' "$OUT"/p_inject/stars/*.txt > "$P/injmes.txt" 2>/dev/null || true
  python3 tools/bigrun/gostop.py "$P" --injmes "$P/injmes.txt" > "$P/gostop.txt" || rc=1
else
  python3 tools/bigrun/gostop.py "$P" > "$P/gostop.txt" || rc=1
fi
cat "$P/gostop.txt"
exit $rc
