#!/bin/bash
# injfa_one.sh ID KIC P T0_MJD MES DUR_H B K0 U1 U2 : one injection-recovery trial for the false-alarm posterior.
#   1. scripts/combined_star.sh, real pass only, the 14 DR25 durations (CMB_PASSES=real CMB_EXTRA_DURATIONS=""), i.e. the
#      search of the main run / combined pass unchanged, on the star's light curve with ONE limb-darkened transit injected
#      by tools/export_tps.py (KR_INJ_LD: depth for the target MES; KR_INJ_SPEC_OUT: the injected parameters)
#   2. the vet-live path: unpack_results.sh -> batch_candidates.py (DR25 TCE/KOI matches dropped) -> --siblings rows ->
#      vet_periodic.py (v2.6.5, VETDIR) on the robust rows matching the injected ephemeris, with the same transit
#      injected into the vetter's FITS cache (scripts/injfa_vetcache.py)
#   3. one JSON line appended to $R/results.jsonl (scripts/injfa_rows.py record)
# Env: R (results dir), VETDIR (vetter tree, vet-live-run 765cb1a4), TCE, KOI (DR25 lists), VET_STELLAR, STAR_TIMEOUT.
set -u
ID=$1; KIC=$2; P=$3; T0=$4; MES=$5; DUR=$6; B=$7; K0=$8; U1=$9; U2=${10}
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/.." && pwd)
O=$R/s/$ID; rm -rf "$O"; mkdir -p "$O"
CACHE=$R/cache/$ID   # per injection: the same star may be drawn twice (concurrent workers)
: > "$O/err.txt"
KR_INJ_LD="$P,$T0,$MES,$DUR,$B,$K0,$U1,$U2" KR_INJ_SPEC_OUT=$O/spec.txt CMB_PASSES=real CMB_EXTRA_DURATIONS="" FORCE=1 \
  WORK_ROOT=$R/work/$ID timeout -k 60 "${STAR_TIMEOUT:-5400}" bash "$ROOT/scripts/combined_star.sh" "$KIC" "$O/run" > "$O/search.log" 2>&1
echo "search rc $?" >> "$O/err.txt"
res=$O/run/p_real/stars/$KIC.txt
if [ -s "$res" ] && head -1 "$res" | grep -q "^status $KIC ok" && [ -s "$O/spec.txt" ]; then
  mkdir -p "$O/st/pod/batches"
  tar czf "$O/st/pod/batches/b0000.tgz" -C "$O/run/p_real" stars $( [ -d "$O/run/p_real/fail" ] && echo fail )
  bash "$VETDIR/tools/analysis/unpack_results.sh" "$O/st" "$O/un" > /dev/null 2>> "$O/err.txt"
  python3 "$VETDIR/tools/analysis/batch_candidates.py" "$O/un" --tce "$TCE" --koi "$KOI" --out "$O/cands.csv" 2>> "$O/err.txt"
  # vet_live.sh's --siblings rows: every detection of the star
  python3 - "$O/un" "$O/sib.csv" "$VETDIR" <<'PYS' 2>> "$O/err.txt"
import csv, sys
sys.path.insert(0, sys.argv[3] + '/tools/analysis')
import kr_common as kc
status, lines = kc.read_results([sys.argv[1]])
with open(sys.argv[2], 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['kic', 'pass', 'period_d', 'epoch_mjd', 'duration_h'])
    for k in status:
        if status[k][0] != 'ok': continue
        for d in kc.passes(lines.get(k, []), 6):
            if d['det']: w.writerow([k, d['ps'], d['P'], d['E'], d['dur']])
PYS
  n=$(python3 "$HERE/injfa_rows.py" match "$VETDIR" "$O/cands.csv" "$O/spec.txt" "$O/vetin.csv" 2>> "$O/err.txt")
  if [ "${n:-0}" -gt 0 ]; then
    python3 "$HERE/injfa_vetcache.py" "$VETDIR" "$CACHE" "$KIC" "$O/spec.txt" >> "$O/err.txt" 2>&1
    ( cd "$VETDIR" && OMP_NUM_THREADS=1 timeout 1800 python3 tools/analysis/vet_periodic.py "$O/vetin.csv" --outdir "$O/vet" --cache "$CACHE" \
        --min-events 3 --known data/known/dr25_koi_ephem.csv --siblings "$O/sib.csv" > /dev/null 2>> "$O/vet.log" )
    echo "vet rc $?" >> "$O/err.txt"
    rm -f "$O"/vet/*.png
  fi
fi
rm -rf "$CACHE" "$R/work/$ID"
python3 "$HERE/injfa_rows.py" record "$VETDIR" "$ID" "$KIC" "$O" >> "$R/results.jsonl"
# keep only small diagnostics of failures
if grep -q "^status $KIC ok" "$res" 2>/dev/null; then rm -rf "$O"; else rm -rf "$O/run/p_real/stars" "$O/st" "$O/un"; fi
