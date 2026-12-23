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
FX=(); [ "${INJFA_FAST:-0}" = 1 ] && FX=(KR_NO_FOLD=1)
env "${FX[@]}" KR_INJ_LD="$P,$T0,$MES,$DUR,$B,$K0,$U1,$U2" KR_INJ_SPEC_OUT=$O/spec.txt CMB_PASSES=real CMB_EXTRA_DURATIONS="" FORCE=1 \
  WORK_ROOT=$R/work/$ID timeout -k 60 "${STAR_TIMEOUT:-5400}" bash "$ROOT/scripts/combined_star.sh" "$KIC" "$O/run" > "$O/search.log" 2>&1
echo "search rc $?" >> "$O/err.txt"
res=$O/run/p_real/stars/$KIC.txt
if [ "${INJFA_FAST:-0}" = 1 ]; then
  # FAST mode (KR_NO_FOLD=1: whitening only, no period search): kr_search's injmes line gives the MES measured at the
  # injected ephemeris (meas, meas_dur). One row at the injected P / epoch with that duration and MES is vetted the same
  # way (vetter v2.6.5, its own --siblings row only). The search step itself is calibrated by the full-search injections.
  if [ -s "$res" ] && head -1 "$res" | grep -q "^status $KIC fallback no-fold" && [ -s "$O/spec.txt" ]; then
    awk -v k="$KIC" -v t0="$T0" '$1 == "injmes" { for (i = 1; i < NF; i++) { if ($i == "meas") m = $(i + 1); if ($i == "meas_dur") d = $(i + 1) }
        P = $4 }
      END { if (m == "" || m == "nan" || m + 0 <= 0) exit 1
            print "kic,pass_,period_d,epoch_mjd,duration_h,mes,events,max_ses,mes_without_max,mes_unmasked,robust,star_has_dr25,pass" > "/dev/stderr"
            printf "%s,1,%s,%s,%s,%s,0,nan,%s,%s,1,0,1\n", k, P, t0, d, m, m, m }' "$res" 2> "$O/hdr.csv" > "$O/row.csv" \
      && cat "$O/hdr.csv" "$O/row.csv" > "$O/vetin.csv" \
      && { echo "kic,pass,period_d,epoch_mjd,duration_h"; awk -F, '{ print $1 ",1," $3 "," $4 "," $5 }' "$O/row.csv"; } > "$O/sib.csv" \
      && python3 "$HERE/injfa_vetcache.py" "$VETDIR" "$CACHE" "$KIC" "$O/spec.txt" >> "$O/err.txt" 2>&1 \
      && ( cd "$VETDIR" && OMP_NUM_THREADS=1 timeout 1800 python3 tools/analysis/vet_periodic.py "$O/vetin.csv" --outdir "$O/vet" --cache "$CACHE" \
             --min-events 3 --known data/known/dr25_koi_ephem.csv --siblings "$O/sib.csv" > /dev/null 2>> "$O/vet.log" )
    echo "fastvet rc $?" >> "$O/err.txt"; rm -f "$O"/vet/*.png
  fi
elif [ -s "$res" ] && head -1 "$res" | grep -q "^status $KIC ok" && [ -s "$O/spec.txt" ]; then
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
  # the star's own data span, for the coverage rule (file list only; a failure is logged and recorded as "span": null)
  python3 "$HERE/injfa_rows.py" span "$VETDIR" "$KIC" > "$O/span.txt" 2>> "$O/err.txt" || rm -f "$O/span.txt"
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
if grep -q "^status $KIC \(ok\|fallback no-fold\)" "$res" 2>/dev/null; then rm -rf "$O"; else rm -rf "$O/run/p_real/stars" "$O/st" "$O/un"; fi
