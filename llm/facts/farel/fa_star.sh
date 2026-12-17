#!/bin/bash
# Reliability runs for one star (false-alarm channel at a candidate's strength): the star's light curves with its
# known transits masked (KR_MASK), searched as the main run did (export_tps.py -> Octave stitching -> kr_search, CPU
# fold here) after a noise transformation, and every robust detection in [PMIN, PMAX] vetted with the same vetter
# on the same transformed light curve (VET_TRANSFORM / VET_MASK / KR_YEAR_PERM).
# Usage: scripts/fa_star.sh KIC OUTDIR VARIANT...   VARIANT = id | inv | sNNNN | isNNNN
#   id: masks only (control, not a false-alarm draw); inv: inverted; sNNNN: year permutation NNNN (season kept);
#   isNNNN: permutation + inversion.  Env: KR_MASK (required), PMIN, PMAX (days), VET (vetter path).
set -o pipefail
KIC=$1; OUT=$2; shift 2
: "${KR_MASK:?KR_MASK required}"; PMIN=${PMIN:-10}; PMAX=${PMAX:-60}; VET=${VET:-tools/analysis/vet_periodic.py}
export KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=c OPENBLAS_NUM_THREADS=1
mkdir -p "$OUT" work
FITS=work/fits
if [ ! -s work/fits.ok ]; then   # download once: all long-cadence files from STScI's AWS mirror of MAST, else MAST
  KICP=$(printf '%09d' "$KIC"); pre=kepler/public/lightcurves/${KICP:0:4}/$KICP/; s3=https://stpubdata.s3.amazonaws.com
  mast=https://archive.stsci.edu/missions/kepler/lightcurves/${KICP:0:4}/$KICP/; mkdir -p $FITS
  curl -fsSL --retry 4 --max-time 60 "$s3/?list-type=2&prefix=$pre" -o work/listing.xml || { echo "listing failed"; exit 1; }
  for f in $(grep -o "<Key>${pre}kplr${KICP}-[0-9]*_llc.fits</Key>" work/listing.xml | sed -E 's#</?Key>##g; s#.*/##' | sort -u); do
    curl -fsSL --retry 5 --max-time 300 -o "$FITS/$f" "$s3/$pre$f" || curl -fsSL --retry 5 --max-time 300 -o "$FITS/$f" "$mast$f" \
      || { echo "download $f failed"; exit 1; }
  done
  n=$(ls $FITS/*_llc.fits 2>/dev/null | wc -l); [ "$n" -gt 0 ] || { echo "no light curves"; exit 1; }
  echo "$n" > work/fits.ok; echo "$n light-curve files"
fi
for V in "$@"; do
  W=work/$V; rm -rf "$W"; mkdir -p "$W"
  E=(); VT=""; VP=""
  case $V in
    id) ;;
    inv) E=(KR_INVERT=1); VT=invert ;;
    s????) VP=${V:1}; E=(KR_SCRAMBLE=1 KR_YEAR_PERM=$VP); VT=scramble ;;
    is????) VP=${V:2}; E=(KR_SCRAMBLE=1 KR_YEAR_PERM=$VP KR_INVERT=1 KR_FA_COMBO=1); VT=invert+scramble ;;
    *) echo "bad variant $V"; continue ;;
  esac
  t0=$(date +%s)
  env "${E[@]}" KR_MASK="$KR_MASK" python3 tools/export_tps.py $FITS "$W/table.txt" 1105 72531 "$KIC" > "$W/export.log" 2>&1 \
    || { echo "$V export failed"; tail -3 "$W/export.log"; continue; }
  timeout 5400 octave-cli -q --eval "addpath('$PWD/tests/octave/pilot'); stitch_dump('$W/table.txt', $KIC, '$W/dump');" > "$W/octave.log" 2>&1 \
    || { echo "$V octave failed"; tail -5 "$W/octave.log"; continue; }
  t1=$(date +%s)
  KR_MIN_PERIOD=$PMIN KR_MAX_PERIOD=$PMAX KR_PASSES=6 timeout 14000 ./build/kr_search_cpu "$W/dump" > "$W/fold.txt" 2> "$W/fold.err" \
    || { echo "$V search failed"; tail -3 "$W/fold.err"; continue; }
  t2=$(date +%s)
  grep -E '^(tce|star) ' "$W/fold.txt" > "$OUT/$V.search.txt"
  # robust detections in range (false_alarm.py's definition) -> vetter input
  python3 - "$W/fold.txt" "$PMIN" "$PMAX" > "$W/cands.csv" <<'PY'
import sys, math
rows = [l.split() for l in open(sys.argv[1]) if l.startswith('tce ')]
lo, hi = float(sys.argv[2]), float(sys.argv[3])
print('kic,period_d,epoch_mjd,duration_h,mes')
rows.sort(key=lambda f: int(f[2]))
for i, f in enumerate(rows):
    kv = {f[j]: f[j + 1] for j in range(10, len(f) - 1, 2)}
    det = kv.get('det', '1') == '1'
    mes, P, E, dur, nev, mwo = float(f[4]), float(f[5]), float(f[6]), float(f[3]), int(f[7]), float(f[9])
    mu = float(kv.get('mes_unmasked', 'nan'))
    if det and nev >= 3 and mwo >= 7.1 and (math.isnan(mu) or mu >= 7.1) and lo <= P <= hi:
        print(f'{f[1]},{P},{E},{dur},{mes}')
PY
  n=$(($(wc -l < "$W/cands.csv") - 1))
  if [ "$n" -gt 0 ]; then
    VET_TRANSFORM=$VT VET_MASK="$KR_MASK" KR_YEAR_PERM=${VP:-3210} python3 "$VET" "$W/cands.csv" --outdir "$W/vet" --cache work/vcache \
      --min-events 3 --known data/known/dr25_koi_ephem.csv > "$W/vet.log" 2>&1 || { echo "$V vet failed"; tail -5 "$W/vet.log"; }
    cp "$W/cands.csv" "$OUT/$V.cands.csv"; cp "$W"/vet/metrics.csv "$OUT/$V.vet.csv" 2>/dev/null
  fi
  echo "$V done: $n robust detections in [$PMIN, $PMAX] d; stitch $((t1 - t0)) s, search $((t2 - t1)) s"
  echo "$V $n $((t1 - t0)) $((t2 - t1))" >> "$OUT/timing.txt"
  rm -rf "$W/dump"
done
