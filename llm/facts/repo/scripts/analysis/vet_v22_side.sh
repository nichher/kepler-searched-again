#!/bin/bash
# Side-by-side re-vet: the frozen v2.2 vetter (tools/analysis/vet_periodic_v22.py, a copy of vet_periodic.py at
# 9380c69) on the same CANDIDATES and VET_ARGS as the vetting step, which runs the current vetter. Prints each
# row with the prefix "v22," (artifact downloads are not available to the reader). Run by vet-oracle.yml when
# vet.conf sets ORACLE_SCRIPT to this file.
set -u
PY=${PY:-python3}
source vet.conf
n=$(( $(wc -l < "$CANDIDATES") - 1 ))
mkdir -p "$OUT/v22"
for i in $(seq 0 $((n - 1))); do
  head -1 "$CANDIDATES" > "$OUT/v22/in$i.csv"; tail -n +2 "$CANDIDATES" | sed -n "$((i + 1))p" >> "$OUT/v22/in$i.csv"
done
seq 0 $((n - 1)) | nice -n 19 xargs -P 20 -I{} bash -c \
  "$PY tools/analysis/vet_periodic_v22.py $OUT/v22/in{}.csv --outdir $OUT/v22/o{} --cache ${CACHE:-lc_cache} ${VET_ARGS:-} > $OUT/v22/log{}.txt 2>&1"
$PY - "$OUT/v22" <<'PYEOF'
import csv, glob, sys
c = 'kic,period_d,pass,fails,warn,n_tr,depth_ppm,snr,n_clip,half_z,season_p,season_minfrac,ph05_snr,ph05_frac'.split(',')
print('v22,' + ','.join(c))
for f in sorted(glob.glob(sys.argv[1] + '/o*/metrics.csv'), key=lambda f: int(f.split('/o')[-1].split('/')[0])):
    for r in csv.DictReader(open(f)):
        print('v22,' + ','.join(str(r.get(k, '')).replace(',', ';') for k in c))
PYEOF
