#!/bin/bash
# Inverted false alarms (fainv10k, 2,235 inverted detections) vetted by v2.3 and v2.4 (vet-v24 4c474b93) on the
# Oracle runner, 22 shards per version; summary printed. Run after the main06-09 re-vet in the same job.
set -o pipefail
mkdir -p "$OUT"; N=22; C=data/lists/scorecard_fainv10k_cands.csv
for i in $(seq 0 $((N - 1))); do head -1 $C > /tmp/fa_in$i.csv; tail -n +2 $C | awk -v n=$N -v i=$i '(NR - 1) % n == i' >> /tmp/fa_in$i.csv; done
for v in v23 v24; do
  f=tools/analysis/vet_periodic.py; [ $v = v23 ] && f=tools/analysis/vet_periodic_v23.py
  seq 0 $((N - 1)) | VET_TRANSFORM=invert F=$f V=$v nice -n 19 xargs -P $N -I{} bash -c \
    '$PY $F /tmp/fa_in{}.csv --outdir $OUT/fa_$V/s{} --cache $CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/fa_$V{}.log 2>&1; tail -1 /tmp/fa_$V{}.log'
done
$PY - "$OUT" <<'PYEOF'
import csv, glob, sys, collections, math
def wilson(k, n, z=1.96):
    if n == 0: return (float('nan'),) * 2
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)
res = {}
for v in ('v23', 'v24'):
    rows = [r for f in glob.glob(f'{sys.argv[1]}/fa_{v}/s*/metrics.csv') for r in csv.DictReader(open(f))]
    res[v] = {(r['kic'], r['period_d']): r for r in rows}
    k = sum(r.get('pass') == '1' for r in rows); lo, hi = wilson(k, 2235)
    print(f'FA {v}: {k} pass of 2235 expected ({len(rows)} rows) = {k/2235:.4f} [{lo:.4f}, {hi:.4f}]')
    print('  passes:', ' '.join(f"{r['kic']}:{float(r['period_d']):.2f}" for r in rows if r.get('pass') == '1'))
a, b = res['v23'], res['v24']
print('FA v23 pass -> v24 fail:', [k for k in a if a[k].get('pass') == '1' and b.get(k, {}).get('pass') != '1'])
print('FA v23 fail -> v24 pass:', [k for k in b if b[k].get('pass') == '1' and a.get(k, {}).get('pass') != '1'])
PYEOF
