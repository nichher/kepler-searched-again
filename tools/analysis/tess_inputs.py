"""Candidates for tess_check.py: the passing rows of the live vetting (branch vet-live, out/<stage>/.../*.csv,
pass == 1) whose period does not match any signal in data/known/all_known_signals.csv (KOI, DR24/DR25/Q1Q16 TCE,
Kirk 2016 EB) at the same KIC, ratio 1/5..5 within 0.3%.  One row per (kic, period to 0.01 d), highest SNR kept.
Usage: tess_inputs.py OUT_DIR... --known data/known/all_known_signals.csv --out tess_in.csv"""
import argparse, csv, glob, os
from collections import defaultdict

ap = argparse.ArgumentParser(); ap.add_argument('dirs', nargs='+'); ap.add_argument('--known', required=True); ap.add_argument('--out', required=True)
a = ap.parse_args()
known = defaultdict(list)
for r in csv.DictReader(open(a.known, newline='')):
    try: known[r['kic']].append((r['source'], r['label'], float(r['period_d'])))
    except ValueError: pass
RATIOS = (1, 2, 3, 4, 5, 1/2, 1/3, 1/4, 1/5, 3/2, 2/3)
best = {}
for d in a.dirs:
    for p in glob.glob(os.path.join(d, '**', '*.csv'), recursive=True):
        for r in csv.DictReader(open(p, newline='')):
            if r.get('pass') != '1': continue
            P = float(r['period_d'])
            if any(abs(P / (q * n) - 1) < 0.003 for _, _, q in known[r['kic']] for n in RATIOS): continue
            key = (r['kic'], round(P, 2))
            if key not in best or float(r['snr']) > float(best[key]['snr']):
                r['batch'] = os.path.relpath(p, d); best[key] = r
cols = ['kic', 'period_d', 'epoch_mjd', 'duration_h', 'depth_ppm', 'n_tr', 'snr', 'warn', 'batch']
rows = sorted(best.values(), key=lambda r: -float(r['snr']))
with open(a.out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction='ignore'); w.writeheader(); w.writerows(rows)
print(f'{len(rows)} candidates')
