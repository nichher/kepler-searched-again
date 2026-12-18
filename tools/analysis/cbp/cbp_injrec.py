"""Injection recovery for the CBP search (v2 injection mode: one transit string per star).
Inputs: injected-run events (with kind='inj' truth rows) and the thresholds from the real run's flipped control.
A truth transit counts as recovered singly if a clean dip (n_detrend >= 2, gap >= 0.3 d, cover >= 0.75) lies
within max(0.3 d, dur/2) with SNR >= THR1. A string counts as recovered by grouping if cbp_qats on the injected
run finds, for that star, a dip string with S >= THRS containing >= 2 truth transits.
THR1 may be a number or the OUT_PREFIX_thr.json of cbp_group.py (duration-binned).
Usage: cbp_injrec.py EV_INJ.csv INJ_STRINGS.csv THR1|THR.json THRS"""
import csv, sys, collections, numpy as np

import json
evf, strf, thrS = sys.argv[1], sys.argv[2], float(sys.argv[4])
if sys.argv[3].endswith('.json'):      # duration-binned thresholds from cbp_group.py
    _tj = json.load(open(sys.argv[3]))
    def thr_of(d): return next(t for (lo, hi), t in zip(_tj['bins'], _tj['thr']) if lo <= d < hi)
else:
    def thr_of(d, _t=float(sys.argv[3])): return _t
ev = list(csv.DictReader(open(evf)))
truth = collections.defaultdict(list); dips = collections.defaultdict(list)
for e in ev:
    if e['kind'] == 'inj':
        truth[e['kic']].append(e)
    elif e['kind'] == 'dip' and float(e['gap_dist_d']) >= 0.3 and float(e['cover']) >= 0.75 and int(e['n_detrend'] or 0) >= 2 \
            and not int(float(e.get('in_pad') or 0)):
        dips[e['kic']].append(e)
strings = {r['kic']: r for r in csv.DictReader(open(strf)) if r['kind'] == 'dip'}
single = collections.defaultdict(lambda: [0, 0]); string = collections.defaultdict(lambda: [0, 0])
for kic, T in truth.items():
    live = [x for x in T if x['cover'] in ('0', '0.0', 0)]          # cover holds 1 = injected into masked data
    dep = float(T[0]['depth_ppm'])
    b = 'lt500' if dep < 500 else '500-1000' if dep < 1000 else '1000-2000' if dep < 2000 else 'ge2000'
    for x in live:
        t, dh = float(x['t']), float(x['dur_h'])
        hit = any(abs(float(d['t']) - t) <= max(0.3, dh / 48) and float(d['snr']) >= thr_of(float(d['dur_h'])) for d in dips[kic])
        single[b][0] += hit; single[b][1] += 1
    if len(live) >= 2:
        r = strings.get(kic)
        got = 0
        if r and r['S'] and float(r['S']) >= thrS:
            ts = [float(v) for v in r['times'].split(';') if v]
            got = sum(1 for x in live if any(abs(float(x['t']) - u) <= 0.5 for u in ts)) >= 2
        string[b][0] += int(got); string[b][1] += 1
for b in ('lt500', '500-1000', '1000-2000', 'ge2000'):
    s1, n1 = single[b]; s2, n2 = string[b]
    print(f'depth {b:9s} single transits recovered {s1}/{n1} ({s1 / max(n1, 1):.2f}); '
          f'strings recovered by grouping {s2}/{n2} ({s2 / max(n2, 1):.2f})')
