"""Injection recovery for the CBP search (v2 injection mode: one transit string per star).
Inputs: injected-run events (with kind='inj' truth rows) and the thresholds from the real run's flipped control.
A truth transit counts as recovered singly if a clean dip (cbp_select.clean_event: the same selector as the
candidate list, including |depth| <= 5 % and in_pad == 0) lies
within max(0.3 d, dur/2) with SNR >= THR1. A string counts as recovered by grouping if cbp_qats on the injected
run finds, for that star, a dip string with S >= THRS containing >= 2 truth transits.
THR1 may be a number or the OUT_PREFIX_thr.json of cbp_group.py (duration-binned).
Usage: cbp_injrec.py EV_INJ.csv INJ_STRINGS.csv THR1|THR.json THRS"""
import csv, sys, collections, numpy as np

import importlib.util as _ilu, os as _os
_sp = _ilu.spec_from_file_location('cbp_select', _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), 'cbp_select.py'))
SEL = _ilu.module_from_spec(_sp); _sp.loader.exec_module(SEL)   # shared event selector (python -I: no sys.path entry)
evf, strf, thrS = sys.argv[1], sys.argv[2], float(sys.argv[4])
thr_of = SEL.thresholds(sys.argv[3])
ev = list(csv.DictReader(open(evf)))
truth = collections.defaultdict(list); dips = collections.defaultdict(list)
for e in ev:
    if e['kind'] == 'inj':
        truth[e['kic']].append(e)
    elif e['kind'] == 'dip' and SEL.clean_event(e):
        dips[e['kic']].append(e)
strings = {r['kic']: r for r in csv.DictReader(open(strf)) if r['kind'] == 'dip'}
single = collections.defaultdict(lambda: [0, 0]); string = collections.defaultdict(lambda: [0, 0])
for kic, T in truth.items():
    live = [x for x in T if x['cover'] in ('0', '0.0', 0)]          # cover holds 1 = injected into masked data
    dep = float(T[0]['depth_ppm'])
    b = 'lt500' if dep < 500 else '500-1000' if dep < 1000 else '1000-2000' if dep < 2000 else 'ge2000'
    for x in live:
        t, dh = float(x['t']), float(x['dur_h'])
        hit = any(abs(float(d['t']) - t) <= max(0.3, dh / 48) and SEL.above(d, thr_of) for d in dips[kic])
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
