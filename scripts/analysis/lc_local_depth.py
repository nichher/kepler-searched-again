#!/usr/bin/env python3
"""Folded depth of a periodic candidate in PDC and SAP light curves with the same local method as
diff_image_periodic.py (per transit: straight line fitted 0.75-1.75 T14 from the centre on both sides,
in transit |t - tn| < 0.4 T14), with quality 0 only and with all finite cadences, and with wider windows.
Usage: lc_local_depth.py KIC PERIOD EPOCH_MJD DUR_H"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
from vet_events import fetch, load

kic, P, ep, dur = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
t, pdc, sap, q, qt = load(fetch(kic, '/tmp/c'))
T = dur / 24
res = {}
for qual in ('q0', 'all'):
    for name, f in (('pdc', pdc), ('sap', sap)):
        for (a, b, c) in ((0.4, 0.75, 1.75), (0.4, 1.0, 3.0), (0.5, 0.75, 1.75)):
            good = np.isfinite(t) & np.isfinite(f) & ((q == 0) if qual == 'q0' else True)
            n0, n1 = int((t[good].min() - ep) / P) - 1, int((t[good].max() - ep) / P) + 1
            d, e, ntr = [], [], 0
            for n in range(n0, n1 + 1):
                tn = ep + n * P
                dt = np.abs(t - tn)
                i = good & (dt < a * T)
                o = good & (dt > b * T) & (dt < c * T)
                if i.sum() < 2 or (o & (t < tn)).sum() < 3 or (o & (t > tn)).sum() < 3:
                    continue
                co = np.polyfit(t[o] - tn, f[o], 1)
                r = np.polyval(co, t[i] - tn) - f[i]
                s = np.std(f[o] - np.polyval(co, t[o] - tn), ddof=2)
                d.append(r.mean()); e.append(s / np.sqrt(i.sum())); ntr += 1
            d, e = np.array(d), np.array(e)
            w = 1 / e ** 2
            m = float((d * w).sum() / w.sum()); me = float(1 / np.sqrt(w.sum()))
            key = f'{name}_{qual}_in{a}_out{b}-{c}'
            res[key] = dict(n_transits=ntr, depth_ppm=round(1e6 * m, 1), err_ppm=round(1e6 * me, 1),
                            median_ppm=round(1e6 * float(np.median(d)), 1))
            print(key, res[key])
json.dump(res, open(os.path.join(os.environ.get('OUT', '.'), f'{kic}_lcdepth.json'), 'w'), indent=1)
