#!/usr/bin/env python3
"""Fine period-epoch box search in narrow period windows (step 0.001 d, epoch step T14/4), local-line depth per
transit as in rot_scan.py. For each window prints the strongest peak by the empirical SNR (mean / (std / sqrt N) of
per-transit depths) and the white SNR. If windows at unrelated periods reach the candidate's SNR, the candidate is
not distinguishable from the light curve's own noise peaks.
Usage: peak_windows.py KIC PERIOD EPOCH_MJD DUR_H --windows 22.60:22.90 23.23:23.53 ... [--cache DIR]"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
from vet_events import fetch, load  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('kic', type=int); ap.add_argument('P', type=float); ap.add_argument('ep', type=float); ap.add_argument('dur', type=float)
ap.add_argument('--windows', nargs='+', required=True); ap.add_argument('--cache', default='/tmp/c')
ap.add_argument('--dp', type=float, default=0.001)
a = ap.parse_args()
t, pdc, sap, q, qt = load(fetch(a.kic, a.cache))
g = np.isfinite(t) & np.isfinite(pdc) & (q == 0); t, f = t[g], pdc[g]
T = a.dur / 24; step = T / 6
C = np.arange(t.min(), t.max(), step); D = np.full(C.size, np.nan); E = D.copy()
for i, tn in enumerate(C):
    lo, hi = np.searchsorted(t, [tn - 1.75 * T, tn + 1.75 * T]); tt, ff = t[lo:hi] - tn, f[lo:hi]
    inn = np.abs(tt) < 0.4 * T; o = np.abs(tt) > 0.75 * T
    if inn.sum() < 2 or (o & (tt < 0)).sum() < 3 or (o & (tt > 0)).sum() < 3:
        continue
    co = np.polyfit(tt[o], ff[o], 1)
    D[i] = np.mean(np.polyval(co, tt[inn]) - ff[inn])
    E[i] = np.std(ff[o] - np.polyval(co, tt[o]), ddof=2) / np.sqrt(inn.sum())


def snr(P, ep):
    n0, n1 = int((t.min() - ep) / P) - 1, int((t.max() - ep) / P) + 1
    k = np.round((ep + np.arange(n0, n1 + 1) * P - C[0]) / step).astype(int); k = k[(k >= 0) & (k < C.size)]
    d, e = D[k], E[k]; m = np.isfinite(d) & (e > 0); d, e = d[m], e[m]
    if d.size < 3:
        return -1, -1, 0, 0
    w = 1 / e ** 2; mu = (d * w).sum() / w.sum()
    return mu * np.sqrt(w.sum()), d.mean() / (d.std(ddof=1) / np.sqrt(d.size)), int(d.size), mu * 1e6


own = snr(a.P, a.ep)
res = dict(kic=a.kic, own=dict(P=a.P, snr_white=round(own[0], 2), snr_emp=round(own[1], 2), n=own[2], depth_ppm=round(own[3], 1)), windows={})
for wdw in a.windows:
    p0, p1 = map(float, wdw.split(':'))
    best = None
    for P in np.arange(p0, p1, a.dp):
        for ep in a.ep + np.arange(0, P, T / 4):
            sw, se, n, dep = snr(P, ep)
            if best is None or se > best[1]:
                best = (sw, se, n, dep, P, ep)
    res['windows'][wdw] = dict(P=round(best[4], 4), epoch=round(best[5], 4), snr_white=round(best[0], 2), snr_emp=round(best[1], 2),
                               n=best[2], depth_ppm=round(best[3], 1))
    print(wdw, res['windows'][wdw], flush=True)
print(json.dumps(res))
json.dump(res, open(os.path.join(os.environ.get('OUT', '.'), f'{a.kic}_peakwin.json'), 'w'), indent=1)
