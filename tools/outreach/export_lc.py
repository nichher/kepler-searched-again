#!/usr/bin/env python3
"""Export small, plot-ready light-curve files for the public results page and video (docs/results/).
Runs on a GitHub runner (needs MAST S3). Writes OUT/<name>.npz. Read-only: no search, no vetting.
Per signal: each transit window (+-3 T14) divided by a straight line fitted to 0.75-3 T14 on both sides
(the same detrending as scripts/analysis/fit_transit.py), quality-0 PDCSAP only, cadences inside the
other listed signal's transits (+-0.75 T14) removed."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'analysis'))
from vet_events import fetch, load  # noqa: E402

OUT = os.environ.get('OUT', '.')
# name: (kic, [(label, P d, epoch MJD, T14 h)])  ephemerides from FREEZE.md / data/known/dr25_koi_ephem.csv
STARS = {
    'k7287677': (7287677, [('new_24d', 24.24789803, 54982.027882, 5.5), ('K04815.01', 18.3721835, 54981.9627, 3.738)]),
    'k10284655': (10284655, [('single', 0.0, 55990.74, 15.0)]),
    'kepler7': (5780885, [('Kepler-7b', 4.885488596, 54966.776879, 5.16)]),
}


def windows(t, f, ok, P, E, T, others):
    X, Y, N = [], [], []
    mask = ok.copy()
    for (P2, E2, T2) in others:
        ph = (t - E2 + 0.5 * P2) % P2 - 0.5 * P2
        mask &= np.abs(ph) > 0.75 * T2
    n0, n1 = (0, 0) if P == 0 else (int((t[ok].min() - E) / P) - 1, int((t[ok].max() - E) / P) + 1)
    for n in range(n0, n1 + 1):
        dt = t - (E + n * P)
        w = mask & (np.abs(dt) < 3 * T)
        o = w & (np.abs(dt) > 0.75 * T)
        if (o & (dt < 0)).sum() < 4 or (o & (dt > 0)).sum() < 4 or (w & (np.abs(dt) < 0.5 * T)).sum() < 2:
            continue
        co = np.polyfit(dt[o], f[o], 1)
        X.append(dt[w]); Y.append(f[w] / np.polyval(co, dt[w])); N.append(np.full(w.sum(), n))
    if not X:
        return np.zeros(0), np.zeros(0), np.zeros(0, int)
    return np.concatenate(X), np.concatenate(Y), np.concatenate(N)


for name, (kic, sigs) in STARS.items():
    try:
        t, pdc, sap, q, qt = load(fetch(kic, '/tmp/c'))
    except Exception as e:  # keep going with the other stars
        print(name, 'FAILED', e); continue
    ok = np.isfinite(t) & np.isfinite(pdc) & (q == 0)
    out = dict(kic=kic, t=t[ok].astype(np.float64), f=pdc[ok].astype(np.float32), quarter=qt[ok].astype(np.int8))
    for i, (lab, P, E, T) in enumerate(sigs):
        others = [(P2, E2, T2 / 24) for j, (_, P2, E2, T2) in enumerate(sigs) if j != i and P2 > 0]
        x, y, n = windows(t, pdc, ok, P, E, T / 24, others)
        if P == 0:  # single event: also keep SAP and a +-4 d raw window
            w = ok & (np.abs(t - E) < 4)
            out[f'{lab}_raw_t'] = t[w] - E; out[f'{lab}_raw_pdc'] = pdc[w].astype(np.float32)
            out[f'{lab}_raw_sap'] = sap[w].astype(np.float32)
        out[f'{lab}_x_d'] = x; out[f'{lab}_y'] = y.astype(np.float32); out[f'{lab}_n'] = n.astype(np.int16)
        out[f'{lab}_meta'] = np.array([P, E, T])
        print(name, lab, 'transits', len(np.unique(n)), 'points', x.size)
    np.savez_compressed(os.path.join(OUT, f'{name}.npz'), **out)
    print(name, 'saved', ok.sum(), 'cadences')
