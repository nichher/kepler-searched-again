#!/usr/bin/env python3
"""Limb-darkened transit fit of a periodic candidate (batman, 29.4 min cadences supersampled x7).
Each transit: straight line fitted to 0.75-3 T14 from the centre (both sides), divided out; quality 0, PDCSAP.
Fit: t0 shift, k = Rp/R*, a/R*, with b profiled on a grid (0 .. 1.2); quadratic limb darkening fixed.
Reports chi2(b), k(b) and the stellar density each b implies, to compare with the catalogue density.
Usage: fit_transit.py KIC PERIOD EPOCH_MJD DUR_H [--u1 0.55 --u2 0.15] [--rho 2.04]"""
import argparse, json, math, os, sys
import numpy as np
from scipy.optimize import least_squares
import batman
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
from vet_events import fetch, load  # noqa: E402
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('kic', type=int); ap.add_argument('P', type=float); ap.add_argument('ep', type=float); ap.add_argument('dur', type=float)
ap.add_argument('--u1', type=float, default=0.55); ap.add_argument('--u2', type=float, default=0.15)
ap.add_argument('--rho', type=float, default=np.nan, help='catalogue density g/cc, for the plot only')
a = ap.parse_args()
OUT = os.environ.get('OUT', '.')
t, pdc, sap, q, qt = load(fetch(a.kic, '/tmp/c'))
T = a.dur / 24
good = np.isfinite(t) & np.isfinite(pdc) & (q == 0)
n0, n1 = int((t[good].min() - a.ep) / a.P) - 1, int((t[good].max() - a.ep) / a.P) + 1
X, Y, S = [], [], []
for n in range(n0, n1 + 1):
    tn = a.ep + n * a.P
    dt = t - tn
    w = good & (np.abs(dt) < 3 * T)
    o = w & (np.abs(dt) > 0.75 * T)
    if (o & (dt < 0)).sum() < 4 or (o & (dt > 0)).sum() < 4 or (w & (np.abs(dt) < 0.5 * T)).sum() < 2:
        continue
    co = np.polyfit(dt[o], pdc[o], 1)
    f = pdc[w] / np.polyval(co, dt[w])
    s = np.std(pdc[o] / np.polyval(co, dt[o]), ddof=2)
    X.append(dt[w]); Y.append(f); S.append(np.full(w.sum(), s))
x, y, s = np.concatenate(X), np.concatenate(Y), np.concatenate(S)
ntr = len(X)

pm = batman.TransitParams()
pm.t0, pm.per, pm.rp, pm.a, pm.inc, pm.ecc, pm.w = 0.0, a.P, 0.02, 30.0, 89.0, 0.0, 90.0
pm.u, pm.limb_dark = [a.u1, a.u2], 'quadratic'
mod = batman.TransitModel(pm, x, supersample_factor=7, exp_time=29.4244 / 1440)


def model(t0, k, aR, b):
    if aR <= b or aR < 1.5:
        return np.full(x.size, 1e3)
    pm.t0, pm.rp, pm.a = t0, k, aR
    pm.inc = math.degrees(math.acos(b / aR))
    return mod.light_curve(pm)


def rho_of(aR):  # g/cc
    G = 6.674e-8; Ps = a.P * 86400
    return 3 * math.pi * aR ** 3 / (G * Ps ** 2)


prof = []
best = None
for b in np.round(np.arange(0.0, 1.21, 0.05), 2):
    bb = None
    starts = [(k0, aR0) for k0 in (0.015, 0.05, 0.1) for aR0 in (12, 40)]
    if b > 0.9:
        starts += [(b - 1 + dk, aR0) for dk in (0.05, 0.15, 0.3) for aR0 in (12, 40) if b - 1 + dk > 0.003]
    if best is not None:
        starts.insert(0, (best['k'], max(best['aR'], b + 1)))
    for k0, aR0 in starts:
            if aR0 <= b: continue
            r = least_squares(lambda p: (y - model(p[0], p[1], p[2], b)) / s, [0.0, k0, aR0],
                              bounds=([-0.05, 0.003, 1.6], [0.05, 0.6, 400]))
            c2 = float(np.sum(r.fun ** 2))
            if bb is None or c2 < bb[0]:
                bb = (c2, r.x)
    c2, (t0, k, aR) = bb
    T14 = a.P / math.pi * math.asin(min(1, math.sqrt(max(0, (1 + k) ** 2 - b ** 2)) / aR / math.sin(math.acos(b / aR)))) * 24
    row = dict(b=float(b), chi2=round(c2, 2), k=round(float(k), 4), depth_ppm=round(float(1 - model(t0, k, aR, b).min()) * 1e6, 1),
               aR=round(float(aR), 2), rho_gcc=round(rho_of(aR), 3), t0_min=round(float(t0) * 1440, 1), t14_h=round(T14, 2),
               grazing=bool(b > 1 - k))
    prof.append(row); print(row)
    if best is None or c2 < best['chi2']:
        best = dict(row, _p=(t0, k, aR, b))
c2min = best['chi2']
for r in prof:
    r['dchi2'] = round(r['chi2'] - c2min, 2)
# no-transit chi2 for the SNR of the fit
c2null = float(np.sum(((y - 1) / s) ** 2))
res = dict(kic=a.kic, P=a.P, epoch=a.ep, n_transits=ntr, n_points=int(x.size), u=[a.u1, a.u2],
           chi2_null=round(c2null, 1), delta_chi2_best=round(c2null - c2min, 1), best={k: v for k, v in best.items() if k != '_p'},
           profile=prof, note='dchi2 < 1 for b values consistent at 1 sigma; grazing means b > 1 - k')
json.dump(res, open(os.path.join(OUT, f'{a.kic}_fit.json'), 'w'), indent=1)

# plot: binned fold with best, b=0 and the best grazing model
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
bins = np.arange(-3 * T, 3 * T + 1e-9, 10 / 1440)
idx = np.digitize(x, bins)
bx = np.array([x[idx == i].mean() for i in range(1, len(bins)) if (idx == i).sum() > 5])
by = np.array([y[idx == i].mean() for i in range(1, len(bins)) if (idx == i).sum() > 5])
be = np.array([y[idx == i].std() / math.sqrt((idx == i).sum()) for i in range(1, len(bins)) if (idx == i).sum() > 5])
ax[0].errorbar(bx * 24, (by - 1) * 1e6, be * 1e6, fmt='.', color='k', ms=3, lw=0.5)
xs = np.linspace(-3 * T, 3 * T, 600)
for b_sel, lab in ((best['b'], 'best'), (0.0, 'b=0'), (max(r['b'] for r in prof if r['grazing']) if any(r['grazing'] for r in prof) else None, 'grazing')):
    if b_sel is None: continue
    r = [p for p in prof if p['b'] == b_sel][0]
    m2 = batman.TransitModel(pm, xs, supersample_factor=7, exp_time=29.4244 / 1440)
    pm.t0, pm.rp, pm.a = r['t0_min'] / 1440, r['k'], r['aR']; pm.inc = math.degrees(math.acos(b_sel / r['aR']))
    ax[0].plot(xs * 24, (m2.light_curve(pm) - 1) * 1e6, label=f"{lab}: b={b_sel}, dchi2={r['dchi2']}")
ax[0].set_xlabel('hours from transit'); ax[0].set_ylabel('ppm'); ax[0].legend(fontsize=8)
ax[0].set_title(f'KIC {a.kic} P={a.P:.5f} d, {ntr} transits, delta chi2 vs flat {res["delta_chi2_best"]}', fontsize=9)
bb_ = [r['b'] for r in prof]
ax[1].plot(bb_, [r['dchi2'] for r in prof], 'o-', label='dchi2')
ax2 = ax[1].twinx(); ax2.plot(bb_, [r['rho_gcc'] for r in prof], 's--', color='C1', label='rho implied')
if np.isfinite(a.rho): ax2.axhline(a.rho, color='C1', lw=0.8)
ax2.set_yscale('log'); ax2.set_ylabel('implied density g/cc')
ax[1].set_xlabel('impact parameter b'); ax[1].set_ylabel('chi2 - min'); ax[1].set_ylim(0, 25)
fig.tight_layout(); fig.savefig(os.path.join(OUT, f'{a.kic}_fit.png'), dpi=110)
print(json.dumps({k: v for k, v in res.items() if k != 'profile'}))
