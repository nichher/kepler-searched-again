#!/usr/bin/env python3
"""How often does stellar rotation alone produce a box signal as strong as the candidate's?
For trial periods near the rotation period and in control ranges, scan the epoch over one period and record the
best box SNR, with the same per-transit local-line depth as rotation_check.py. Two SNRs: 'white' (per-transit
error from the out-of-transit scatter) and 'emp' (mean / (std of per-transit depths / sqrt(N))), which absorbs
red noise. Compare the candidate's own SNR with the distribution at other periods.
Usage: rot_scan.py KIC PERIOD EPOCH_MJD DUR_H --ranges 22.0:24.6:0.05 14.5:17.0:0.05 30:33:0.05 [--nphase 300]"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
from vet_events import fetch, load  # noqa: E402
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('kic', type=int); ap.add_argument('P', type=float); ap.add_argument('ep', type=float); ap.add_argument('dur', type=float)
ap.add_argument('--ranges', nargs='+', default=['22.0:24.6:0.05', '14.5:17.0:0.05', '30:33:0.05'])
ap.add_argument('--nphase', type=int, default=300)
ap.add_argument('--mark', type=float, nargs='*', default=[])
a = ap.parse_args()
OUT = os.environ.get('OUT', '.')
t, pdc, sap, q, qt = load(fetch(a.kic, '/tmp/c'))
good = np.isfinite(t) & np.isfinite(pdc) & (q == 0)
t, f = t[good], pdc[good]
T = a.dur / 24
# precompute, for a fine grid of centre times covering the baseline, the local-line depth and its error
step = T / 6
centres = np.arange(t.min(), t.max(), step)
D = np.full(centres.size, np.nan); E = np.full(centres.size, np.nan)
for i, tn in enumerate(centres):
    lo, hi = np.searchsorted(t, [tn - 1.75 * T, tn + 1.75 * T])
    tt, ff = t[lo:hi] - tn, f[lo:hi]
    inn = np.abs(tt) < 0.4 * T
    o = (np.abs(tt) > 0.75 * T)
    if inn.sum() < 2 or (o & (tt < 0)).sum() < 3 or (o & (tt > 0)).sum() < 3:
        continue
    co = np.polyfit(tt[o], ff[o], 1)
    D[i] = np.mean(np.polyval(co, tt[inn]) - ff[inn])
    E[i] = np.std(ff[o] - np.polyval(co, tt[o]), ddof=2) / np.sqrt(inn.sum())


def snr(P, ep):
    n0, n1 = int((t.min() - ep) / P) - 1, int((t.max() - ep) / P) + 1
    tn = ep + np.arange(n0, n1 + 1) * P
    k = np.round((tn - centres[0]) / step).astype(int)
    k = k[(k >= 0) & (k < centres.size)]
    d, e = D[k], E[k]
    m = np.isfinite(d) & np.isfinite(e) & (e > 0)
    d, e = d[m], e[m]
    if d.size < 3:
        return np.nan, np.nan, 0
    w = 1 / e ** 2
    mu = (d * w).sum() / w.sum()
    return mu / np.sqrt(1 / w.sum()), d.mean() / (d.std(ddof=1) / np.sqrt(d.size)), d.size


own = snr(a.P, a.ep)
res = dict(kic=a.kic, P=a.P, own_snr_white=round(own[0], 2), own_snr_emp=round(own[1], 2), own_n=own[2], ranges={})
fig, ax = plt.subplots(1, 1, figsize=(12, 4))
for r in a.ranges:
    p0, p1, dp = map(float, r.split(':'))
    rows = []
    for P in np.arange(p0, p1 + 1e-9, dp):
        best_w = best_e = -1e9
        for ph in np.linspace(0, P, a.nphase, endpoint=False):
            sw, se, n = snr(P, a.ep + ph)
            if np.isfinite(sw): best_w = max(best_w, sw)
            if np.isfinite(se): best_e = max(best_e, se)
        rows.append((float(P), best_w, best_e))
    rows = np.array(rows)
    res['ranges'][r] = dict(median_max_white=round(float(np.median(rows[:, 1])), 2), median_max_emp=round(float(np.median(rows[:, 2])), 2),
                            frac_white_ge_own=round(float(np.mean(rows[:, 1] >= own[0])), 3),
                            frac_emp_ge_own=round(float(np.mean(rows[:, 2] >= own[1])), 3),
                            top=[[round(x, 3), round(y, 2), round(z, 2)] for x, y, z in rows[np.argsort(-rows[:, 2])[:5]]])
    ax.plot(rows[:, 0], rows[:, 2], '.-', label=f'{r} (emp)')
    ax.plot(rows[:, 0], rows[:, 1], '.', alpha=0.4, label=f'{r} (white)')
ax.axhline(own[1], color='k', lw=0.8, label='candidate (emp)'); ax.axhline(own[0], color='k', ls='--', lw=0.8, label='candidate (white)')
for m in a.mark: ax.axvline(m, color='r', lw=0.8)
ax.axvline(a.P, color='g', lw=0.8)
ax.set_xlabel('trial period (d)'); ax.set_ylabel('best SNR over epoch'); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(OUT, f'{a.kic}_rotscan.png'), dpi=110)
json.dump(res, open(os.path.join(OUT, f'{a.kic}_rotscan.json'), 'w'), indent=1)
print(json.dumps(res))
