#!/usr/bin/env python3
"""Is a periodic candidate a residual of stellar rotation? (for KIC 12166755: Prot 23.2-23.5 d vs P 22.91 d)
Per transit (same local-line method as lc_local_depth.py, quality 0, PDCSAP): depth, local slope and local level
of the undetrended flux (+-1 d). Reports
  - correlations of depth with slope, |slope| and level (spot residuals track the slope / level),
  - depth by Kepler year and by quarter,
  - a trial-period scan around P with the transit nearest mid-baseline held fixed: a real transit peaks within
    ~T14 * P / baseline of P; spot residuals give a broad bump,
  - depth at the rotation periods given (should be ~0 if the 2.5 h dip is not a rotation artefact).
Usage: rotation_check.py KIC PERIOD EPOCH_MJD DUR_H [--prot 23.21 23.50]"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
from vet_events import fetch, load  # noqa: E402
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('kic', type=int); ap.add_argument('P', type=float); ap.add_argument('ep', type=float); ap.add_argument('dur', type=float)
ap.add_argument('--prot', type=float, nargs='*', default=[])
a = ap.parse_args()
OUT = os.environ.get('OUT', '.')
t, pdc, sap, q, qt = load(fetch(a.kic, '/tmp/c'))
good = np.isfinite(t) & np.isfinite(pdc) & (q == 0)
t, f, qt = t[good], pdc[good], qt[good]
T = a.dur / 24


def depths(P, ep):
    n0, n1 = int((t.min() - ep) / P) - 1, int((t.max() - ep) / P) + 1
    rows = []
    for n in range(n0, n1 + 1):
        tn = ep + n * P
        dt = t - tn
        i = np.abs(dt) < 0.4 * T
        o = (np.abs(dt) > 0.75 * T) & (np.abs(dt) < 1.75 * T)
        if i.sum() < 2 or (o & (dt < 0)).sum() < 3 or (o & (dt > 0)).sum() < 3:
            continue
        co = np.polyfit(dt[o], f[o], 1)
        s = np.std(f[o] - np.polyval(co, dt[o]), ddof=2)
        d = float(np.mean(np.polyval(co, dt[i]) - f[i]))
        w = np.abs(dt) < 1.0
        cw = np.polyfit(dt[w], f[w], 1)
        rows.append(dict(n=n, t=tn, q=int(np.median(qt[i])), depth=d, err=float(s / np.sqrt(i.sum())),
                         slope=float(cw[0]), level=float(np.median(f[w]))))
    return rows


def wmean(rows):
    if not rows: return np.nan, np.nan
    d = np.array([r['depth'] for r in rows]); e = np.array([r['err'] for r in rows]); w = 1 / e ** 2
    return float((d * w).sum() / w.sum()), float(1 / np.sqrt(w.sum()))


rows = depths(a.P, a.ep)
m, me = wmean(rows)
res = dict(kic=a.kic, P=a.P, n_transits=len(rows), depth_ppm=round(m * 1e6, 1), err_ppm=round(me * 1e6, 1))
d = np.array([r['depth'] for r in rows]); e = np.array([r['err'] for r in rows])
sl = np.array([r['slope'] for r in rows]); lv = np.array([r['level'] for r in rows])


def wcorr(x, y, w):
    mx, my = np.average(x, weights=w), np.average(y, weights=w)
    return float(np.average((x - mx) * (y - my), weights=w) / np.sqrt(np.average((x - mx) ** 2, weights=w) * np.average((y - my) ** 2, weights=w)))


w = 1 / e ** 2
rng = np.random.default_rng(1)
for name, x in (('slope', sl), ('abs_slope', np.abs(sl)), ('level', lv)):
    r = wcorr(x, d, w)
    null = np.array([wcorr(x, rng.permutation(d), w) for _ in range(2000)])   # permutation test
    res[f'corr_depth_{name}'] = round(r, 3); res[f'corr_depth_{name}_p'] = round(float(np.mean(np.abs(null) >= abs(r))), 4)
# depth split by |slope| and by level
for name, x in (('abs_slope', np.abs(sl)), ('level', lv)):
    lo = x <= np.median(x)
    a1, e1 = wmean([r for r, k in zip(rows, lo) if k]); a2, e2 = wmean([r for r, k in zip(rows, lo) if not k])
    res[f'depth_low_{name}_ppm'] = [round(a1 * 1e6, 1), round(e1 * 1e6, 1)]; res[f'depth_high_{name}_ppm'] = [round(a2 * 1e6, 1), round(e2 * 1e6, 1)]
# by year and quarter
yr = {}
for lab, qs in (('Q1-4', range(0, 5)), ('Q5-8', range(5, 9)), ('Q9-12', range(9, 13)), ('Q13-17', range(13, 18))):
    mm, ee = wmean([r for r in rows if r['q'] in qs]); yr[lab] = [round(mm * 1e6, 1), round(ee * 1e6, 1), sum(r['q'] in qs for r in rows)]
res['by_year'] = yr
qd = {}
for qq in sorted(set(r['q'] for r in rows)):
    mm, ee = wmean([r for r in rows if r['q'] == qq]); qd[str(qq)] = [round(mm * 1e6, 1), round(ee * 1e6, 1)]
res['by_quarter'] = qd
c2 = float(np.sum(((np.array([v[0] for v in yr.values()]) - m * 1e6) / np.array([v[1] for v in yr.values()])) ** 2))
res['by_year_chi2_dof3'] = round(c2, 2)
# trial-period scan, transit nearest mid-baseline held fixed
nmid = round((0.5 * (t.min() + t.max()) - a.ep) / a.P); tmid = a.ep + nmid * a.P
base = t.max() - t.min()
dPc = T * a.P / base
grid = a.P + np.linspace(-30, 30, 241) * dPc
scan = []
for P2 in grid:
    mm, ee = wmean(depths(P2, tmid - nmid * P2))
    scan.append((float(P2), mm / ee if ee > 0 else 0.0, mm * 1e6))
scan = np.array(scan)
res['coherence_dP_expected_d'] = round(dPc, 5)
pk = int(np.argmax(scan[:, 1]))
res['scan_peak_P'] = round(scan[pk, 0], 5); res['scan_peak_snr'] = round(scan[pk, 1], 2)
half = scan[:, 1] >= 0.5 * scan[pk, 1]
# width of the contiguous region around the peak above half maximum
lo_i = pk
while lo_i > 0 and half[lo_i - 1]: lo_i -= 1
hi_i = pk
while hi_i < len(scan) - 1 and half[hi_i + 1]: hi_i += 1
res['scan_fwhm_d'] = round(scan[hi_i, 0] - scan[lo_i, 0], 5)
res['scan_snr_outside_5dPc_max'] = round(float(np.max(scan[np.abs(scan[:, 0] - a.P) > 5 * dPc, 1])), 2)
# rotation periods: same box at P = Prot, epochs scanned over one period (max SNR found)
rot = {}
for pr in a.prot:
    best = -1e9
    for ph in np.linspace(0, pr, 400, endpoint=False):
        mm, ee = wmean(depths(pr, a.ep + ph))
        if ee > 0: best = max(best, mm / ee)
    rot[str(pr)] = round(best, 2)
res['max_snr_at_rotation_period_any_epoch'] = rot
json.dump(res, open(os.path.join(OUT, f'{a.kic}_rotcheck.json'), 'w'), indent=1)
print(json.dumps(res))
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].errorbar(sl * 1e6, d * 1e6, e * 1e6, fmt='.', lw=0.5); ax[0].set_xlabel('local slope (ppm/d)'); ax[0].set_ylabel('depth ppm')
ax[0].set_title(f"corr {res['corr_depth_slope']} (p {res['corr_depth_slope_p']})", fontsize=9)
ax[1].errorbar([r['t'] for r in rows], d * 1e6, e * 1e6, fmt='.', lw=0.5); ax[1].axhline(m * 1e6, color='C1')
ax[1].set_xlabel('MJD'); ax[1].set_title('per-transit depth', fontsize=9)
ax[2].plot(scan[:, 0] - a.P, scan[:, 1]); ax[2].axvspan(-dPc, dPc, alpha=0.2)
ax[2].set_xlabel('trial P - P (d)'); ax[2].set_ylabel('SNR'); ax[2].set_title(f"period scan; expected width +-{dPc:.4f} d", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(OUT, f'{a.kic}_rotcheck.png'), dpi=110)
