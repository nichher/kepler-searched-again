#!/usr/bin/env python3
"""Kepler-512 18.52 d signal: depth by season vs the neighbour's aperture share, and a two-source
fit of the stacked difference image (target vs the G=18.56 Gaia source 1.50" W, 0.59" S).
Gaussian PRF with the width fitted to each group's star image (no Kepler PRF files reachable here)."""
import json, sys
import numpy as np
sys.path.insert(0, '/home/claude/kepler-tps-rewrite/tools/analysis')
import gp_depth as G
import diff_image_periodic as D
from vet_events import BKJD_TO_MJD

KIC, P, EP, T14 = 11259686, 18.52384015, 54980.599162, 1.5
NB_E, NB_N, DMAG = -1.50, -0.59, 5.95
R = 10 ** (-0.4 * DMAG)
f2 = json.load(open('/home/claude/work/k512/f2.json'))
theta = np.array(f2['fit']['theta'])
MASK = ['34.4359387,55025.538,5.82,2.0']
out = {}

# --- A: depth per season, PDCSAP, GP hyperparameters fixed at the global fit ---
files, _ = G.fetch(KIC, '/home/claude/work/k512/cache')
raw = G.load_pdcsap(files)
cen = G.transit_centres(raw['t'].min(), raw['t'].max(), P, EP)
lc, _ = G.apply_masks(raw, MASK)
wins = G.extract_windows(lc, cen, T14)
seas = {}
for w in wins:
    q = int(np.bincount(w.quarter[w.template > 0.1]).argmax())
    seas.setdefault(q % 4, []).append((q, w))
A = {}
for s in sorted(seas):
    d, e = G.depth_at_hyper([w for _, w in seas[s]], theta)
    A[s] = dict(quarters=sorted({q for q, _ in seas[s]}), depth_ppm=round(float(d), 1),
                err_ppm=round(float(e), 1), n_transits=len(seas[s]))
dall, eall = G.depth_at_hyper(wins, theta)
out['season_depth'] = A
out['all_depth'] = (round(float(dall), 1), round(float(eall), 1))

# --- B: neighbour share of aperture light per quarter, and C: two-source difference-image fit ---
epoch_bk = EP - BKJD_TO_MJD
qs = [r for r in (D.quarter_rows(p, P, epoch_bk, T14 / 24) for p in
                  D.all_tpfs(KIC, '/home/claude/work/pdiff/cache')) if r is not None]

def nb_pix(q):
    ra0, dec0 = q['radec']
    ra = ra0 + NB_E / 3600 / np.cos(np.radians(dec0)); dec = dec0 + NB_N / 3600
    return np.array(q['wcs'].all_world2pix([[ra, dec]], 0))[0]

def gauss(shape, x0, y0, s):
    yy, xx = np.indices(shape)
    g = np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * s * s))
    return g / (2 * np.pi * s * s)

share = {}
groups = {}
for q in qs:
    groups.setdefault((D.group_key(q), tuple(np.round(np.array(q['target_px']) / 0.05).astype(int))), []).append(q)
C = []
for key, gq in groups.items():
    q0 = gq[0]
    shape, ap = q0['shape'], q0['ap']
    inap = (ap & 2) > 0
    rows = np.vstack([q['rows'] for q in gq])
    img = np.average([q['img'] for q in gq], axis=0, weights=[len(q['rows']) for q in gq]).reshape(shape)
    diff = rows.mean(0).reshape(shape)
    sig = (rows.std(0, ddof=1) / np.sqrt(len(rows))).reshape(shape)
    ys, xs = np.where(inap)
    box = np.zeros_like(inap)
    box[max(0, ys.min() - 1):ys.max() + 2, max(0, xs.min() - 1):xs.max() + 2] = True
    s = D.psf_width(img, box) * float(__import__("os").environ.get("SFAC","1"))
    xt, yt = q0['target_px']; xn, yn = nb_pix(q0)
    gt, gn = gauss(shape, xt, yt, s), gauss(shape, xn, yn, s)
    for q in gq:
        share[q['quarter']] = dict(gt=float(gt[inap].sum()), gn=float(gn[inap].sum()),
                                   ratio=float(gn[inap].sum() / gt[inap].sum()), psf_s=round(s, 2),
                                   nb_dpix=(round(float(xn - xt), 2), round(float(yn - yt), 2)))
    w = np.where(box & (sig > 0), 1 / np.where(sig > 0, sig, 1) ** 2, 0)
    d = diff
    def chi2_one(g):
        a = (w * g * d).sum() / (w * g * g).sum()
        a = max(a, 0)
        return float((w * (d - a * g) ** 2).sum()), a
    c0 = float((w * d * d).sum())
    ct, at = chi2_one(gt); cn, an = chi2_one(gn)
    M = np.array([[(w * gt * gt).sum(), (w * gt * gn).sum()], [(w * gt * gn).sum(), (w * gn * gn).sum()]])
    b = np.array([(w * gt * d).sum(), (w * gn * d).sum()])
    ab = np.linalg.solve(M, b)
    cb = float((w * (d - ab[0] * gt - ab[1] * gn) ** 2).sum())
    # amplitudes as a fraction of each star's flux: total flux of target from the image fit
    ftot = (img[inap].sum()) / gt[inap].sum()
    C.append(dict(quarters=sorted(q['quarter'] for q in gq), n_in=len(rows), psf_s=round(s, 2),
                  chi2_none=round(c0, 1), chi2_target=round(ct, 1), chi2_neigh=round(cn, 1),
                  chi2_both=round(cb, 1), npix=int(box.sum()),
                  depth_if_target_ppm=round(1e6 * at / ftot, 1),
                  depth_if_neigh_pct=round(100 * an / (ftot * R), 2),
                  both_target_ppm=round(1e6 * ab[0] / ftot, 1), both_neigh_pct=round(100 * ab[1] / (ftot * R), 2)))
out['two_source_groups'] = C
tot = {k: round(sum(c[k] for c in C), 1) for k in ('chi2_none', 'chi2_target', 'chi2_neigh', 'chi2_both')}
tot['dchi2_neigh_minus_target'] = round(tot['chi2_neigh'] - tot['chi2_target'], 2)
tot['likelihood_ratio_target_over_neigh'] = float(np.exp(0.5 * tot['dchi2_neigh_minus_target']))
out['two_source_total'] = tot

# season-level share ratio and the test
rows = []
for s, a in A.items():
    rat = [share[q]['ratio'] for q in a['quarters'] if q in share]
    a['neigh_over_target_ap'] = round(float(np.mean(rat)), 4) if rat else None
    rows.append((a['depth_ppm'], a['err_ppm'], a['neigh_over_target_ap']))
dd, ee, rr = map(np.array, zip(*rows))
w = 1 / ee ** 2
c_const = (w * dd).sum() / w.sum(); chi_const = float((w * (dd - c_const) ** 2).sum())
k = (w * dd * rr).sum() / (w * rr * rr).sum(); chi_prop = float((w * (dd - k * rr) ** 2).sum())
out['season_test'] = dict(const_ppm=round(float(c_const), 1), chi2_const=round(chi_const, 2),
                          chi2_prop_to_neigh_share=round(chi_prop, 2), dof=len(dd) - 1,
                          ratio_spread=(round(float(rr.min()), 4), round(float(rr.max()), 4)),
                          implied_neigh_eclipse_pct=round(float(c_const * 1e-6 / (R * np.mean(rr)) * 100), 2))
out['share_by_quarter'] = share
json.dump(out, open('/home/claude/work/k512/season/season.json', 'w'), indent=1, default=float)
print(json.dumps({k: out[k] for k in ('season_depth', 'all_depth', 'season_test', 'two_source_total')}, indent=1, default=float))
for c in C: print(c)
