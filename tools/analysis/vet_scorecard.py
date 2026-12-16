#!/usr/bin/env python3
"""Vetter scorecard, part 1 (first-principles check, 2026-12-16): injections into real Kepler light curves, where the
truth is known by construction. For each quiet star (no KOI / TCE / EB on it) two signals are planted at a random
ephemeris and vetted by every vetter version given, on the identical light curve:
  on   a box transit in PDC and SAP flux (a planet on the target): the vetter should PASS it (completeness)
  off  the same dip plus the photocentre shift a source OFF_ARCSEC away would cause (a blend): each quarter's
       in-transit centroid moves by -depth x (source - target), mapped to pixels through that quarter's own aperture
       WCS. The centroid test should catch it.
Usage: vet_scorecard.py STARS.txt OUT.csv --versions v23=tools/analysis/vet_periodic_v23.py,v24=tools/analysis/vet_periodic.py
       [--seed S] [--cache DIR] [--per-star 1]
Output: one row per (injection, version) with the injected parameters and the vetter's pass / fails / warn / cen_* columns."""
import argparse, csv, importlib.util, math, os, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('stars'); ap.add_argument('out'); ap.add_argument('--versions', required=True)
ap.add_argument('--seed', type=int, default=20261216); ap.add_argument('--cache', default='lc_cache')
ap.add_argument('--per-star', type=int, default=1)
a = ap.parse_args()
vers = []
for item in a.versions.split(','):
    name, path = item.split('=')
    spec = importlib.util.spec_from_file_location('vp_' + name, path); m = importlib.util.module_from_spec(spec)
    argv, sys.argv = sys.argv, ['x']; spec.loader.exec_module(m); sys.argv = argv
    vers.append((name, m))
vp0 = vers[-1][1]
rng = np.random.default_rng(a.seed)
stars = [l.split()[0] for l in open(a.stars) if l.strip() and not l.startswith('#')]
KEEP = ('pass', 'fails', 'warn', 'snr', 'snr_clip', 'depth_ppm', 'n_tr', 'cen_sig', 'cen_sig_det', 'cen_offset_pix',
        'cen_offset_pix_det', 'cen_shift_sig', 'cen_offset_ra_arcsec', 'cen_offset_dec_arcsec', 'cen_null_scale')
rows = []


def box(t, P, ep, dur_d):
    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    return np.abs(ph) < 0.5 * dur_d


for kic in stars:
    try:
        files = vp0.fetch(int(kic), a.cache)
        base = vp0.load_lc(files)
    except Exception as ex:
        print(kic, 'load failed', str(ex)[:80], file=sys.stderr); continue
    t = base['t']
    if not np.isfinite(t).any() or 'cd11' not in base:
        continue
    for j in range(a.per_star):
        P = float(math.exp(rng.uniform(math.log(1.0), math.log(40.0))))
        ep = float(np.nanmin(t) + rng.uniform(0, P))
        dur_h = float(np.clip(3.0 * (P / 5.0) ** (1 / 3) * rng.uniform(0.7, 1.3), 1.0, 12.0))
        depth = float(math.exp(rng.uniform(math.log(80e-6), math.log(3000e-6))))
        off = float(rng.uniform(4.0, 15.0)); pa = float(rng.uniform(0, 2 * math.pi))
        src = np.array([off * math.sin(pa), off * math.cos(pa)]) / 3600.0          # (dRA cos dec, dDec), deg
        intr = box(t, P, ep, dur_h / 24)
        for kind in ('on', 'off'):
            lc = {k: v.copy() for k, v in base.items()}
            for k in ('pdc', 'sap'):
                lc[k][intr] *= (1 - depth)
            if kind == 'off':
                for q in np.unique(lc['qt']):
                    sel = (lc['qt'] == q) & intr
                    if not sel.any():
                        continue
                    i0 = np.flatnonzero(lc['qt'] == q)[0]
                    cd = np.array([[lc['cd11'][i0], lc['cd12'][i0]], [lc['cd21'][i0], lc['cd22'][i0]]])
                    if not np.all(np.isfinite(cd)):
                        continue
                    dpix = np.linalg.solve(cd, -depth * src)          # photocentre moves away from the dimming source
                    lc['cx'][sel] += dpix[0]; lc['cy'][sel] += dpix[1]
            c = dict(kic=kic, period_d=P, epoch_mjd=ep, duration_h=dur_h)
            for name, m in vers:
                try:
                    o, _ = m.vet(c, files, (), _lc={k: v.copy() for k, v in lc.items()}); m.verdict(o, 3)
                except Exception as ex:
                    o = dict(fails=f'error: {str(ex)[:60]}', **{'pass': 0})
                r = dict(kic=kic, inj=j, kind=kind, version=name, period_d=round(P, 5), epoch_mjd=round(ep, 5),
                         duration_h=round(dur_h, 2), depth_ppm=round(depth * 1e6, 1), off_arcsec=round(off, 2) if kind == 'off' else 0,
                         pa_deg=round(math.degrees(pa), 1) if kind == 'off' else '')
                r.update({('vet_' + k): o.get(k, '') for k in KEEP})
                rows.append(r)
    print(kic, 'done', flush=True)
with open(a.out, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ['kic']); w.writeheader(); w.writerows(rows)
