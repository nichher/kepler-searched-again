#!/usr/bin/env python3
"""Pilot sample of KBonus background sources (docs/background_stars.md).

Usage: make_pilot_list.py SOURCE_CATALOG.fits KOI_NN_CATALOG.fits OUT.txt [--n-field 300] [--radius 0.5]
       [--ra 298.9276 --dec 40.4060] [--gmax 17.5] [--min-q 8] [--seed 20261215]

Background source = KBonus row whose KIC is not the TPF's own target (kic != tpforg).
Sample, inside one module-sized patch (radius in deg; the default centre is the 0.5-deg patch with the most
usable KOI neighbours, found once by a grid search over the catalog):
  role nn    every usable background source within 30" of a KOI host (KBonus KOI-neighbour catalog):
             the leakage test (the KOI's signal can bleed into a neighbour's PSF photometry)
  role field --n-field more usable background sources, seeded random draw
Usable = G < gmax and PSF photometry in >= min-q quarters (psf_avail).
Output lines: pid gaia_source_id mast_path G role tpf_target nn_koi_kic nn_dist_arcsec psffrac
pid = 900000000 + row number (a 9-digit stand-in for a KIC, which the pipeline scripts need).
"""
import argparse
import numpy as np
from astropy.io import fits

ap = argparse.ArgumentParser()
ap.add_argument('src'); ap.add_argument('nn'); ap.add_argument('out')
ap.add_argument('--n-field', type=int, default=300); ap.add_argument('--radius', type=float, default=0.5)
ap.add_argument('--ra', type=float, default=298.9275548884112); ap.add_argument('--dec', type=float, default=40.40604170190533)
ap.add_argument('--gmax', type=float, default=17.5); ap.add_argument('--min-q', type=int, default=8)
ap.add_argument('--seed', type=int, default=20261215)
a = ap.parse_args()

t = fits.open(a.src)[1].data
k = fits.open(a.nn)[1].data
nn = {r['gaia_designation']: (int(r['nn_koi']), float(r['nn_dist'])) for r in k if r['nn_dist'] > 0}
bkg = t['kic'] != t['tpforg']
G = t['phot_g_mean_mag']
nq = np.array([s.count('1') for s in t['psf_avail']])
d = np.hypot((t['ra'] - a.ra) * np.cos(np.radians(a.dec)), t['dec'] - a.dec)
use = bkg & (G < a.gmax) & (nq >= a.min_q) & (d < a.radius)
isnn = np.array([g in nn for g in t['gaia_designation']])
sel_nn = np.flatnonzero(use & isnn)
rest = np.flatnonzero(use & ~isnn)
rng = np.random.default_rng(a.seed)
sel_f = np.sort(rng.choice(rest, size=min(a.n_field, rest.size), replace=False))


def path(fname):
    s = fname.split('-')[-1]          # kic-003357387 -> 003357387 ; gaia-dr3-2049... -> 2049...
    return f'lcs/{s[:4]}/{s}/hlsp_kbonus-bkg_kepler_kepler_{fname}_kepler_v1.0_lc.fits'


with open(a.out, 'w') as f:
    f.write(f'# KBonus pilot: centre {a.ra:.4f} {a.dec:.4f} r {a.radius} deg, G < {a.gmax}, PSF quarters >= {a.min_q}; '
            f'{sel_nn.size} KOI neighbours + {sel_f.size} field (seed {a.seed})\n')
    f.write('# pid gaia_source_id mast_path G role tpf_target nn_koi_kic nn_dist_arcsec psffrac\n')
    for role, rows in (('nn', sel_nn), ('field', sel_f)):
        for i in rows:
            gid = t['gaia_designation'][i].split()[-1]
            nk, nd = nn.get(t['gaia_designation'][i], (0, 0.0))
            f.write(f'{900000000 + i} {gid} {path(t["fname"][i].strip())} {G[i]:.3f} {role} {t["tpforg"][i]} {nk} {nd:.2f} {t["psffrac"][i]:.3f}\n')
print(f'{sel_nn.size} nn + {sel_f.size} field -> {a.out}')
