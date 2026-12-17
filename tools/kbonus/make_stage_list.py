#!/usr/bin/env python3
"""Random stage sample of usable KBonus background sources (docs/background_stars.md).

Usage: make_stage_list.py SOURCE_CATALOG.fits OUT.txt [--n 10000] [--gmax 18] [--min-q 4] [--seed S]
       [--exclude data/lists/kbonus_pilot.txt[,more lists]] [--targets KIC_LIST[,...]] [--keep-known KOI_CSV]
Usable = background (KIC not the TPF's own target), G < gmax, PSF photometry in >= min-q quarters. With --targets,
sources whose own KIC is a DR25 target (the main run searches them) are dropped, except hosts in --keep-known
(default data/known/dr25_koi_ephem.csv), kept as a built-in completeness check. Same line
format and pid rule as make_pilot_list.py (pid = 900000000 + catalog row), so lists never clash; role 'stage'.
"""
import argparse
import numpy as np
from astropy.io import fits

ap = argparse.ArgumentParser()
ap.add_argument('src'); ap.add_argument('out')
ap.add_argument('--n', type=int, default=10000); ap.add_argument('--gmax', type=float, default=18.0)
ap.add_argument('--min-q', type=int, default=4); ap.add_argument('--seed', type=int, default=20261216)
ap.add_argument('--exclude', default='data/lists/kbonus_pilot.txt', help='comma-separated KBonus lists already searched')
ap.add_argument('--targets', default='', help='comma-separated KIC lists of DR25 targets (first column)')
ap.add_argument('--keep-known', default='data/known/dr25_koi_ephem.csv', help='CSV with a kic column: KOI hosts to keep')
ap.add_argument('--nn', help='KBonus KOI-neighbour catalog: fills nn_koi_kic / nn_dist_arcsec for the leakage match')
a = ap.parse_args()
t = fits.open(a.src)[1].data
excl = {int(l.split()[0]) - 900000000 for fn in filter(None, a.exclude.split(',')) for l in open(fn)
        if l.strip() and not l.startswith('#')}
tg = {int(l.split()[0]) for fn in filter(None, a.targets.split(',')) for l in open(fn) if l.split() and l.split()[0].isdigit()}
if tg:
    import csv
    tg -= {int(r['kic']) for r in csv.DictReader(open(a.keep_known))}
nq = np.array([s.count('1') for s in t['psf_avail']])
use = (t['kic'] != t['tpforg']) & (t['phot_g_mean_mag'] < a.gmax) & (nq >= a.min_q)
n_tg = int((use & np.isin(t['kic'], list(tg))).sum()) if tg else 0
if tg:
    use &= ~np.isin(t['kic'], list(tg))   # review 2026-12-16: ~10 % of 'background' sources are DR25 targets
cand = np.array([i for i in np.flatnonzero(use) if i not in excl])
nn = {}
if a.nn:
    nn = {r['gaia_designation']: (int(r['nn_koi']), float(r['nn_dist'])) for r in fits.open(a.nn)[1].data if r['nn_dist'] > 0}
sel = np.sort(np.random.default_rng(a.seed).choice(cand, size=min(a.n, cand.size), replace=False))


def path(fname):
    s = fname.split('-')[-1]
    return f'lcs/{s[:4]}/{s}/hlsp_kbonus-bkg_kepler_kepler_{fname}_kepler_v1.0_lc.fits'


with open(a.out, 'w') as f:
    f.write(f'# KBonus stage: {sel.size} of {cand.size} usable background sources (G < {a.gmax}, PSF quarters >= {a.min_q}), '
            f'seed {a.seed}, excluded lists {a.exclude}, {n_tg} DR25 targets dropped (KOI hosts kept)\n# pid gaia_source_id mast_path G role tpf_target nn_koi_kic nn_dist_arcsec psffrac\n')
    for i in sel:
        f.write(f"{900000000 + i} {t['gaia_designation'][i].split()[-1]} {path(t['fname'][i].strip())} "
                f"{t['phot_g_mean_mag'][i]:.3f} stage {t['tpforg'][i]} {nn.get(t['gaia_designation'][i], (0, 0))[0]} "
                f"{nn.get(t['gaia_designation'][i], (0, 0.0))[1]:.2f} {t['psffrac'][i]:.3f}\n")
print(f'{sel.size} of {cand.size} ({n_tg} DR25 targets dropped) -> {a.out}')
