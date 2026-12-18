"""Microlensing / single-event stage 1 on the weird full-run features (no light curves needed).
Selects stars whose strongest brightening (or, for the flipped control, dip) is single, outside the
shared-glitch mask, not rollband, not on many other stars at the same time, and much stronger than the
star's other events of the same sign. Usage: stage1.py FEATURES.csv MASK.csv OUT_PREFIX

The selection lives in Population / star_select() so inject.py runs the same code on injected stars."""
import csv, os, sys, numpy as np
from scipy.stats import poisson
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from mask_util import Mask
csv.field_size_limit(10**8)
STEPS = ('has', 'unmasked', 'depth', 'single', 'notrb', 'notshared', 'notperiodic')


def toks(s):
    out = []
    for x in (s or '').split(';'):
        if x:
            t, d, du, rb = map(float, x.split(':'))
            out.append((t, d, du, rb))
    return out


class Population:
    """All event times (both signs, all stars) of the production run, for the same-time check."""
    def __init__(self, rows):
        ev = sorted((e[0], int(r['kic'])) for r in rows for nm in ('dip', 'brt') for e in toks(r[f'{nm}_top']))
        self.t = np.array([x[0] for x in ev]); self.k = np.array([x[1] for x in ev], dtype=np.int64)

    def nshared(self, t, kic, w=0.25):   # number of OTHER stars (unique KICs) with an event within +-w d
        lo, hi = np.searchsorted(self.t, t - w), np.searchsorted(self.t, t + w)
        return len(set(self.k[lo:hi].tolist()) - {int(kic)})

    def bkg(self, t):                    # local background: events per 0.5 d in +-15 d
        return (np.searchsorted(self.t, t + 15) - np.searchsorted(self.t, t - 15)) / 60.0


def star_select(r, nm, masked, pop):
    """Stage-1 cuts for one star's feature row. Returns (selected dict or None, last step passed or reason)."""
    ev_all = toks(r[f'{nm}_top'])
    if not ev_all:
        return None, 'no-event'
    ev = [e for e in ev_all if not masked(e[0])]
    if not ev:
        return None, 'all-masked'
    ev.sort(key=lambda e: -e[1])
    e1 = ev[0]
    if e1[1] < 8 or e1[2] < 0.1:          # >= 8 sigma, >= 0.1 d (5 long cadences)
        return None, 'weak/short'
    d2 = ev[1][1] if len(ev) > 1 else 0.0
    # single: the next event of the same sign is < 40% as strong, and the star has few events of that sign
    nmask = len(ev_all) - len(ev)
    if d2 > 0.4 * e1[1] or int(float(r[f'n_{nm}'])) - nmask > 4:
        return None, 'not-single'
    if e1[3] > 0.2:
        return None, 'rollband'
    k = pop.nshared(e1[0], r['kic']); lam = max(pop.bkg(e1[0]), 0.5)
    if poisson.sf(k - 1, lam) < 1e-3:
        return None, 'shared'
    if float(r['per_frac']) >= 0.8:
        return None, 'periodic'
    return dict(kic=r['kic'], t=e1[0], sig=e1[1], dur=e1[2], d2=d2, n=r[f'n_{nm}'], sap=r.get(f'{nm}_sap', ''),
                edge=r.get(f'{nm}_edge', ''), noise_ppm=r['noise_ppm'], n_good=r['n_good'], nshared=k), 'ok'


FAIL_AT = {'no-event': 0, 'all-masked': 1, 'weak/short': 2, 'not-single': 3, 'rollband': 4, 'shared': 5, 'periodic': 6, 'ok': 7}

if __name__ == '__main__':
    feat, maskf, outp = sys.argv[1:4]
    masked = Mask.load(maskf)
    rows = [r for r in csv.DictReader(open(feat)) if r.get('status') == 'ok']
    pop = Population(rows)
    for nm in ('brt', 'dip'):
        sel = []; cnt = dict(total=len(rows), **{s: 0 for s in STEPS})
        for r in rows:
            o, why = star_select(r, nm, masked, pop)
            for s in STEPS[:FAIL_AT[why]]:
                cnt[s] += 1
            if o:
                sel.append(o)
        print(nm, cnt, file=sys.stderr)
        with open(f'{outp}_{nm}.csv', 'w', newline='') as fo:
            if sel:
                w = csv.DictWriter(fo, fieldnames=list(sel[0].keys())); w.writeheader(); w.writerows(sel)
