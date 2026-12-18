"""Microlensing / single-event stage 1 on the weird full-run features (no light curves needed).
Selects stars whose strongest brightening (or, for the flipped control, dip) is single, outside the
shared-glitch mask, not rollband, not on many other stars at the same time, and much stronger than the
star's other events of the same sign. Usage: stage1.py FEATURES.csv MASK.csv OUT_PREFIX"""
import csv, sys, numpy as np
csv.field_size_limit(10**8)
feat, maskf, outp = sys.argv[1:4]
iv = sorted((float(r['start_bkjd']), float(r['end_bkjd'])) for r in csv.DictReader(open(maskf)))
st = np.array([a for a, b in iv]); en = np.array([b for a, b in iv])
def masked(t):
    k = np.searchsorted(st, t, side='right') - 1
    return k >= 0 and t <= en[k]
def toks(s):
    out = []
    for x in (s or '').split(';'):
        if x:
            t, d, du, rb = map(float, x.split(':'))
            out.append((t, d, du, rb))
    return out
rows = [r for r in csv.DictReader(open(feat)) if r.get('status') == 'ok']
# all event times (both signs, all stars) for the same-time check
_ev = sorted((e[0], int(r['kic'])) for r in rows for nm in ('dip', 'brt') for e in toks(r[f'{nm}_top']))
allt = np.array([x[0] for x in _ev]); allk = np.array([x[1] for x in _ev])
def nshared(t, kic, w=0.25):   # number of OTHER stars (unique KICs) with an event within +-w d
    lo, hi = np.searchsorted(allt, t - w), np.searchsorted(allt, t + w)
    return len(set(allk[lo:hi].tolist()) - {kic})
# local background: events per 0.5 d in +-15 d
def bkg(t):
    return (np.searchsorted(allt, t + 15) - np.searchsorted(allt, t - 15)) / 60.0
from scipy.stats import poisson
res = {}
for nm in ('brt', 'dip'):
    sel = []
    cnt = dict(total=0, has=0, unmasked=0, depth=0, single=0, notrb=0, notshared=0, notperiodic=0)
    for r in rows:
        cnt['total'] += 1
        ev = toks(r[f'{nm}_top'])
        if not ev:
            continue
        cnt['has'] += 1
        ev = [e for e in ev if not masked(e[0])]
        if not ev:
            continue
        cnt['unmasked'] += 1
        ev.sort(key=lambda e: -e[1])
        e1 = ev[0]
        if e1[1] < 8 or e1[2] < 0.1:          # >= 8 sigma, >= 0.1 d (5 long cadences)
            continue
        cnt['depth'] += 1
        d2 = ev[1][1] if len(ev) > 1 else 0.0
        # single: the next event of the same sign is < 40% as strong, and the star has few events of that sign
        nmask = len(toks(r[f'{nm}_top'])) - len(ev)
        if d2 > 0.4 * e1[1] or int(r[f'n_{nm}']) - nmask > 4:
            continue
        cnt['single'] += 1
        if e1[3] > 0.2:
            continue
        cnt['notrb'] += 1
        k = nshared(e1[0], int(r['kic'])); lam = max(bkg(e1[0]), 0.5)
        if poisson.sf(k - 1, lam) < 1e-3:
            continue
        cnt['notshared'] += 1
        if float(r['per_frac']) >= 0.8:
            continue
        cnt['notperiodic'] += 1
        sel.append(dict(kic=r['kic'], t=e1[0], sig=e1[1], dur=e1[2], d2=d2, n=r[f'n_{nm}'], sap=r[f'{nm}_sap'],
                        edge=r[f'{nm}_edge'], noise_ppm=r['noise_ppm'], n_good=r['n_good'], nshared=k))
    res[nm] = sel
    print(nm, cnt, file=sys.stderr)
    with open(f'{outp}_{nm}.csv', 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(sel[0].keys())); w.writeheader(); w.writerows(sel)
