"""TTV link: is a single/double dip on a star with a TTV planet consistent with being that planet's perturber?

For a KOI with a significant sinusoidal TTV (Holczer et al. 2016), a perturber near a first-order j:j-1
resonance outside the planet (period P1) has P2 with 1/P_ttv = |j/P2 - (j-1)/P1|, so
P2 = j / ((j-1)/P1 +- 1/P_ttv) for j = 2..6 (both signs, P2 > P1); a distant non-resonant perturber gives
TTV periodicity near P2 itself, so P_ttv is added as a candidate too.
For a dip of duration D on a star of density rho (g/cc), the period of a transit of that duration lies in
P >= P_min = 365.25 d (D / 13 h)^3 (rho / 1.41) / ecc_fac^3 (b = 0 gives the shortest; eccentric orbits can
shorten D by up to ecc_fac = 2). The photometry also limits P: a single event needs no other transit
inside the data (P greater than the longest stretch of coverage on one side, allowing data gaps); a double at
separation s allows P = s/n (n = 1, 2, ...) only if no other epoch n' falls on data.
A dip is TTV-consistent when some candidate P2 (within +-10 %) satisfies both. Output: per event the best
matching P2, j and the fractional mismatch.
Usage: st_ttv.py EVENTS.jsonl(with score) HOLCZER.csv KOI_TABLE STARS.csv LCDIR OUT.jsonl
"""
import csv
import json
import math
import os
import sys

import numpy as np

CAD = 0.0204336


def p_candidates(p1, pttv):
    out = []
    if not (p1 > 0 and pttv > 0):
        return out
    for j in range(2, 7):
        for sgn in (1, -1):
            den = (j - 1) / p1 + sgn / pttv
            if den > 0:
                p2 = j / den
                if p2 > p1 * 1.05:
                    out.append((p2, f'{j}:{j - 1}'))
    if pttv > p1 * 1.05:
        out.append((pttv, 'far'))
    return out


def coverage(times, t, p, half_w=0.25):
    """True if a transit of period p through t would put another epoch on data (so p is excluded)."""
    if p <= 0:
        return True
    n_lo = math.ceil((times[0] - t) / p)
    n_hi = math.floor((times[-1] - t) / p)
    for n in range(n_lo, n_hi + 1):
        if n == 0:
            continue
        c = t + n * p
        k = np.searchsorted(times, c)
        near = 0
        for kk in (k - 1, k):
            if 0 <= kk < times.size and abs(times[kk] - c) <= half_w:
                near += 1
        if near:
            return True
    return False


def double_allowed(p, t1, t2, times):
    n = round(abs(t2 - t1) / p)
    if n < 1 or abs(abs(t2 - t1) - n * p) > 0.3:
        return False
    t0 = min(t1, t2)
    n_lo = math.ceil((times[0] - t0) / p)
    n_hi = math.floor((times[-1] - t0) / p)
    for m in range(n_lo, n_hi + 1):
        if m in (0, n):
            continue
        c = t0 + m * p
        k = np.searchsorted(times, c)
        if any(0 <= kk < times.size and abs(times[kk] - c) <= 0.25 for kk in (k - 1, k)):
            return False
    return True


def pmin_dur(dur_h, rho, ecc_fac=2.0):
    if not (rho and rho > 0):
        rho = 1.41
    return 365.25 * (dur_h / 13.0) ** 3 * (rho / 1.41) / ecc_fac ** 3


def link(ev_t, dur_h, rho, cands, times, tol=0.10):
    pmin = pmin_dur(dur_h, rho)
    best = None
    for p2, tag in cands:
        for p in (p2 * (1 - tol), p2, p2 * (1 + tol)):
            if p < pmin:
                continue
            ok = (not coverage(times, ev_t[0], p)) if len(ev_t) == 1 else double_allowed(p, ev_t[0], ev_t[1], times)
            if ok:
                mis = abs(p / p2 - 1)
                if best is None or mis < best[2]:
                    best = (p2, tag, mis)
                break
    return best


def main():
    evp, holc, koit, starsf, lcdir, out = sys.argv[1:7]
    ttv = {}
    with open(holc) as f:
        for r in csv.DictReader(f):
            ttv.setdefault(int(r['kic']), []).append((float(r['p1']), float(r['pttv'])))
    rho = {}
    with open(starsf) as f:
        for r in csv.DictReader(f):
            try:
                rho[int(r['kic'])] = float(r['dens'])
            except (ValueError, TypeError):
                pass
    rows = [json.loads(x) for x in open(evp)]
    by = {}
    for r in rows:
        if r.get('kind') in ('real', 'flip') and int(r['kic']) in ttv:
            by.setdefault((r['kic'], r['kind']), []).append(r)
    with open(out, 'w') as fo:
        for (kic, kind), lst in by.items():
            p = os.path.join(lcdir, f'{kic}.npz')
            if not os.path.exists(p):
                continue
            z = np.load(p)
            ok = np.isfinite(z['time']) & np.isfinite(z['pdc']) & (z['qual'] == 0)
            times = np.sort(z['time'][ok])
            cands = [c for p1, pt in ttv[kic] for c in p_candidates(p1, pt)]
            lst.sort(key=lambda r: -r.get('score', r['ses']))
            for r in lst[:5]:
                b = link([r['t']], r['dur_h'], rho.get(kic), cands, times)
                rec = dict(kic=kic, kind=kind, t=r['t'], dur_h=r['dur_h'], ses=r['ses'], score=r.get('score'),
                           single_link=b)
                for r2 in lst[:5]:
                    if r2 is r or abs(r2['t'] - r['t']) < 2:
                        continue
                    if (max(r['depth_ppm'], r2['depth_ppm']) <= 2 * min(r['depth_ppm'], r2['depth_ppm'])
                            and max(r['dur_h'], r2['dur_h']) <= 2 * min(r['dur_h'], r2['dur_h'])):
                        b2 = link(sorted([r['t'], r2['t']]), (r['dur_h'] + r2['dur_h']) / 2, rho.get(kic), cands, times)
                        if b2:
                            rec.setdefault('double_links', []).append(dict(t2=r2['t'], link=b2))
                fo.write(json.dumps(rec) + '\n')


if __name__ == '__main__':
    main()
