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
A dip is TTV-consistent when some candidate P2 (within +-10 %) satisfies both. For long-term TTVs
(parabolic, or periodic over >= 1000 d) the perturber's period is not pinned by this simple model, so any
allowed period >= max(3 P1, 200 d) counts ('range' link; weaker than a resonant match). Output: per event the best
matching P2, j and the fractional mismatch.
Usage: st_ttv.py EVENTS.jsonl(with score) TTV_LINKS.csv STARS.csv LCDIR OUT.jsonl  (TTV_LINKS: kic,koi,p1,pttv)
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
    if pttv >= 1000:
        # a long-term (parabolic or > 1000 d) TTV is produced by an outer perturber at any long period (the
        # non-resonant 'chopping'/secular signal does not pin P2): accept any period >= max(3 P1, 200 d)
        out.append((max(3 * p1, 200.0), 'range'))
    return out


def segments(times, gap=0.25):
    """Contiguous data stretches [[start, end], ...] (split at gaps > gap days) from cadence times."""
    t = np.sort(np.asarray(times, float))
    if t.size == 0:
        return []
    br = np.flatnonzero(np.diff(t) > gap)
    return [[float(a), float(b)] for a, b in zip(np.r_[t[0], t[br + 1]], np.r_[t[br], t[-1]])]


def on_data(seg, c, pad=0.1):
    return any(a - pad <= c <= b + pad for a, b in seg)


def coverage(seg, t, p, pad=0.1):
    """True if a transit of period p through t would put another epoch on data (so p is excluded); pad is the
    transit half-duration, so an epoch whose transit overlaps a data edge counts as on data."""
    if p <= 0 or not seg:
        return True
    lo, hi = seg[0][0], seg[-1][1]
    for n in range(math.ceil((lo - pad - t) / p), math.floor((hi + pad - t) / p) + 1):
        if n != 0 and on_data(seg, t + n * p, pad):
            return True
    return False


def double_allowed(p, t1, t2, seg, pad=0.1):
    """Period p fits two events at t1, t2 (separation = n p within 0.3 d) and puts no other epoch on data."""
    n = round(abs(t2 - t1) / p)
    if n < 1 or abs(abs(t2 - t1) - n * p) > 0.3:
        return False
    t0 = min(t1, t2)
    lo, hi = seg[0][0], seg[-1][1]
    for m in range(math.ceil((lo - pad - t0) / p), math.floor((hi + pad - t0) / p) + 1):
        if m not in (0, n) and on_data(seg, t0 + m * p, pad):
            return False
    return True


def pmin_dur(dur_h, rho, ecc_fac=2.0):
    if not (rho and rho > 0):
        rho = 1.41
    return 365.25 * (dur_h / 13.0) ** 3 * (rho / 1.41) / ecc_fac ** 3


def double_periods(t1, t2, seg, pmin, nmax=20, pad=0.1):
    """All periods s/n (n = 1..nmax) allowed for a double at t1, t2."""
    s = abs(t2 - t1)
    return [s / n for n in range(1, nmax + 1) if s / n >= pmin and double_allowed(s / n, t1, t2, seg, pad)]


def link(ev_t, dur_h, rho, cands, seg, tol=0.10):
    """Best (P2, tag, fractional mismatch) among TTV candidate periods that the photometry allows, or None.
    Single: any period within +-tol of P2 (21 samples), >= P_min from the duration, with no other epoch on data.
    Double: one of the allowed periods s/n within +-tol of P2."""
    pmin = pmin_dur(dur_h, rho)
    pad = max(0.1, dur_h / 48.0)
    best = None
    if len(ev_t) == 2:
        allowed = double_periods(ev_t[0], ev_t[1], seg, pmin, pad=pad)
    for p2, tag in cands:
        if tag == 'range':
            if len(ev_t) == 1:
                grid = np.geomspace(max(p2, pmin), 5000.0, 40) if max(p2, pmin) < 5000 else []
                ps = [p for p in grid if not coverage(seg, ev_t[0], p, pad)]
            else:
                ps = [p for p in allowed if p >= p2]
            if ps:
                b = (round(min(ps), 1), 'range', 0.0)
                if best is None or best[2] > 0:
                    best = b
            continue
        if len(ev_t) == 1:
            ps = [p for p in np.linspace(p2 * (1 - tol), p2 * (1 + tol), 21) if p >= pmin and not coverage(seg, ev_t[0], p, pad)]
        else:
            ps = [p for p in allowed if abs(p / p2 - 1) <= tol]
        if ps:
            mis = min(abs(p / p2 - 1) for p in ps)
            if best is None or mis < best[2] or best[1] == 'range':
                best = (round(float(p2), 2), tag, round(float(mis), 4))
    return best


def load_ttv(path):
    ttv = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            ttv.setdefault(int(r['kic']), []).append((float(r['p1']), float(r['pttv'])))
    return ttv


def star_links(kic, evs, ttv, rho, seg, top=5):
    """TTV-link records for a star's top events (by score, else SES): singles and every compatible pair."""
    cands = [c for p1, pt in ttv[kic] for c in p_candidates(p1, pt)]
    evs = sorted(evs, key=lambda r: -(r.get('score') if r.get('score') is not None else r['ses']))[:top]
    out = []
    for r in evs:
        rec = dict(kic=kic, kind=r['kind'], t=r['t'], dur_h=r['dur_h'], ses=r['ses'], depth_ppm=r['depth_ppm'],
                   score=r.get('score'), single_link=link([r['t']], r['dur_h'], rho, cands, seg), double_links=[])
        for r2 in evs:
            if r2 is r or abs(r2['t'] - r['t']) < 2:
                continue
            if (max(r['depth_ppm'], r2['depth_ppm']) <= 2 * min(r['depth_ppm'], r2['depth_ppm'])
                    and max(r['dur_h'], r2['dur_h']) <= 2 * min(r['dur_h'], r2['dur_h'])):
                b2 = link(sorted([r['t'], r2['t']]), (r['dur_h'] + r2['dur_h']) / 2, rho, cands, seg)
                if b2:
                    rec['double_links'].append(dict(t2=r2['t'], link=b2))
        out.append(rec)
    return out


def main():
    evp, ttvf, starsf, lcdir, out = sys.argv[1:6]
    ttv = load_ttv(ttvf)
    rho = {}
    with open(starsf) as f:
        for r in csv.DictReader(f):
            try:
                rho[int(r['kic'])] = float(r['dens'])
            except (ValueError, TypeError):
                pass
    rows = [json.loads(x) for x in open(evp)]
    cov = {r['kic']: r['seg'] for r in rows if r.get('kind') == 'cov'}
    by = {}
    for r in rows:
        if r.get('kind') in ('real', 'flip') and int(r['kic']) in ttv:
            by.setdefault((r['kic'], r['kind']), []).append(r)
    with open(out, 'w') as fo:
        for (kic, kind), lst in sorted(by.items()):
            seg = cov.get(kic)
            if seg is None:
                p = os.path.join(lcdir, f'{kic}.npz')
                if not os.path.exists(p):
                    continue
                z = np.load(p)
                ok = np.isfinite(z['time']) & np.isfinite(z['pdc']) & (z['qual'] == 0)
                seg = segments(z['time'][ok])
            for rec in star_links(kic, lst, ttv, rho.get(kic), seg):
                fo.write(json.dumps(rec) + '\n')


if __name__ == '__main__':
    main()
