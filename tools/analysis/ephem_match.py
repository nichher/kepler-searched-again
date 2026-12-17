#!/usr/bin/env python3
"""Ephemeris matching (after Coughlin et al. 2014, AJ 147, 119): flag a detection whose period and epoch match a
known signal (KOI, TCE, Kirk EB) or another detection on a DIFFERENT star, as possible contamination.

A pair (P1, T1) / (P2, T2) matches when P1/P2 is close to a ratio m:n in RATIOS so that, over the Kepler baseline
(~1,470 d), the accumulated drift of P1 against (m/n) P2 stays under half the longer duration, AND the epochs line
line up: >= 80 % of the longer-period signal's transits fall within that window of a transit of the other. Each match carries the angular separation and Kepler magnitudes,
so the reader can judge (Coughlin: direct PRF overlap within ~1', or column anomaly / reflection over larger
distances on the same CCD). Usage:
  ephem_match.py CANDS.csv KNOWN.csv POS.csv --out matches.csv
CANDS: kic, period_d, epoch_mjd, duration_h[, ra, dec]   KNOWN: source, kic, label, disposition, period_d,
epoch_bkjd, duration_h   POS: kepid, ra, dec, kepmag
"""
import argparse, csv, math
from fractions import Fraction

BASELINE = 1470.0          # d, Kepler Q0-Q17
BKJD_TO_MJD = 54832.5
RATIOS = [Fraction(a, b) for a in range(1, 6) for b in range(1, 6) if math.gcd(a, b) == 1]


def sep_arcmin(ra1, de1, ra2, de2):
    if not all(math.isfinite(x) for x in (ra1, de1, ra2, de2)):
        return float('inf')     # non-finite coordinates never count as close (DeepSeek review)
    r = math.radians
    c = (math.sin(r(de1)) * math.sin(r(de2)) + math.cos(r(de1)) * math.cos(r(de2)) * math.cos(r(ra1 - ra2)))
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 60


T0, T1 = 54953.0, 56424.0   # Kepler data span, MJD


def times(p, t, lo=T0, hi=T1):
    import numpy as np
    k0 = math.ceil((lo - t) / p); k1 = math.floor((hi - t) / p)
    return np.arange(k0, k1 + 1) * p + t


def match(p1, t1, d1, p2, t2, d2):
    """ratio string when p1 ~ (m/n) p2 (drift over the baseline < half the longer duration) and >= 80 % of the
    longer-period signal's transits that can coincide (1 in k for a ratio with denominator k) fall within that
    half-duration of a transit of the other; else None."""
    import numpy as np
    win = 0.5 * max(d1, d2)
    for q in RATIOS:
        pp = p2 * q.numerator / q.denominator
        if abs(p1 - pp) * BASELINE / max(p1, pp) > win:
            continue
        (pl, tl), (ps, ts) = ((p1, t1), (p2, t2)) if p1 >= p2 else ((p2, t2), (p1, t1))
        tt = times(pl, tl)
        if not len(tt):
            continue
        ph = (tt - ts) % ps
        hit = np.minimum(ph, ps - ph) < win
        # For a non-integer ratio (e.g. 3:2) only one in every k transits of the longer signal can coincide with a
        # transit of the shorter one (k = denominator of P_long/P_short in lowest terms), so 80 % of all of them
        # could never be reached and those RATIOS were dead (code review 2026-12-17): require 80 % of 1/k.
        k = max(q, 1 / q).denominator
        if hit.mean() >= 0.8 / k:
            return f'{q.numerator}:{q.denominator}'
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cands'); ap.add_argument('known'); ap.add_argument('pos')
    ap.add_argument('--out', required=True); ap.add_argument('--max-sep', type=float, default=30.0, help='arcmin (column anomalies can reach further: raise it and judge with ephem_chance.py)')
    a = ap.parse_args()
    pos = {}
    for r in csv.DictReader(open(a.pos)):
        try:
            pos[r['kepid']] = (float(r['ra']), float(r['dec']), float(r['kepmag'] or 'nan'))
        except ValueError:
            pass
    known = []
    for r in csv.DictReader(open(a.known)):
        try:
            p = float(r['period_d']); t = float(r['epoch_bkjd']) + BKJD_TO_MJD
            d = float(r['duration_h'] or 3) / 24
        except ValueError:
            continue
        if p > 0 and r['kic'] in pos:
            known.append((r['source'], r['kic'], f"{r['label']} {r['disposition']}".strip(), p, t, d))
    cands = list(csv.DictReader(open(a.cands)))
    out = []
    for c in cands:
        k = c['kic']
        if c.get('ra'):
            ra, de, km = float(c['ra']), float(c['dec']), float('nan')
        elif k in pos:
            ra, de, km = pos[k]
        else:
            print(f'skipped {k}: no coordinates'); continue
        p1, t1, d1 = float(c['period_d']), float(c['epoch_mjd']), float(c['duration_h']) / 24
        pool = known + [('CAND', o['kic'], 'candidate', float(o['period_d']), float(o['epoch_mjd']),
                         float(o['duration_h']) / 24) for o in cands if o['kic'] != k]
        for src, kk, lab, p2, t2, d2 in pool:
            if kk == k:
                continue
            q = match(p1, t1, d1, p2, t2, d2)
            if not q:
                continue
            if kk in pos:
                ra2, de2, km2 = pos[kk]
            else:
                o = next((o for o in cands if o['kic'] == kk), None)
                if not o or not o.get('ra'):
                    continue
                ra2, de2, km2 = float(o['ra']), float(o['dec']), float('nan')
            s = sep_arcmin(ra, de, ra2, de2)
            if s <= a.max_sep:
                out.append(dict(kic=k, period_d=p1, match_src=src, match_kic=kk, match_label=lab, match_period=p2,
                                ratio=q, sep_arcmin=round(s, 2), kepmag_match=km2))
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['kic', 'period_d', 'match_src', 'match_kic', 'match_label', 'match_period',
                                          'ratio', 'sep_arcmin', 'kepmag_match'])
        w.writeheader(); w.writerows(out)
    print(f'{len(out)} matches for {len({o["kic"] for o in out})} of {len(cands)} candidates')


if __name__ == '__main__':
    main()
