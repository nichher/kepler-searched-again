#!/usr/bin/env python3
"""Cross-match detections with every known Kepler signal on the same star (data/known/all_known_signals.csv:
cumulative KOIs of all deliveries, Q1-Q16 / DR24 / DR25 TCEs, Kirk et al. 2016 eclipsing binaries).
DR25's KOI list alone (dr25_koi_ephem.csv) misses ~1,500 earlier KOIs, e.g. K04084.02 and K05283.01.

Usage: xmatch_known.py DETECTIONS.csv [--tol 0.005]     (columns kic, period_d)
Prints one line per detection: matches at the same period or x2, /2, x3, /3 (relative tolerance tol), any
EB-catalogue entry for the star whatever its period, and the star's KOI count; NEW when nothing matches.
"""
import argparse, collections, csv, os
HERE = os.path.dirname(os.path.abspath(__file__))
KNOWN = os.path.join(HERE, '..', '..', 'data', 'known', 'all_known_signals.csv')


def load(path=KNOWN):
    k = collections.defaultdict(list)
    for r in csv.DictReader(open(path)):
        try:
            p = float(r['period_d'])
        except ValueError:
            p = float('nan')
        # Kirk+2016 rows carry zero-padded KIC numbers ('07037405'); without int() they never matched.
        k[str(int(r['kic']))].append((r['source'], f"{r['label']} {r['disposition']}".strip(), p))
    return k


def match(known, kic, P, tol=0.005):
    out = []
    for src, lab, p in known.get(kic, []):
        if src.startswith('EB'):
            out.append(f'{src} ({lab}, P={p:.4f})')
        if p != p:
            continue
        for m, name in ((1, '='), (2, 'x2'), (0.5, '/2'), (3, 'x3'), (1 / 3, '/3')):
            if abs(P / (p * m) - 1) < tol:
                out.append(f'{src} {lab} {name}')
                break
    return sorted(set(out))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('csv'); ap.add_argument('--tol', type=float, default=0.005)
    a = ap.parse_args(); known = load()
    for r in csv.DictReader(open(a.csv)):
        P = float(r['period_d']); m = match(known, r['kic'], P, a.tol)
        nkoi = sum(1 for s, _, _ in known.get(r['kic'], []) if s == 'KOI')
        print(r['kic'], f'{P:.5f}', '; '.join(m) or 'NEW', f'(star KOIs {nkoi})')


if __name__ == '__main__':
    main()
