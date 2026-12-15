#!/usr/bin/env python3
"""Injection-recovery tally for kr_search runs with KR_INJECT / KR_INJECT_RANDOM (stretch goal 4).

Each star file has "inj <kic> <P> <t0_mjd> <depth_ppm> <dur_h>" lines and the search's "tce" lines
("tce kic pass dur mes P epoch nev sesmax mes_wo det ..."). An injection is recovered when any detected
TCE (det 1, any pass) has a period within --ptol (fractional) of P, P/2, 2P, P/3 or 3P and an epoch
within half a duration (or 0.1 d) of an injected transit time.
Prints recovery by period and depth bin and writes PREFIX_rows.csv.
Usage: injection_recovery.py STARDIR [...] [--ptol 0.001] [--out PREFIX]
"""
import argparse, csv, glob, math, os, sys
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dirs', nargs='+')
    ap.add_argument('--ptol', type=float, default=0.001)
    ap.add_argument('--out', default='injrec')
    a = ap.parse_args()
    rows = []
    for d in a.dirs:
        for f in glob.glob(os.path.join(d, '**', 'stars', '*.txt'), recursive=True):
            L = open(f, errors='replace').read().splitlines()
            if not L or ' ok ' not in L[0]:
                continue
            inj = [l.split() for l in L if l.startswith('inj ')]
            tces = []
            for l in L:
                if l.startswith('tce '):
                    p = l.split()
                    if len(p) > 11 and p[11] == '1':
                        tces.append((float(p[5]), float(p[6]), float(p[4]), float(p[3])))
            for p in inj:
                kic, P, t0, dep, dur = int(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[5])
                hit = None
                for tp, te, mes, td in tces:
                    for m in (1, 0.5, 2, 1 / 3, 3):
                        if abs(tp - m * P) <= a.ptol * m * P:
                            ph = (te - t0) / P
                            if abs(ph - round(ph)) * P <= max(dur / 48, 0.1):
                                hit = (tp, mes, m, td)
                                break
                    if hit:
                        break
                rows.append(dict(kic=kic, P=P, depth_ppm=dep, dur_h=dur,
                                 target_mes=float(p[6]) if len(p) > 6 else '', recovered=int(bool(hit)),
                                 det_P=hit[0] if hit else '', det_mes=hit[1] if hit else '',
                                 alias=hit[2] if hit else '', det_dur=hit[3] if hit else '',
                                 n_tce=len(tces)))
    if not rows:
        print('no injections found'); return 1
    with open(a.out + '_rows.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    def tab(key, edges, label):
        b = defaultdict(lambda: [0, 0])
        for r in rows:
            v = r[key]
            for lo, hi in zip(edges, edges[1:]):
                if lo <= v < hi:
                    b[(lo, hi)][0] += r['recovered']; b[(lo, hi)][1] += 1
        print(label + ': ' + '  '.join(f'{lo:g}-{hi:g}: {k}/{n} ({100*k/max(n,1):.0f}%)' for (lo, hi), (k, n) in sorted(b.items())))
    n = len(rows); k = sum(r['recovered'] for r in rows)
    print(f'{k}/{n} injections recovered ({100*k/n:.1f}%)')
    tab('P', [0.2, 0.3, 0.4, 0.5, 0.7, 1.0001], 'by period (d)')
    tab('depth_ppm', [100, 200, 400, 800, 1600, 3001], 'by depth (ppm)')
    tab('dur_h', [0, 0.75, 1.0, 1.5, 3, 100], 'by duration (h)')
    if all(r['target_mes'] != '' for r in rows):   # KR_INJ_MES runs: recovery against the target MES
        tab('target_mes', [0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 100], 'by target MES')
    return 0


if __name__ == '__main__':
    sys.exit(main())
