#!/usr/bin/env python3
"""Vetter completeness table from vet_inject.py output (metrics.csv, or the "row," lines that vet-oracle.yml
prints with PRINT_COLS). Fraction of recovered injections that pass, per stage, by injected period, injected
depth and detected MES bin, and the tests that fail them (a row can fail several).
Usage: inj_vet_summary.py METRICS.csv|LOG [--md OUT.md]
"""
import argparse, collections, csv, io, sys


def load(path):
    txt = open(path, errors='replace').read()
    if 'row,' in txt and not txt.startswith('kic,'):
        lines = [l.split('row,', 1)[1] for l in txt.splitlines() if 'row,' in l]
        return list(csv.DictReader(io.StringIO('\n'.join(lines))))
    return list(csv.DictReader(io.StringIO(txt)))


BINS = dict(inj_P=[0.2, 0.3, 0.4, 0.5, 0.7, 1.0001], inj_depth_ppm=[100, 200, 400, 800, 1600, 3001],
            det_mes=[7.1, 10, 15, 30, 100, 1e9])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('src'); ap.add_argument('--md')
    a = ap.parse_args()
    R = load(a.src)
    out = []
    for st in sorted({r['stage'] for r in R}):
        r = [x for x in R if x['stage'] == st]
        n = len(r); p = sum(x['pass'] == '1' for x in r)
        out.append(f'### {st}: {p} of {n} recovered injections pass v2.2 ({100 * p / n:.1f} %)\n')
        for key, edges in BINS.items():
            cells = []
            for lo, hi in zip(edges, edges[1:]):
                s = [x for x in r if x[key] and lo <= float(x[key]) < hi]
                if s:
                    k = sum(x['pass'] == '1' for x in s)
                    cells.append(f'{lo:g}-{hi:g}: {k}/{len(s)} ({100 * k / len(s):.0f} %)')
            out.append(f'- by {key}: ' + '; '.join(cells))
        c = collections.Counter(); only = collections.Counter()
        for x in r:
            if x['pass'] != '1':
                fs = (x['fails'] or '').replace(';', ' ').split()
                fs = ['error' if f.startswith('error') else f for f in fs]
                fs = list(dict.fromkeys(fs))
                for f in fs:
                    c[f] += 1
                if len(fs) == 1:
                    only[fs[0]] += 1
        out.append(f'- failing tests ({n - p} failures; a row can fail several): '
                   + ', '.join(f'{k} {v} (alone {only.get(k, 0)})' for k, v in c.most_common()))
        out.append('')
    txt = '\n'.join(out)
    print(txt)
    if a.md:
        open(a.md, 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
