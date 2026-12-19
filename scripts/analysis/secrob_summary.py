#!/usr/bin/env python3
"""vetter v2.6.4 gate summary: every vetted row re-scored with the event-robust secondary on (v2.6.4) and off (= v2.6.3).
Usage: secrob_summary.py OUTDIR   (the merged artifacts of .github/workflows/vq-secrob.yml)"""
import csv, glob, math, os, sys, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import numpy as np
import vet_periodic as vp

OUT = sys.argv[1]
SEC = {'secondary', 'secondary-local', 'kb-secondary'}


def num(r):
    o = {}
    for k, v in r.items():
        if k in ('kic', 'fails', 'warn', 'vet_cfg', 'pass', 'dens_status', 'dens_src'):
            if k in ('kic', 'dens_status', 'dens_src'): o[k] = v
            continue
        try: o[k] = float(v) if v != '' else np.nan
        except ValueError: o[k] = v
    if 'n_tr' in o and np.isfinite(o['n_tr']): o['n_tr'] = int(o['n_tr'])
    return o


def rescore(r, on):
    if r.get('fails') == 'no-data' or str(r.get('fails', '')).startswith('error'):
        return 0, r.get('fails', ''), ''
    o = num(r); vp.verdict(o, 3, 7.0, {} if on else {'sec_robust': 0})
    return int(o['pass']), o['fails'], o['warn']


def both(rows):
    return [(r, rescore(r, False), rescore(r, True)) for r in rows]


def load(pat):
    return [r for f in sorted(glob.glob(pat)) for r in csv.DictReader(open(f))]


def report(name, rows, extra=lambda r: ''):
    b = both(rows)
    p3 = sum(x[1][0] for x in b); p4 = sum(x[2][0] for x in b)
    ed = sum('secondary-event-driven' in x[2][2].split() for x in b)
    print(f'{name}: {len(rows)} rows  v2.6.3 pass {p3}  v2.6.4 pass {p4}  (event-driven secondary released: {ed})')
    for r, a, c in b:
        if a[0] != c[0]:
            print(f'   {"GAINED" if c[0] else "LOST"} kic {r["kic"]} P {float(r["period_d"]):.4f} dur {r["duration_h"]} '
                  f'v263 fails [{a[1]}] sec_sig {r.get("sec_sig")} scan {r.get("sec_sig_scan")} half {r.get("sec_half_min")} '
                  f'-> rob {r.get("sec_sig_rob")} scan {r.get("sec_sig_scan_rob")} half {r.get("sec_half_min_rob")} k {r.get("sec_kdrop")} {extra(r)}')
    # rows whose secondary fail is released while other fails remain (would pass if only the secondary mattered)
    rel = [(r, a, c) for r, a, c in b if set(a[1].split()) & SEC and not set(c[1].split()) & SEC]
    print(f'   secondary-family fail released on {len(rel)} rows (any other fails kept)')
    return b


truth = {}
for r in csv.DictReader(open('data/revet/heldout/heldout_all.csv')):
    truth[(int(r['kic']), round(float(r['period_d']), 6))] = (r['disposition'], r.get('koi', r.get('label', '')))
ovr = {r['koi']: r['new_disposition'] for r in csv.DictReader(open('data/revet/heldout/label_overrides.csv'))}
for k, (d, koi) in list(truth.items()):
    if koi in ovr: truth[k] = (ovr[koi], koi)
ho = load(f'{OUT}/ho/s*/metrics.csv')
key = lambda r: (int(r['kic']), round(float(r['period_d']), 6))
for disp in ('CONFIRMED', 'FALSE POSITIVE'):
    rows = [r for r in ho if truth.get(key(r), ('',))[0] == disp]
    n = sum(1 for d in truth.values() if d[0] == disp)
    report(f'HELD-OUT {disp} (of {n})', rows, lambda r: truth.get(key(r), ('', ''))[1])
fa = load(f'{OUT}/fa/s*/metrics.csv')
report('INVERTED FALSE ALARMS (of 2235)', fa)
fl = load(f'{OUT}/fl/s*/metrics.csv')
b = report('FLIPPED ROBUST DETECTIONS (of 715)', fl)
bins = [(5, 10), (10, 20), (20, 30), (30, 40), (40, 50), (50, 100), (10, 30), (36, 46), (5, 100)]
for lo, hi in bins:
    s = [x for x in b if lo <= float(x[0]['period_d']) < hi]
    print(f'   flipped {lo}-{hi} d: {len(s)} rows, v2.6.3 {sum(x[1][0] for x in s)}, v2.6.4 {sum(x[2][0] for x in s)}')
tg = load(f'{OUT}/tg/metrics.csv')
print('TARGETS:')
for r, a, c in both(tg):
    print(f'   {r["kic"]} P {float(r["period_d"]):.4f}: v2.6.3 {"PASS" if a[0] else "fail " + a[1]} | v2.6.4 {"PASS" if c[0] else "fail " + c[1]} {c[2]}')
inj = load(f'{OUT}/inj*.csv')
print('INJECTIONS:')
by = collections.defaultdict(dict)
for r in inj:
    by[(r['kic'], r['inj'], r['kind'])][r['version']] = r
for kind in ('on', 'off'):
    ks = [k for k in by if k[2] == kind and 'v263' in by[k] and 'v264' in by[k]]
    p3 = sum(by[k]['v263']['vet_pass'] == '1' for k in ks); p4 = sum(by[k]['v264']['vet_pass'] == '1' for k in ks)
    lost = [k for k in ks if by[k]['v263']['vet_pass'] == '1' and by[k]['v264']['vet_pass'] != '1']
    gained = [k for k in ks if by[k]['v263']['vet_pass'] != '1' and by[k]['v264']['vet_pass'] == '1']
    print(f'   {kind}-target: {len(ks)} injections, v2.6.3 pass {p3}, v2.6.4 pass {p4}, lost {len(lost)}, gained {len(gained)}')
    for k in gained + lost:
        print('     ', 'GAINED' if k in gained else 'LOST', k, by[k]['v263']['vet_fails'], '->', by[k]['v264']['vet_warn'])
