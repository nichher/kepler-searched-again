#!/usr/bin/env python3
"""Summarise longdur_run.py output (part CSVs): recovery gain vs added false alarms, old (A) vs new (B, C, D).
Usage: longdur_report.py part*.csv [--thr 7.1]"""
import argparse, csv, sys
import numpy as np

ap = argparse.ArgumentParser(); ap.add_argument('files', nargs='+'); ap.add_argument('--thr', type=float, default=7.1)
a = ap.parse_args()
rows = []
for f in a.files:
    rows += list(csv.DictReader(open(f)))
fl = lambda x: float(x) if x not in ('', None) else np.nan  # noqa: E731
CF = ['A', 'B', 'C', 'D']


def by_star(kind):
    d = {}
    for r in rows:
        if r['kind'] == kind:
            d.setdefault((r['kic'], r['P_inj']), {})[r['cfg']] = r
    return {k: v for k, v in d.items() if all(c in v for c in CF)}


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return c - h, c + h


def mcnemar(b, c):   # exact two-sided sign test on discordant pairs
    from math import comb
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)


print(f'threshold MES {a.thr}')
# ---- injection
inj = by_star('inj')
print(f'\n== injection recovery, {len(inj)} stars with all four configs (injected P 40-400 d, duration 18-36 h)')
dur = np.array([fl(v['A']['dur_inj']) for v in inj.values()])
bins = [(18, 24), (24, 30), (30, 36.01), (18, 36.01)]
for crit, lab in (('meas', 'MES at the injected ephemeris >= thr (the search statistic, not blind)'),
                  ('matched', 'blind: best detection in the +-2 % window matches the injected P/epoch and MES >= thr')):
    print(f'-- {lab}')
    print('duration bin   n   ' + '   '.join(f'{c:>16s}' for c in CF))
    for lo, hi in bins:
        sel = [v for v, dd in zip(inj.values(), dur) if lo <= dd < hi]
        out = []
        for c in CF:
            if crit == 'meas':
                k = sum(fl(v[c]['meas']) >= a.thr for v in sel)
            else:
                k = sum(v[c]['matched'] == '1' and fl(v[c]['mes']) >= a.thr for v in sel)
            lo_, hi_ = wilson(k, len(sel))
            out.append(f'{k:3d} {100 * k / max(len(sel), 1):4.0f}% [{100 * lo_:2.0f}-{100 * hi_:2.0f}]')
        print(f'{lo:4.0f}-{min(hi, 36):2.0f} h  {len(sel):4d}  ' + '   '.join(out))
    for c in CF[1:]:
        if crit == 'meas':
            ra = [fl(v['A']['meas']) >= a.thr for v in inj.values()]; rc = [fl(v[c]['meas']) >= a.thr for v in inj.values()]
        else:
            ra = [v['A']['matched'] == '1' and fl(v['A']['mes']) >= a.thr for v in inj.values()]
            rc = [v[c]['matched'] == '1' and fl(v[c]['mes']) >= a.thr for v in inj.values()]
        b = sum(x and not y for x, y in zip(rc, ra)); cc = sum(y and not x for x, y in zip(rc, ra))
        print(f'   {c} vs A: gained {b}, lost {cc} (exact sign test p = {mcnemar(b, cc):.3g})')
ratio = {c: np.array([fl(v[c]['exp']) / fl(v['A']['exp']) for v in inj.values()]) for c in CF[1:]}
print('-- noiseless MES of the injected signal through the whitener (exp), median ratio to A: ' +
      ', '.join(f'{c} {np.nanmedian(ratio[c]):.2f}' for c in CF[1:]))
# ---- false alarms
fa = by_star('fa')
print(f'\n== flipped-control false alarms, {len(fa)} stars with all four configs (P >= 50 d)')
mes = {c: np.array([fl(v[c]['mes']) for v in fa.values()]) for c in CF}
dd = {c: np.array([fl(v[c]['dur']) for v in fa.values()]) for c in CF}
print('cfg   n>=7.1  n>=6.5  n>=6.0  median top MES   n>=7.1 with dur>15 h')
for c in CF:
    m = mes[c]
    print(f'{c}   {np.sum(m >= a.thr):6d}  {np.sum(m >= 6.5):6d}  {np.sum(m >= 6.0):6d}   {np.nanmedian(m):10.2f}   {np.sum((m >= a.thr) & (dd[c] > 15)):6d}')
for c in CF[1:]:
    ma, mc = mes['A'] >= a.thr, mes[c] >= a.thr
    b = int(np.sum(mc & ~ma)); cc = int(np.sum(ma & ~mc))
    print(f'   {c} vs A at {a.thr}: {b} new false alarms, {cc} removed (sign test p = {mcnemar(b, cc):.3g}); '
          f'top MES up by >0.5 on {int(np.sum(mes[c] - mes["A"] > 0.5))} stars, down by >0.5 on {int(np.sum(mes["A"] - mes[c] > 0.5))}')
# ---- known KOIs
kn = by_star('known')
print(f'\n== published KOIs with 15-40 h durations (CONFIRMED/CANDIDATE, P 20-800 d), {len(kn)} with all four configs')
if kn:
    print('cfg   recovered (blind in +-2 % window, MES >= thr)   median MES of recovered   median MES (all matched)')
    for c in CF:
        rec = [fl(v[c]['mes']) for v in kn.values() if v[c]['matched'] == '1' and fl(v[c]['mes']) >= a.thr]
        mm = [fl(v[c]['mes']) for v in kn.values() if v[c]['matched'] == '1']
        print(f'{c}   {len(rec):3d}/{len(kn)} ({100 * len(rec) / len(kn):.0f}%)    {np.median(rec) if rec else np.nan:6.2f}    {np.median(mm) if mm else np.nan:6.2f}')
    for c in CF[1:]:
        ra = [v['A']['matched'] == '1' and fl(v['A']['mes']) >= a.thr for v in kn.values()]
        rc = [v[c]['matched'] == '1' and fl(v[c]['mes']) >= a.thr for v in kn.values()]
        b = sum(x and not y for x, y in zip(rc, ra)); cc = sum(y and not x for x, y in zip(rc, ra))
        print(f'   {c} vs A: gained {b}, lost {cc} (sign test p = {mcnemar(b, cc):.3g})')
wall = {c: np.nanmedian([fl(r['wall_s']) for r in rows if r['kind'] == 'fa' and r['cfg'] == c]) for c in CF}
print('\nmedian wall s per flipped full-range search (shared runner): ' + ', '.join(f'{c} {w:.0f}' for c, w in wall.items()))
