#!/usr/bin/env python3
"""Vetter scorecard summary: one table per version, with explicit denominators (review of the scorecard, point 9).

Usage: scorecard_summary.py --inj 'out/inj*.csv' --stars data/lists/scorecard_quiet600.txt --per-star 1
                            [--fa 'out/fa_v*/metrics.csv' --fa-expected N]
Injections: every expected (star, injection, kind, version) is counted; rows that never arrived are 'missing'.
Outcomes are mutually exclusive: pass, pass-with-warning, fail, error, setup-error, missing. On-target rows are
binned by injected SNR, so completeness is read at a known detectability. The inverted set is an inverted
false-alarm sample (a brightening turned into a dip can still be stellar), not a sterile null (point 8).
95 % intervals are Wilson intervals; rows of one star are not independent, so they are optimistic."""
import argparse, csv, glob, math, collections

ap = argparse.ArgumentParser()
ap.add_argument('--inj', required=True); ap.add_argument('--stars', required=True)
ap.add_argument('--per-star', type=int, default=1); ap.add_argument('--known', default='data/known/all_known_signals.csv')
ap.add_argument('--fa', default=''); ap.add_argument('--fa-expected', type=int, default=0)
a = ap.parse_args()


def wilson(k, n, z=1.96):
    if n == 0:
        return float('nan'), float('nan')
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


known = set()
for r in csv.DictReader(open(a.known)):
    try:
        known.add(int(r['kic']))
    except (KeyError, ValueError):
        pass
stars = [l.split()[0] for l in open(a.stars) if l.strip() and not l.startswith('#')]
stars = [str(int(k)) for k in stars if int(k) not in known]
rows = []
for f in sorted(glob.glob(a.inj)):
    rows += list(csv.DictReader(open(f)))
versions = sorted({r['version'] for r in rows})
# only expected (quiet star, injection, kind, version) keys count, once each: rows for other stars, extra injection
# indices or duplicates would otherwise enter the numerators but not the denominators (DeepSeek audit 2026-12-17)
expect = {(k, str(j)) for k in stars for j in range(a.per_star)}
uniq = {}
for r in rows:
    key = (str(int(float(r['kic']))), r.get('inj', '0'), r['kind'], r['version'])
    if key[:2] in expect:
        uniq.setdefault(key, r)
n_extra = len(rows) - len(uniq)
rows = list(uniq.values())
seen = set(uniq)
OUT = ('pass', 'pass-with-warning', 'fail', 'error', 'setup-error', 'missing')
print(f'quiet stars expected {len(stars)}, injections per star {a.per_star}, rows used {len(rows)} '
      f'({n_extra} rows outside the expected set or duplicated, ignored)')
for v in versions:
    for kind in ('on', 'off'):
        cnt = collections.Counter(r.get('outcome', 'fail') for r in rows if r['version'] == v and r['kind'] == kind)
        exp = len(stars) * a.per_star
        cnt['missing'] = exp - sum(1 for k in stars for j in range(a.per_star) if (k, str(j), kind, v) in seen)
        good = cnt['pass'] + cnt['pass-with-warning']
        lo, hi = wilson(good, exp)
        what = 'completeness (passes / expected)' if kind == 'on' else 'blends passed (should be ~0)'
        print(f'{v} {kind:3s} {what}: {good}/{exp} = {good / exp:.3f} [{lo:.3f}, {hi:.3f}]  '
              + ' '.join(f'{o}={cnt[o]}' for o in OUT))
    bins = [(0, 7), (7, 10), (10, 20), (20, 1e9)]
    line = []
    for lo_, hi_ in bins:
        sel = [r for r in rows if r['version'] == v and r['kind'] == 'on' and r.get('injected_snr') not in ('', None)
               and lo_ <= float(r['injected_snr']) < hi_]
        k = sum(r.get('outcome') in ('pass', 'pass-with-warning') for r in sel)
        line.append(f'SNR {lo_:g}-{hi_ if hi_ < 1e9 else "inf"}: {k}/{len(sel)}')
    print(f'{v} on  completeness by injected SNR (rows with a known injected SNR only; setup errors and missing '
          f'rows have none and are in the totals above): ' + '; '.join(line))
    paths = collections.Counter((r['kind'], r.get('cen_path', '')) for r in rows if r['version'] == v)
    print(f'{v} centroid decision path: ' + ', '.join(f'{k}/{p}={n}' for (k, p), n in sorted(paths.items())))
if a.fa:
    for f in sorted(glob.glob(a.fa)):
        m = list(csv.DictReader(open(f)))
        p = sum(r.get('pass') in ('1', 'True') for r in m)
        exp = a.fa_expected or len(m)
        if not 0 <= p <= exp or len(m) > exp:
            raise SystemExit(f'{f}: {len(m)} rows and {p} passes but {exp} expected: --fa-expected is per file')
        lo, hi = wilson(p, exp)
        print(f'inverted false-alarm sample {f}: {p} pass of {exp} expected ({len(m)} rows read, {exp - len(m)} missing) '
              f'= {p / exp:.4f} [{lo:.4f}, {hi:.4f}]')
