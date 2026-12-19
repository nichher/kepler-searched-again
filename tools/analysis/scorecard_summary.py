#!/usr/bin/env python3
"""Vetter scorecard summary: one table per version, with explicit denominators (review of the scorecard, point 9).

Usage: scorecard_summary.py --inj 'out/inj*.csv' --stars data/lists/scorecard_quiet600.txt --per-star 1
                            [--fa 'out/fa_v*/metrics.csv' --fa-expected N]
Injections: every expected (star, injection, kind, version) is counted; rows that never arrived are 'missing'.
Outcomes are mutually exclusive: pass, pass-with-warning, fail, error, setup-error, missing. On-target rows are
binned by injected SNR and crowding; off-target rows report caught (fail), flagged (pass-with-warning) and missed
(clean pass) separately, by source offset and SNR (Code Router review, B2). The inverted set is an inverted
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
def frac(k, n):
    lo, hi = wilson(k, n)
    return f'{k}/{n} = {k / n:.3f} [{lo:.3f}, {hi:.3f}]' if n else f'{k}/0'


def snr_bin(r):
    x = r.get('injected_snr')
    if x in ('', None):
        return 'unknown'
    x = float(x)
    return '0-7' if x < 7 else '7-10' if x < 10 else '10-20' if x < 20 else '20+'


def off_bin(r):
    # the vetter sees the source's offset from the out-of-transit photocentre (off_from_photocentre_arcsec; off_arcsec
    # for rows written before it existed); the fail rule is at 3 px = 11.94"
    x = float(r.get('off_from_photocentre_arcsec') or r.get('off_arcsec') or 0)
    return '<8"' if x < 8 else '8-11.94"' if x <= 11.94 else '>11.94"'


def pc_bin(r):
    x = r.get('photocentre_arcsec')
    if x in ('', None):
        return 'unknown'
    x = float(x)
    return '<3.98" (1 px)' if x < 3.98 else '1-3 px' if x <= 11.94 else '>3 px'


def crowd_bin(r):
    x = r.get('crowd_med')
    if x in ('', None):
        return 'unknown'
    x = float(x)
    return '<0.8' if x < 0.8 else '0.8-0.95' if x < 0.95 else '>=0.95'


for v in versions:
    exp = len(stars) * a.per_star
    for kind in ('on', 'off'):
        cnt = collections.Counter(r.get('outcome', 'fail') for r in rows if r['version'] == v and r['kind'] == kind)
        cnt['missing'] = exp - sum(1 for k in stars for j in range(a.per_star) if (k, str(j), kind, v) in seen)
        if kind == 'on':
            print(f'{v} on  completeness (pass + pass-with-warning / expected): '
                  f'{frac(cnt["pass"] + cnt["pass-with-warning"], exp)}; clean pass {frac(cnt["pass"], exp)}  '
                  + ' '.join(f'{o}={cnt[o]}' for o in OUT))
        else:
            # Code Router review B2: a warned blend is flagged for a difference image, not missed; report the three
            # outcomes separately (fail = caught, pass-with-warning = flagged, pass = missed)
            print(f'{v} off blends caught (fail): {frac(cnt["fail"], exp)}; flagged (pass-with-warning): '
                  f'{frac(cnt["pass-with-warning"], exp)}; missed (clean pass): {frac(cnt["pass"], exp)}  '
                  + ' '.join(f'{o}={cnt[o]}' for o in OUT))
    # stratified tables (rows with the needed column only; setup errors and missing rows are in the totals above)
    for kind, name, key, order in (('on', 'injected SNR', snr_bin, ('0-7', '7-10', '10-20', '20+')),
                                   ('on', 'crowding', crowd_bin, ('<0.8', '0.8-0.95', '>=0.95')),
                                   ('on', 'photocentre offset from the target', pc_bin, ('<3.98" (1 px)', '1-3 px', '>3 px')),
                                   ('off', 'source offset from the photocentre', off_bin, ('<8"', '8-11.94"', '>11.94"')),
                                   ('off', 'injected SNR', snr_bin, ('0-7', '7-10', '10-20', '20+'))):
        sel = [r for r in rows if r['version'] == v and r['kind'] == kind and r.get('outcome') in ('pass', 'pass-with-warning', 'fail', 'error')]
        parts = []
        for b in order:
            g = [r for r in sel if key(r) == b]
            c = collections.Counter(r['outcome'] for r in g)
            if kind == 'on':
                parts.append(f'{b}: kept {c["pass"] + c["pass-with-warning"]}/{len(g)} (clean {c["pass"]})')
            else:
                parts.append(f'{b}: caught {c["fail"]}, flagged {c["pass-with-warning"]}, missed {c["pass"]} of {len(g)}')
        print(f'{v} {kind:3s} by {name}: ' + '; '.join(parts))
    for kind in ('on', 'off'):
        w = collections.Counter(x for r in rows if r['version'] == v and r['kind'] == kind and r.get('outcome') == 'pass-with-warning'
                                for x in str(r.get('vet_warn', '')).split())
        print(f'{v} {kind:3s} warnings on pass-with-warning rows: ' + ', '.join(f'{k}={n}' for k, n in w.most_common(8)))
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
