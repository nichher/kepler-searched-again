#!/usr/bin/env python3
"""Microlensing pilot: summary of microlens_batch.py results (one or more results.jsonl[.gz]).

1. Shared times: a brightening seen on many stars at once is the spacecraft, not the sky. Every event in
   every star's top list (real search) is binned by time (--shared-bin days); bins with events on
   >= --shared-min stars are flagged, and ml_like events in a flagged bin (or its neighbours) become
   'shared'. The dip-side control gets its own shared-time mask from the dip events.
2. Candidates: real ml_like events not shared, by z_norm, against the same count on the dip side
   (flipped light curves: noise plus real dips such as single transits and eclipses, so an upper bound
   on what noise alone passes), at several z_norm thresholds.
3. Injections: recovery (ml_like at the injected time, and any event there) by width and peak size.
Writes OUT/summary.md, OUT/candidates.csv, OUT/dip_passes.csv, OUT/injections.csv, OUT/shared_times.csv.
"""
import argparse, csv, glob, gzip, json, math, os, sys
from collections import Counter, defaultdict


def rows(paths):
    for p in paths:
        op = gzip.open if p.endswith('.gz') else open
        with op(p, 'rt') as f:
            for l in f:
                l = l.strip()
                if l:
                    try:
                        yield json.loads(l)
                    except ValueError:
                        pass


def shared_bins(events, binw, nmin):
    """events: (kic, t). Returns set of flagged bin indices (stars with an event in bin >= nmin)."""
    stars = defaultdict(set)
    for kic, t in events:
        stars[int(math.floor(t / binw))].add(kic)
    return {b for b, s in stars.items() if len(s) >= nmin}, stars


def is_shared(t, flagged, binw):
    b = int(math.floor(t / binw))
    return any(x in flagged for x in (b - 1, b, b + 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inputs', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--shared-bin', type=float, default=0.25)
    ap.add_argument('--shared-min', type=int, default=4)
    a = ap.parse_args()
    paths = []
    for p in a.inputs:
        paths += sorted(glob.glob(p)) if any(c in p for c in '*?') else [p]
    os.makedirs(a.out, exist_ok=True)
    data = list(rows(paths))
    status = Counter(r.get('status', '?').split(':')[0] for r in data)
    ok = [r for r in data if r.get('status') == 'ok']
    real_ev = [(r['kic'], e['t0']) for r in ok for e in r['real'].get('top', [])]
    dip_ev = [(r['kic'], e['t0']) for r in ok for e in (r.get('dip') or {}).get('top', [])]
    flag_r, stars_r = shared_bins(real_ev, a.shared_bin, a.shared_min)
    flag_d, _ = shared_bins(dip_ev, a.shared_bin, a.shared_min)
    with open(os.path.join(a.out, 'shared_times.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['t_start_mjd', 'n_stars'])
        for b in sorted(flag_r):
            w.writerow([round(b * a.shared_bin, 3), len(stars_r[b])])

    def collect(key, flagged):
        out = []
        for r in ok:
            v = r.get(key) or {}
            for e in v.get('vetted', []):
                if e['verdict'] != 'ml_like':
                    continue
                full = v if abs(v.get('t0', -1) - e['t0']) < 1e-6 else {}
                out.append(dict(kic=r['kic'], t0=round(e['t0'], 4), znorm=round(e['znorm'], 2), fwhm_d=round(e['fwhm'], 3),
                                amp=full.get('amp'), u0=full.get('u0'), sap_ratio=full.get('sap_ratio'),
                                tE_ratio=full.get('tE_ratio'), dchi2_asym=full.get('dchi2_asym'),
                                shared=is_shared(e['t0'], flagged, a.shared_bin)))
        return sorted(out, key=lambda x: -x['znorm'])
    cands = collect('real', flag_r)
    dips = collect('dip', flag_d)
    for name, lst in (('candidates.csv', cands), ('dip_passes.csv', dips)):
        with open(os.path.join(a.out, name), 'w', newline='') as f:
            keys = ['kic', 't0', 'znorm', 'fwhm_d', 'amp', 'u0', 'sap_ratio', 'tE_ratio', 'dchi2_asym', 'shared']
            w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(lst)
    # injections
    inj = [i for r in ok for i in r.get('inj', [])]
    with open(os.path.join(a.out, 'injections.csv'), 'w', newline='') as f:
        if inj:
            w = csv.DictWriter(f, fieldnames=list(inj[0].keys())); w.writeheader(); w.writerows(inj)
    fw_bins = [(0.08, 0.25, '2-6 h'), (0.25, 1.0, '6-24 h'), (1.0, 4.0, '1-4 d'), (4.0, 11.0, '4-11 d')]
    amp_bins = [(3e-5, 1e-4, '30-100 ppm'), (1e-4, 3e-4, '100-300 ppm'), (3e-4, 1e-3, '0.03-0.1%'),
                (1e-3, 3e-3, '0.1-0.3%'), (3e-3, 3.1e-2, '0.3-3%')]
    L = ['# Microlensing pilot: Kepler single brightenings', '']
    L.append(f'Stars: {len(data)} ({", ".join(f"{k} {v}" for k, v in status.most_common())}).')
    L.append(f'Shared brightening times (>= {a.shared_min} stars within {a.shared_bin} d): {len(flag_r)} bins.')
    L.append('')
    L.append('## Passes, real vs flipped light curves (unique, symmetric, in SAP, away from gaps, not shared)')
    L.append('')
    L.append('| z_norm >= | real | flipped (dip side) |')
    L.append('|---|---|---|')
    for thr in (5, 6, 7, 8, 10, 15, 25):
        nr = sum(1 for c in cands if c['znorm'] >= thr and not c['shared'])
        nd = sum(1 for c in dips if c['znorm'] >= thr and not c['shared'])
        L.append(f'| {thr} | {nr} | {nd} |')
    L.append('')
    if inj:
        L.append(f'## Injection recovery ({len(inj)} injected events; ml_like at the right time / any event there)')
        L.append('')
        L.append('| width (FWHM) | ' + ' | '.join(b[2] for b in amp_bins) + ' |')
        L.append('|---|' + '---|' * len(amp_bins))
        for flo, fhi, fl in fw_bins:
            cells = []
            for alo, ahi, _ in amp_bins:
                s = [i for i in inj if flo <= i['fwhm'] < fhi and alo <= i['amp'] < ahi]
                if s:
                    cells.append(f"{sum(i['hit_ml'] for i in s) / len(s):.0%} / {sum(i['hit_any'] for i in s) / len(s):.0%} (n={len(s)})")
                else:
                    cells.append('-')
            L.append(f'| {fl} | ' + ' | '.join(cells) + ' |')
        L.append('')
        why = Counter()
        for i in inj:
            if i['hit_any'] and not i['hit_ml']:
                for x in (i.get('reasons') or i.get('verdict', '')).split(','):
                    why[x or i.get('verdict')] += 1
        L.append('Found but not passed, by reason: ' + ', '.join(f'{k} {v}' for k, v in why.most_common()))
        L.append('')
    L.append('## Strongest real passes (not shared)')
    L.append('')
    for c in [c for c in cands if not c['shared']][:25]:
        L.append(f"- KIC {c['kic']}: t0 {c['t0']} MJD, z_norm {c['znorm']}, FWHM {c['fwhm_d']} d, size {c['amp']}")
    open(os.path.join(a.out, 'summary.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    sys.exit(main())
