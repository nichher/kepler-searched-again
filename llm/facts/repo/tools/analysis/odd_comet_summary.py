#!/usr/bin/env python3
"""Summarize the full comet (lopsided-dip) search made by odd_batch.py / odd-hosted.yml.

Reads events.csv(.gz) and status.txt, compares real light curves with flipped ones (the false-alarm control),
splits stars with a known planet or eclipsing binary from the rest, and marks events that fall on a known
transit or eclipse. Writes a short text summary and a candidate list.

  python3 tools/analysis/odd_comet_summary.py --events merged/comet01/events.csv.gz \
      --status merged/comet01/status.txt --known data/known/all_known_signals.csv --out data/odd_full/comet01
"""
import argparse, collections, csv, gzip, os

import numpy as np


def opener(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def load_known(path):
    k = collections.defaultdict(list)
    with open(path) as f:
        for r in csv.DictReader(f):
            try:
                kic = int(r['kic'])
            except ValueError:
                continue
            try:
                P = float(r['period_d']); t0 = float(r['epoch_bkjd']); d = float(r['duration_h'] or 0) / 24
            except (ValueError, TypeError):
                P = t0 = None; d = 0
            k[kic].append((r['source'], r['label'], P, t0, d))
    return k


def on_known(t, sigs):
    for src, lab, P, t0, d in sigs:
        if not P or P <= 0 or t0 is None:
            continue
        # half the listed duration plus 0.1 d for ephemeris drift and the comet tail's offset
        w = max(d / 2, 0.05) + 0.1
        ph = ((t - t0) / P + 0.5) % 1 - 0.5
        if abs(ph * P) < w:
            return lab
        if src.startswith('EB'):  # eclipsing binary: also the secondary eclipse near phase 0.5
            ph2 = ((t - t0) / P) % 1 - 0.5
            if abs(ph2 * P) < w:
                return lab + ' (2nd)'
    return ''


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--events', required=True); ap.add_argument('--status', required=True)
    ap.add_argument('--known', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--asym-frac', type=float, default=0.5)
    ap.add_argument('--bin', type=float, default=0.5, help='days per time bin for the shared-time cut')
    ap.add_argument('--clust', type=float, default=3.0, help='a bin is bad if its count > clust*median+3')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    known = load_known(a.known)
    st = collections.Counter(); ok = set()
    with opener(a.status) as f:
        for line in f:
            p = line.split()
            if len(p) >= 2:
                st[p[1].split(':')[0]] += 1
                if p[1] == 'ok':
                    ok.add(int(p[0]))
    # best lopsided event per star and flip
    best = {}
    allev = []
    with opener(a.events) as f:
        for r in csv.DictReader(f):
            kic = int(r['kic']); flip = int(r['flip'])
            ses = float(r['ses']); asym = float(r['asym']); t = float(r['t_bkjd'])
            lop = asym >= a.asym_frac * ses
            allev.append((kic, flip, t, ses, asym, float(r['tau_d']), lop))
            if lop and ses > best.get((kic, flip), (0,))[0]:
                best[(kic, flip)] = (ses, t, asym, float(r['tau_d']))
    # Events that many stars share at the same time are spacecraft effects, not comets: count the light
    # curves (star and flip; real and flipped pooled) with a lopsided SES>=10 event in each time bin, each
    # light curve once per bin, and drop every event in bins far above the median.
    pairs = {(int(np.floor(e[2] / a.bin)), e[0], e[1]) for e in allev if e[6] and e[3] >= 10}
    lb = np.array([b for b, _, _ in pairs])
    lo, hi = lb.min(), lb.max()
    cnt = np.bincount(lb - lo, minlength=int(hi - lo) + 1)
    limit = a.clust * np.median(cnt) + 3
    bad = {int(i + lo) for i in np.nonzero(cnt > limit)[0]}
    with open(os.path.join(a.out, 'bad_times.txt'), 'w') as f:
        f.write(f'# {a.bin}-day bins with more than {limit:.1f} light curves (real+flipped) having a lopsided SES>=10 event; bin start in BKJD, count\n')
        for i in sorted(bad):
            f.write(f'{i * a.bin:.1f} {cnt[i - int(lo)]}\n')
    nall = len(allev)
    allev = [e for e in allev if int(np.floor(e[2] / a.bin)) not in bad]
    best = {}
    for kic, flip, t, ses, asym, tau, lop in allev:
        if lop and ses > best.get((kic, flip), (0,))[0]:
            best[(kic, flip)] = (ses, t, asym, tau)
    lines = [f'shared-time cut: {len(bad)} bins of {a.bin} d with > {limit:.1f} events ({len(bad) * a.bin:.0f} d of '
             f'{len(cnt) * a.bin:.0f}); events kept {len(allev)} of {nall}']
    lines += [f'stars: {len(ok)} ok; status counts {dict(st)}', f'lopsided = asym >= {a.asym_frac} x SES', '']
    lines.append('stars with a lopsided dip at or above SES (real | flipped), split by known planet/EB on the star')
    lines.append('SES   all-real all-flip   noknown-real noknown-flip   known-real known-flip')
    for T in (10, 12, 15, 20, 25, 30, 40):
        c = collections.Counter()
        for (kic, flip), (ses, *_ ) in best.items():
            if ses >= T:
                c[('all', flip)] += 1
                c[('kn' if kic in known else 'nk', flip)] += 1
        lines.append(f'{T:>4} {c["all",0]:>8} {c["all",1]:>8}   {c["nk",0]:>12} {c["nk",1]:>12}   {c["kn",0]:>10} {c["kn",1]:>10}')
    # candidate list: real lopsided events, not on a known transit/eclipse
    cands = []
    for kic, flip, t, ses, asym, tau, lop in allev:
        if flip or not lop or ses < 10:
            continue
        lab = on_known(t, known.get(kic, []))
        fbest = best.get((kic, 1), (0,))[0]
        cands.append((ses, kic, t, asym, tau, lab, fbest, kic in known))
    cands.sort(reverse=True)
    with open(os.path.join(a.out, 'candidates.csv'), 'w') as f:
        w = csv.writer(f)
        w.writerow(['kic', 't_bkjd', 'ses', 'asym', 'tau_d', 'on_known_signal', 'star_has_known', 'flipped_best_lopsided_ses'])
        for ses, kic, t, asym, tau, lab, fb, hk in cands:
            w.writerow([kic, t, ses, asym, tau, lab, int(hk), fb])
    nk = [c for c in cands if not c[5]]
    lines += ['', f'real lopsided events with SES >= 10: {len(cands)}; on a known transit/eclipse: {len(cands) - len(nk)}',
              f'not on a known signal: {len(nk)} events on {len(set(c[1] for c in nk))} stars', '',
              'top 25 not on a known signal (kic, t_bkjd, SES, asym, tau, star has known signal, flipped best):']
    for ses, kic, t, asym, tau, lab, fb, hk in nk[:25]:
        lines.append(f'  {kic:>9} {t:10.3f} {ses:6.1f} {asym:6.1f} {tau:5.2f} {int(hk)} {fb:6.1f}')
    for kic in (3542116, 11084727):
        ev = sorted([e for e in allev if e[0] == kic and e[1] == 0], key=lambda e: -e[3])
        lines.append(f'check KIC {kic}: ' + ', '.join(f'{e[2]:.2f}/{e[3]:.1f}{"L" if e[6] else ""}' for e in ev[:5]))
    open(os.path.join(a.out, 'summary.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
