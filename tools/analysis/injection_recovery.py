#!/usr/bin/env python3
"""Injection-recovery tally for kr_search runs with KR_INJECT / KR_INJECT_RANDOM (stretch goal 4).

Each star file has "inj <kic> <P> <t0_mjd> <depth_ppm> <dur_h>" lines and the search's "tce" lines
("tce kic pass dur mes P epoch nev sesmax mes_wo det ..."). An injection is recovered when any detected
TCE (det 1, any pass) has a period within --ptol (fractional) of P, P/2, 2P, P/3 or 3P and an epoch
within half a duration (or 0.1 d) of an injected transit time.
Prints recovery by period and depth bin and writes PREFIX_rows.csv.
KR_INJ_MES runs (sixth inj field = the target MES that export_tps.py placed the depth for) with kr_search's
"injmes" lines (KR_INJ_FILE, scripts/search_star.sh): every injection, recovered or not, gets exp_mes (the
injected signal through the star's own whitening and de-emphasis: the completeness label) and meas_mes (the
MES at the injected ephemeris); completeness is tabled by exp_mes, and by meas_mes and target MES for
comparison. Rows without an injmes line (older runs) have only the target MES, an estimate whose scale
against the search is printed when both exist.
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
            im = {}
            for l in L:   # injmes kic j P t0 dur exp E exp_dur d meas M meas_dur d
                if l.startswith('injmes '):
                    p = l.split()
                    if len(p) >= 14 and p[6] == 'exp' and p[10] == 'meas':
                        im[int(p[2])] = (float(p[7]), float(p[11]))
            tces = []
            for l in L:
                if l.startswith('tce '):
                    p = l.split()
                    if len(p) > 11 and p[11] == '1':
                        tces.append((float(p[5]), float(p[6]), float(p[4]), float(p[3])))
            for j, p in enumerate(inj):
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
                                 target_mes=float(p[6]) if len(p) > 6 else '',
                                 exp_mes=im[j][0] if j in im and math.isfinite(im[j][0]) else '',
                                 meas_mes=im[j][1] if j in im and math.isfinite(im[j][1]) else '',
                                 recovered=int(bool(hit)),
                                 det_P=hit[0] if hit else '', det_mes=hit[1] if hit else '',
                                 alias=hit[2] if hit else '', det_dur=hit[3] if hit else '',
                                 n_tce=len(tces)))
    if not rows:
        print('no injections found'); return 1
    with open(a.out + '_rows.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    def tab(key, edges, label, sel=None):
        b = defaultdict(lambda: [0, 0])
        for r in (rows if sel is None else sel):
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
    mes_edges = [0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0, 100]
    with_exp = [r for r in rows if r['exp_mes'] != '']
    if with_exp:   # injmes lines: completeness against what the search's own statistic gives the signal
        if len(with_exp) < len(rows):
            print(f'{len(rows) - len(with_exp)} injections have no injmes line (no signal file or older run): '
                  'left out of the exp/meas tables')
        tab('exp_mes', mes_edges, 'by expected MES (whitened, label)', with_exp)
        tab('meas_mes', mes_edges, 'by MES measured at the injected ephemeris',
            [r for r in with_exp if r['meas_mes'] != ''])
        both = [r for r in with_exp if r['target_mes'] != '' and r['target_mes'] > 0]
        if both:
            rat = sorted(r['exp_mes'] / r['target_mes'] for r in both)
            q = lambda f: rat[min(len(rat) - 1, int(f * len(rat)))]  # noqa: E731
            print(f'exp/target MES: median {q(0.5):.3f} (10-90%: {q(0.1):.3f}-{q(0.9):.3f}, n {len(rat)})')
        mm = sorted(r['meas_mes'] / r['exp_mes'] for r in with_exp if r['meas_mes'] != '' and r['exp_mes'] > 0)
        if mm:
            print(f'meas/exp MES: median {mm[len(mm) // 2]:.3f} (n {len(mm)})')
    if all(r['target_mes'] != '' for r in rows):   # KR_INJ_MES runs: the placement target (an estimate)
        tab('target_mes', mes_edges, 'by target MES (export estimate)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
