#!/usr/bin/env python3
"""Big-run go/stop: real vs flipped / scrambled vetted passes (docs/bigrun_plan.md).

Reads POST/<pass>/vet/metrics.csv (vet_periodic.py rows, 'pass' column) and POST/<pass>/cands.csv (pilot_summary.py;
MES per kic+period) for pass in normal, flip, scramble, drops detections vetoed by POST/glitch_veto.csv, and counts
vetted passes per period bin (0.5-3, 3-10, 10-30 d) and MES bin (7.1-8, 8-10, 10-15, >= 15).
The noise expectation in a bin is the larger of the flip and scramble counts (each pass searches the same sources),
floored at 0.5. p = P(N >= real | Poisson(noise)). Optional --injmes: injection completeness (fraction of injections
with expected MES >= 7.1 that the search measured at >= 7.1), from p_inject injmes lines.
Gate for the full run (B03): GO only if some period bin has p < 1e-3 / 3 (Bonferroni over the 3 bins) (real passes clearly above the controls) AND the
measured completeness at expected MES 8-12 is >= 0.5; otherwise STOP (the background search adds nothing that the
controls do not), as in the stage-1/2 stop rule of docs/background_stars.md.
Usage: gostop.py POST [--injmes FILE]"""
import argparse, csv, math, os
from collections import Counter

PB = [(0.5, 3), (3, 10), (10, 30)]
MB = [(7.1, 8), (8, 10), (10, 15), (15, 1e9)]


def pois_sf(n, mu):
    """P(N >= n) for N ~ Poisson(mu), summed in log space (no overflow for large n or mu)."""
    if n <= 0:
        return 1.0
    k0 = n
    lt = -mu + k0 * math.log(mu) - math.lgamma(k0 + 1)   # log P(N = n)
    tot, k = 0.0, k0
    while True:
        t = math.exp(lt)
        tot += t
        if k > mu and t < 1e-17 * max(tot, 1e-300):
            break
        k += 1
        lt += math.log(mu) - math.log(k)
        if k > k0 + 100000:
            break
    return min(1.0, tot)


def load(post, ps, veto):
    m = os.path.join(post, ps, 'vet', 'metrics.csv'); c = os.path.join(post, ps, 'cands.csv')
    if not (os.path.exists(m) and os.path.exists(c)):
        return None
    ff = os.path.join(post, ps, 'fetch_failed.txt')   # candidates that could not be vetted: the count would be low
    if os.path.exists(ff) and open(ff).read().split():
        print(f'{ps}: {len(open(ff).read().split())} sources not vetted (fetch_failed.txt): pass incomplete')
        return None
    mes = {(r['kic'], round(float(r['period_d']), 4)): float(r['mes']) for r in csv.DictReader(open(c))}
    out = []
    for r in csv.DictReader(open(m)):
        if str(r.get('pass')) != '1':
            continue
        P = float(r['period_d']); k = (r['kic'], round(P, 4))
        if (ps, k) in veto:
            continue
        out.append((P, mes.get(k, float('nan'))))
    return out


def binof(x, bins):
    for i, (lo, hi) in enumerate(bins):
        if lo <= x < hi:
            return i
    return None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('post'); ap.add_argument('--injmes')
    a = ap.parse_args()
    veto = set()
    gv = os.path.join(a.post, 'glitch_veto.csv')
    if os.path.exists(gv):
        for r in csv.DictReader(open(gv)):
            if r.get('glitch_veto') == '1':
                veto.add((r['pass_'], (str(r['pid']), round(float(r['period_d']), 4))))
    res = {ps: load(a.post, ps, veto) for ps in ('normal', 'flip', 'scramble')}
    print('vetted passes after the shared-glitch veto:', {k: (len(v) if v is not None else 'missing') for k, v in res.items()})
    if any(v is None for v in res.values()):
        print('VERDICT: INCOMPLETE (every pass must be fully vetted: normal, flip, scramble)'); return
    cnt = {ps: Counter() for ps in res}
    for ps, rows in res.items():
        for P, m in rows or []:
            bp, bm = binof(P, PB), binof(m, MB) if math.isfinite(m) else None
            if bp is not None:
                cnt[ps][('P', bp)] += 1
                if bm is not None:
                    cnt[ps][('PM', bp, bm)] += 1
    best = 1.0
    print('period bin      real  flip  scr   noise  p')
    for i, (lo, hi) in enumerate(PB):
        r, f, s = cnt['normal'][('P', i)], cnt['flip'][('P', i)], cnt['scramble'][('P', i)]
        mu = max(f, s, 0.5); p = pois_sf(r, mu); best = min(best, p)
        print(f'{lo:5.1f}-{hi:<5.1f}     {r:5d} {f:5d} {s:5d}  {mu:5.1f}  {p:.2e}')
        for j, (ml, mh) in enumerate(MB):
            rr, ff, ss = (cnt[ps][('PM', i, j)] for ps in ('normal', 'flip', 'scramble'))
            if rr or ff or ss:
                print(f'   MES {ml:g}-{mh if mh < 1e8 else "inf"}: real {rr} flip {ff} scramble {ss}')
    comp = None
    if a.injmes and os.path.exists(a.injmes):
        n = k = 0
        for line in open(a.injmes):
            x = line.split()   # injmes kic j P t0 dur_h exp E exp_dur d meas M meas_dur d
            try:
                E, M = float(x[x.index('exp') + 1]), float(x[x.index('meas') + 1])
            except (ValueError, IndexError):
                continue
            if 8 <= E < 12:
                n += 1; k += M >= 7.1
        comp = k / n if n else None
        print(f'injection completeness at expected MES 8-12: {k}/{n}' + (f' = {comp:.2f}' if n else ''))
    alpha = 1e-3 / len(PB)   # Bonferroni over the period bins
    go = best < alpha and comp is not None and comp >= 0.5   # no injection pass: no GO
    print(f'VERDICT: {"GO" if go else "STOP"} (best period-bin p = {best:.2e}'
          + (f', completeness {comp:.2f}' if comp is not None else ', completeness not measured') + ')')


if __name__ == '__main__':
    main()
