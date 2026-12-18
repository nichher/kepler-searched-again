"""Thresholds, candidates, known-system recovery and injection recovery for the physics-based transit-train search
(cbp_phys.py; rows kind pdip / pflip in cbp_search.py events, one per star, sign and planet-period bin).

* Threshold per planet-period bin (cbp_phys.PBINS): the train S that flipped trains of control stars (published
  CBP hosts excluded) reach at FA / NBIN per star (k-th largest), never below S_FLOOR.
* A train 'matches' a published or injected transit when one of its predicted transits lies within
  max(0.3 d, duration / 2) of it. A system / injected planet is recovered when a dip train above its bin's
  threshold matches >= 2 of its transits.
Usage: cbp_physgroup.py EVENTS.csv KNOWN.txt TRANSITS.csv OUT_PREFIX [FA] [EV_INJ.csv] [all_known_signals.csv]
Writes OUT_PREFIX_thr.json, OUT_PREFIX_summary.txt (aggregate + published systems), OUT_PREFIX_cands.csv
(star-level candidate trains: keep private)."""
import csv, sys, os, json, collections
import numpy as np

PBINS = [(0, 100), (100, 300), (300, 700), (700, 1e9)]
S_FLOOR = 5.0


def parse(e):
    kv = dict(x.split('=', 1) for x in e['note'].split(';') if '=' in x)
    tr = []
    for it in kv.get('tr', '').split('|'):
        if not it:
            continue
        a, b, c, d = it.split(':')
        tr.append((float(a), float(b), int(c), float(d) if d != '' else None))
    return dict(kic=e['kic'], kind=e['kind'], bin=int(float(e['dur_h'])), S=float(e['snr']), Tp=float(e['t']),
                Pp=float(kv['Pp']), seg=int(kv.get('seg', 0)), q=float(kv['q']), tr=tr)


def trains(path):
    return [parse(e) for e in csv.DictReader(open(path)) if e['kind'] in ('pdip', 'pflip')]


def thresholds(T, known, nctl, fa):
    k = max(1, int(round(fa * nctl / len(PBINS))))
    thr = []
    for b in range(len(PBINS)):
        x = sorted((t['S'] for t in T if t['kind'] == 'pflip' and t['bin'] == b and t['kic'] not in known), reverse=True)
        thr.append(max(x[k - 1] if len(x) >= k else S_FLOOR, S_FLOOR))
    return thr, k


def matches(tr, times):
    """number of (time, dur_h) in times matched by a predicted transit of the train"""
    pt = np.array([x[0] for x in tr]) if tr else np.zeros(0)
    n = 0
    for t, dh in times:
        if pt.size and np.min(np.abs(pt - t)) <= max(0.3, dh / 48.0):
            n += 1
    return n


def recovered(rows, thr, times):
    """best (matches, S/thr) over the dip trains of one star; recovered if a train above threshold matches >= 2"""
    best = (0, 0.0, None, None)
    for t in rows:
        if t['kind'] != 'pdip':
            continue
        m = matches(t['tr'], times)
        ok = t['S'] >= thr[t['bin']] and m >= 2
        key = (ok, m if ok else 0, t['S'] / thr[t['bin']])
        if best[2] is None or key > best[2]:
            best = (m, t['S'] / thr[t['bin']], key, t)
    return best


def main(argv):
    ev_f, known_f, tr_f, outp = argv[1:5]
    fa = float(argv[5]) if len(argv) > 5 else 0.02
    inj_f = argv[6] if len(argv) > 6 and argv[6] != '-' else None
    ks_f = argv[7] if len(argv) > 7 else None
    known = {l.split()[0]: l.split()[1] for l in open(known_f) if l.strip() and not l.startswith('#')}
    T = trains(ev_f)
    st = ev_f.replace('.csv', '_status.txt')
    nctl = sum(1 for l in open(st) if ' ok ' in l + ' ' and l.split()[0] not in known) if os.path.exists(st) else \
        len({t['kic'] for t in T if t['kic'] not in known})
    thr, k = thresholds(T, known, nctl, fa)
    json.dump(dict(pbins=PBINS, thr=thr, fa=fa, nctl=nctl, k_per_bin=k), open(f'{outp}_thr.json', 'w'))
    L = [f'physics transit-train search: control stars {nctl}; FA {fa}/star -> k={k} per period bin',
         'thresholds by planet period: ' + ', '.join(f'{lo:g}-{hi:g} d: S {t:.2f}' for (lo, hi), t in zip(PBINS, thr))]
    for b in range(len(PBINS)):
        d = sorted([t['S'] for t in T if t['kind'] == 'pdip' and t['bin'] == b and t['kic'] not in known], reverse=True)
        f = sorted([t['S'] for t in T if t['kind'] == 'pflip' and t['bin'] == b and t['kic'] not in known], reverse=True)
        L.append(f'bin {PBINS[b]}: dip trains >= thr {sum(1 for x in d if x >= thr[b])}, flipped {sum(1 for x in f if x >= thr[b])}; '
                 + '; '.join(f'S>={x}: {sum(1 for v in d if v >= x)}/{sum(1 for v in f if v >= x)}' for x in (6, 7, 8, 10, 15)))
    # known KOI / TCE / EB ephemerides: flag trains whose strongest transits sit on them
    KS = collections.defaultdict(list)
    if ks_f and os.path.exists(ks_f):
        for r in csv.DictReader(open(ks_f)):
            try:
                P, ep, du = float(r['period_d']), float(r['epoch_bkjd']), float(r['duration_h'] or 0)
            except ValueError:
                continue
            if P > 0:
                KS[r['kic']].append((P, ep, max(du / 24.0, 0.3)))

    def at_known(kic, t):
        for P, ep, hw in KS.get(kic, ()):
            x = (t - ep) / P
            if abs(x - round(x)) * P <= hw:
                return True
        return False
    cands = []
    for t in T:
        if t['kind'] == 'pdip' and t['kic'] not in known and t['S'] >= thr[t['bin']]:
            strong = [x for x in t['tr'] if x[3] is not None and x[3] >= 3]
            cands.append(dict(kic=t['kic'], pbin=t['bin'], S=t['S'], thr=round(thr[t['bin']], 2), Pp=t['Pp'], seg=t['seg'],
                              q=t['q'], n_pred=len(t['tr']), n_data=sum(1 for x in t['tr'] if x[3] is not None),
                              n_z3=len(strong), n_known_eph=sum(1 for x in strong if at_known(t['kic'], x[0])),
                              max_z=max((x[3] for x in t['tr'] if x[3] is not None), default=0),
                              transits=' '.join(f'{x[0]}:{x[2]}:{x[3]}' for x in t['tr'] if x[3] is not None)))
    cands.sort(key=lambda c: -c['S'] / c['thr'])
    with open(f'{outp}_cands.csv', 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(cands[0].keys()) if cands else ['kic'])
        w.writeheader(); w.writerows(cands)
    L.append(f'candidate dip trains above threshold (non-known stars): {len(cands)} on {len({c["kic"] for c in cands})} stars; '
             f'single-transit-dominated (max z >= 0.7 S): {sum(1 for c in cands if c["max_z"] >= 0.7 * c["S"])}')
    # published systems
    pub = collections.defaultdict(list)
    for r in csv.DictReader(l for l in open(tr_f) if not l.startswith('#')):
        pub[r['kic']].append((float(r['t_bkjd']), float(r['dur_h'])))
    byk = collections.defaultdict(list)
    for t in T:
        byk[t['kic']].append(t)
    L.append('published systems (train matched to published transit times; recovered = S >= bin threshold and >= 2 matched):')
    for kic, name in known.items():
        if kic not in byk:
            L.append(f'  {name:12s} not searched'); continue
        if not pub.get(kic):
            b = max((t for t in byk[kic] if t['kind'] == 'pdip'), key=lambda t: t['S'] / thr[t['bin']], default=None)
            L.append(f'  {name:12s} no published times; best train S={b["S"]:.2f} (thr {thr[b["bin"]]:.2f}) Pp={b["Pp"]}' if b else f'  {name:12s} -')
            continue
        m, ratio, key, t = recovered(byk[kic], thr, pub[kic])
        if t is None:
            L.append(f'  {name:12s} missed    no dip train'); continue
        L.append(f'  {name:12s} {"RECOVERED" if key[0] else "missed":9s} best train S={t["S"]:.2f} (bin {t["bin"]} thr {thr[t["bin"]]:.2f}) '
                 f'Pp={t["Pp"]} seg={t["seg"]} matched {m}/{len(pub[kic])} published')
    if inj_f:
        TI = collections.defaultdict(list)
        truth = collections.defaultdict(list)
        dep0 = {}
        for e in csv.DictReader(open(inj_f)):
            if e['kind'] == 'pdip':
                TI[e['kic']].append(parse(e))
            elif e['kind'] == 'inj' and e['cover'] in ('0', '0.0'):
                truth[e['kic']].append((float(e['t']), float(e['dur_h'])))
                dep0[e['kic']] = float(dict(x.split('=') for x in e['note'].split(';'))['dep0'])
        R = collections.defaultdict(lambda: [0, 0])
        for kic, tt in truth.items():
            if len(tt) < 2 or kic in known:
                continue
            d = dep0[kic]
            b = 'lt500' if d < 500 else '500-1000' if d < 1000 else '1000-2000' if d < 2000 else 'ge2000'
            ok = recovered(TI.get(kic, []), thr, tt)[2]
            R[b][0] += int(bool(ok and ok[0])); R[b][1] += 1
        for b in ('lt500', '500-1000', '1000-2000', 'ge2000'):
            L.append(f'injection (physical CBP timing) primary depth {b:9s}: trains recovered {R[b][0]}/{R[b][1]} '
                     f'({R[b][0] / max(R[b][1], 1):.2f})')
    open(f'{outp}_summary.txt', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main(sys.argv)
