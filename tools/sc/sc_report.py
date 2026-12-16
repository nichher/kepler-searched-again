#!/usr/bin/env python3
"""Short-cadence stage report: GPU time per star and block, detections (tce lines with det 1), and a
cross-match of every detection against known signals (data/known/all_known_signals.csv: KOIs, TCEs, EBs;
plus data/usp_known.csv) at the same period or a simple alias (1/3, 1/2, 2, 3 x), and the epoch.

Usage: sc_report.py RESULTS_DIR [--known data/known/all_known_signals.csv] [--usp data/usp_known.csv]
       [--out detections.csv]
RESULTS_DIR holds star files KIC.txt (scripts/sc_star.sh) anywhere below it (also inside .tgz batches).
"""
import argparse, csv, glob, io, os, re, sys, tarfile
from collections import defaultdict

BKJD2MJD = 2454833.0 - 2400000.5
# 1/n: the search stops at a few days, so a longer planet shows up folded at P/n
ALIASES = (1, 0.5, 2, 1 / 3, 3) + tuple(1 / n for n in range(4, 41))


def star_texts(root):
    for p in glob.glob(os.path.join(root, '**', '*.txt'), recursive=True):
        if re.fullmatch(r'\d+\.txt', os.path.basename(p)):
            yield open(p).read()
    for p in glob.glob(os.path.join(root, '**', '*.tgz'), recursive=True):
        with tarfile.open(p) as t:
            for m in t.getmembers():
                if re.fullmatch(r'stars/\d+\.txt', m.name):
                    yield t.extractfile(m).read().decode()


def parse(txt):
    st = {'blocks': [], 'tces': [], 'status': None}
    blk = None
    for line in txt.splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == 'status':
            st['kic'] = int(w[1]); st['status'] = ' '.join(w[2:])
        elif w[0] == 'block':
            blk = {'name': w[1], 'months': int(w[2]), 'ncad': int(w[3]), 'span': float(w[4]), 'quarters': w[6] if len(w) > 6 else ''}
            st['blocks'].append(blk)
        elif w[0] == 'star' and blk is not None:
            kv = dict(zip(w[3::2], w[4::2]))
            blk['ok'] = w[2] == 'ok'; blk['fold_s'] = float(kv.get('fold_s', 'nan')); blk['whiten_s'] = float(kv.get('whiten_s', 'nan'))
        elif w[0] == 'tce' and blk is not None:
            kv = dict(zip(w[10::2], w[11::2]))
            st['tces'].append(dict(kic=int(w[1]), block=blk['name'], quarters=blk['quarters'], months=blk['months'],
                                   npass=int(w[2]), dur_h=float(w[3]), mes=float(w[4]), period=float(w[5]),
                                   epoch_bkjd=float(w[6]) - BKJD2MJD, ntr=int(w[7]), det=int(kv.get('det', 0))))
    return st


def load_known(paths):
    k = defaultdict(list)
    for p in paths:
        if not p or not os.path.exists(p):
            continue
        for r in csv.DictReader(open(p)):
            try:
                P = float(r.get('period_d') or 'nan'); e = float(r.get('epoch_bkjd') or 'nan')
            except ValueError:
                continue
            if P > 0:
                lab = r.get('label') or r.get('koi') or r.get('kepler_name') or os.path.basename(p)
                k[int(r['kic'])].append((P, e, lab, r.get('disposition', ''), r.get('source', os.path.basename(p))))
    return k


def match(t, known, tol=2e-3):
    best = None
    for P, e, lab, disp, src in known.get(t['kic'], []):
        for a in ALIASES:
            if abs(t['period'] / (P * a) - 1) < tol:
                # epoch check (only for the true period or its integer multiples)
                ph = ''
                if e == e and a >= 1:
                    d = ((t['epoch_bkjd'] - e) / P) % 1
                    d = min(d, 1 - d) * P * 24
                    ph = f'{d:.2f}h'
                cand = (a != 1, f'{lab} {disp} x{a:.3g} {ph}'.strip())
                if best is None or cand < best:
                    best = cand
    return best[1] if best else ''


def other_star_index(known):
    """(period, kic, label, epoch) for every known signal, sorted by period, for the leak check."""
    return sorted((P, kic, lab, e) for kic, rows in known.items() for P, e, lab, d, src in rows)


def leak(t, idx, tol=3e-5):
    """Another star's known signal at the same period (or x2, x1/2) and the same epoch: light from a neighbour.
    Kepler periods of a few days are known to ~1e-5, so a looser match finds chance coincidences among 80k signals."""
    import bisect
    out = []
    for a in (1, 2, 0.5):
        P = t['period'] * a
        i = bisect.bisect_left(idx, (P * (1 - tol),))
        while i < len(idx) and idx[i][0] <= P * (1 + tol):
            Pk, kic, lab, e = idx[i]
            if kic != t['kic'] and e == e and not any(f'KIC {kic} ' in o for o in out):
                d = ((t['epoch_bkjd'] - e) / min(Pk, t['period'])) % 1
                d = min(d, 1 - d) * min(Pk, t['period']) * 24
                if d < max(1.0, t['dur_h']):
                    out.append(f'{lab} KIC {kic} x{a:g} {d:.1f}h')
            i += 1
    return '; '.join(out[:3])


def shared(rows, tol=1e-4):
    """Unexplained detections at the same period on other stars of this stage (shared systematics or one source)."""
    rows = sorted(rows, key=lambda t: t['period'])
    for i, t in enumerate(rows):
        n = set()
        for j in range(i - 1, -1, -1):
            if rows[j]['period'] < t['period'] * (1 - tol): break
            n.add(rows[j]['kic'])
        for j in range(i + 1, len(rows)):
            if rows[j]['period'] > t['period'] * (1 + tol): break
            n.add(rows[j]['kic'])
        n.discard(t['kic'])
        t['shared'] = ' '.join(str(k) for k in sorted(n)[:5]) + (f' (+{len(n) - 5})' if len(n) > 5 else '')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root')
    ap.add_argument('--known', default='data/known/all_known_signals.csv')
    ap.add_argument('--usp', default='data/usp_known.csv')
    ap.add_argument('--out', default='')
    a = ap.parse_args()
    known = load_known([a.known, a.usp])
    stars = [parse(t) for t in star_texts(a.root)]
    stars = {s['kic']: s for s in stars if 'kic' in s}
    nok = sum(1 for s in stars.values() if s['status'] and s['status'].startswith('ok'))
    fold = sum(b.get('fold_s', 0) for s in stars.values() for b in s['blocks'] if b.get('fold_s') == b.get('fold_s'))
    months = sum(b['months'] for s in stars.values() for b in s['blocks'])
    print(f'stars {len(stars)} ok {nok}; blocks {sum(len(s["blocks"]) for s in stars.values())}; months {months}; GPU fold {fold:.0f} s')
    print('per star: kic status blocks months span_d fold_s')
    for k, s in sorted(stars.items()):
        print(f'  {k} {s["status"].split("|")[0].strip() if s["status"] else "?"} {len(s["blocks"])} '
              f'{sum(b["months"] for b in s["blocks"])} {sum(b["span"] for b in s["blocks"]):.0f} '
              f'{sum(b.get("fold_s", 0) for b in s["blocks"]):.1f}')
    rows, idx = [], other_star_index(known)
    for s in stars.values():
        for t in s['tces']:
            if t['det']:
                t['match'] = match(t, known)
                t['leak'] = '' if t['match'] else leak(t, idx)
                rows.append(t)
    shared([t for t in rows if not t['match']])
    rows.sort(key=lambda t: (t['kic'], t['period']))
    print(f'detections (det 1): {len(rows)}; matched to a known signal: {sum(1 for t in rows if t["match"])}')
    for t in rows:
        print(f'  {t["kic"]} {t["block"]} q{t["quarters"]} P {t["period"]:.6f} d dur {t["dur_h"]} h MES {t["mes"]:.1f} '
              f'n {t["ntr"]} | {t["match"] or ("same period and epoch as " + t["leak"] if t["leak"] else "NEW")}'
              + (f' | also on {t["shared"]}' if t.get('shared') else ''))
    if a.out:
        with open(a.out, 'w', newline='') as f:
            w = csv.DictWriter(f, extrasaction='ignore', fieldnames=['kic', 'block', 'quarters', 'months', 'npass', 'dur_h', 'mes', 'period', 'epoch_bkjd', 'ntr', 'det', 'match', 'leak', 'shared'])
            w.writeheader(); w.writerows(rows)
    # known short-period signals on searched stars that no detection matched (recovery check)
    miss, seen = [], set()
    for k, s in stars.items():
        for P, e, lab, disp, src in sorted(known.get(k, []), key=lambda r: not str(r[2]).startswith('K')):
            if not (0.1 <= P <= 2) or (k, round(P, 3)) in seen:
                continue
            seen.add((k, round(P, 3)))
            if not any(abs(t['period'] / P - 1) < 2e-3 for t in s['tces'] if t['det']):
                near = [t['mes'] for t in s['tces'] if abs(t['period'] / P - 1) < 2e-3]
                miss.append(f'{k} {lab} {disp} P {P:.5f} ' + (f'(below threshold, best MES {max(near):.1f})' if near else '(no tce at this period)'))
    print(f'known signals with 0.1 <= P <= 2 d not detected at their period: {len(miss)}')
    for m in miss:
        print('  ' + m)


if __name__ == '__main__':
    sys.exit(main())
