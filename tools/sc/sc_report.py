#!/usr/bin/env python3
"""Short-cadence stage report: GPU time per star and block, detections (tce lines with det 1), and a
cross-match of every detection against known signals (data/known/all_known_signals.csv: KOIs, TCEs, EBs;
plus data/usp_known.csv) at the same period or an alias (1/3, 1/2, 2, 3 x, P/n to 40).

A match counts as known (column known = 1) only when the epoch agrees too: folded at the shorter of the two
trains, the detected box overlaps the known transit (centres within half the sum of the durations, plus 0.25 h
and the drift of a 1e-5 fractional period error). An EB may match on its secondary eclipse. A period match
with a missing or different epoch is labelled "period-only" and vetted like any new detection.
The leak column (another star's known signal at the same period and epoch) is a warning only: there is no
sky-position check here. Coverage counts only blocks whose search finished; a star found in several result
files is merged (all distinct blocks and tces kept).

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
                try:
                    dk = float(r.get('duration_h') or 'nan')
                except ValueError:
                    dk = float('nan')
                k[int(r['kic'])].append((P, e, lab, r.get('disposition', ''), r.get('source', os.path.basename(p)), dk))
    return k


def fold_offset_h(t0, e, P):
    """Distance in hours from t0 to the nearest event of a period-P train through epoch e."""
    d = ((t0 - e) / P) % 1
    return min(d, 1 - d) * P * 24


def epoch_tol_h(t, e, P, dur_known=float('nan'), frac_err=1e-5):
    """Epoch tolerance: the detected box must overlap the known transit, i.e. centres closer than half the sum of
    the two durations (the detected duration twice when the known one is missing), plus 0.25 h for the
    one-minute timing grid and the drift that a fractional period error of frac_err builds up between the known
    epoch and this detection. A second-pass detection on the wing of a masked deep transit lands here."""
    dk = dur_known if dur_known == dur_known and dur_known > 0 else t['dur_h']
    drift = abs(t['epoch_bkjd'] - e) * frac_err * 24
    return 0.5 * (dk + t['dur_h']) + 0.25 + drift


def match(t, known, tol=2e-3):
    """Known signal at the same period or an alias AND the same epoch.
    Returns (label, confirmed): confirmed is False for a period-only match (known epoch missing, or the
    epoch is off); those rows are kept for vetting and only labelled."""
    best = None
    for P, e, lab, disp, src, dk in known.get(t['kic'], []):
        for a in ALIASES:
            if abs(t['period'] / (P * a) - 1) >= tol:
                continue
            if e != e:
                cand = (2, a != 1, f'period-only {lab} {disp} x{a:.3g} (no known epoch)')
            else:
                # fold at the shorter of the two trains, built from the known (more precise) period:
                # x>=1 (detection at 2P, 3P) folds at P; x<1 (P/n) folds at P/n
                Pf = P * min(a, 1)
                d = fold_offset_h(t['epoch_bkjd'], e, Pf)
                tolh = epoch_tol_h(t, e, Pf, dk)
                ok = d < tolh
                # an eclipsing binary can be caught on its secondary eclipse
                if not ok and 'EB' in f'{src} {disp} {lab}'.upper() and a >= 1:
                    d2 = fold_offset_h(t['epoch_bkjd'], e + P / 2, P)
                    if d2 < tolh:
                        ok, d = True, d2
                        lab = f'{lab} secondary'
                cand = ((0 if ok else 1), a != 1, f'{"" if ok else "period-only "}{lab} {disp} x{a:.3g} {d:.2f}h'
                        + ('' if ok else f' (epoch off, tol {tolh:.2f}h)'))
            if best is None or cand < best:
                best = cand
    if best is None:
        return '', False
    return best[2], best[0] == 0


def other_star_index(known):
    """(period, kic, label, epoch) for every known signal, sorted by period, for the leak check."""
    return sorted((P, kic, lab, e) for kic, rows in known.items() for P, e, lab, d, src, dk in rows)


def leak(t, idx, tol=3e-5):
    """Another star's known signal at the same period (or x2, x1/2) and the same epoch: possibly light from a
    neighbour. A WARNING only: there is no sky-position check (no coordinates here), and at periods of an hour or
    two the epoch test is weak, so these rows are still vetted. Epoch tolerance about half the transit duration."""
    import bisect
    out = []
    for a in (1, 2, 0.5):
        P = t['period'] * a
        i = bisect.bisect_left(idx, (P * (1 - tol),))
        while i < len(idx) and idx[i][0] <= P * (1 + tol):
            Pk, kic, lab, e = idx[i]
            if kic != t['kic'] and e == e and not any(f'KIC {kic} ' in o for o in out):
                Pf = min(Pk, t['period'])
                d = fold_offset_h(t['epoch_bkjd'], e, Pf)
                tolh = max(0.25, 0.5 * t['dur_h']) + abs(t['epoch_bkjd'] - e) * 1e-5 * 24
                # an epoch test is only informative when the window is a small part of the period
                if d < tolh and 2 * tolh / (Pf * 24) < 0.5:
                    out.append(f'{lab} KIC {kic} x{a:g} {d:.2f}h')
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


def merge_stars(parsed):
    """One record per KIC. A star can appear in several result files (a rerun, or a stage that wrote it twice);
    keep every distinct block and tce instead of letting the last file win. Prefer a block copy that finished."""
    stars = {}
    for st in parsed:
        if 'kic' not in st:
            continue
        s = stars.setdefault(st['kic'], {'kic': st['kic'], 'blocks': [], 'tces': [], 'status': None, '_b': {}, '_t': set()})
        if st['status'] and (s['status'] is None or st['status'].startswith('ok')):
            s['status'] = st['status']
        for b in st['blocks']:
            key = (b['name'], b['quarters'], b['months'])
            old = s['_b'].get(key)
            if old is None:
                s['_b'][key] = b; s['blocks'].append(b)
            elif not old.get('ok') and b.get('ok'):
                s['blocks'][s['blocks'].index(old)] = b; s['_b'][key] = b
        for t in st['tces']:
            key = (t['block'], t['quarters'], t['npass'], round(t['period'], 7), round(t['epoch_bkjd'], 4), t['dur_h'])
            if key not in s['_t']:
                s['_t'].add(key); s['tces'].append(t)
    for s in stars.values():
        del s['_b'], s['_t']
    return stars


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root')
    ap.add_argument('--known', default='data/known/all_known_signals.csv')
    ap.add_argument('--usp', default='data/usp_known.csv')
    ap.add_argument('--out', default='')
    a = ap.parse_args()
    known = load_known([a.known, a.usp])
    stars = merge_stars(parse(t) for t in star_texts(a.root))
    nok = sum(1 for s in stars.values() if s['status'] and s['status'].startswith('ok'))
    blocks = [b for s in stars.values() for b in s['blocks']]
    done = [b for b in blocks if b.get('ok')]
    failed = [b for b in blocks if b.get('ok') is False]
    fold = sum(b.get('fold_s', 0) for b in blocks if b.get('fold_s') == b.get('fold_s'))
    print(f'stars {len(stars)} ok {nok}; blocks attempted {len(blocks)}, completed {len(done)}, failed {len(failed)}, '
          f'no result {len(blocks) - len(done) - len(failed)}; months searched {sum(b["months"] for b in done)} '
          f'(attempted {sum(b["months"] for b in blocks)}); GPU fold {fold:.0f} s')
    print('per star: kic status blocks months span_d fold_s')
    for k, s in sorted(stars.items()):
        print(f'  {k} {s["status"].split("|")[0].strip() if s["status"] else "?"} {len(s["blocks"])} '
              f'{sum(b["months"] for b in s["blocks"] if b.get("ok"))} {sum(b["span"] for b in s["blocks"] if b.get("ok")):.0f} '
              f'{sum(b.get("fold_s", 0) for b in s["blocks"]):.1f}')
    rows, idx = [], other_star_index(known)
    for s in stars.values():
        for t in s['tces']:
            if t['det']:
                t['match'], t['known'] = match(t, known)
                t['known'] = int(t['known'])
                t['leak'] = '' if t['known'] else leak(t, idx)
                rows.append(t)
    shared([t for t in rows if not t['known']])
    rows.sort(key=lambda t: (t['kic'], t['period']))
    print(f'detections (det 1): {len(rows)}; matched to a known signal (period and epoch): {sum(t["known"] for t in rows)}; '
          f'period-only: {sum(1 for t in rows if t["match"] and not t["known"])}; leak warnings: {sum(1 for t in rows if t["leak"])}')
    for t in rows:
        print(f'  {t["kic"]} {t["block"]} q{t["quarters"]} P {t["period"]:.6f} d dur {t["dur_h"]} h MES {t["mes"]:.1f} '
              f'n {t["ntr"]} | {t["match"] if t["known"] else ("NEW" + (" | " + t["match"] if t["match"] else "") + (" | same period and epoch as " + t["leak"] if t["leak"] else ""))}'
              + (f' | also on {t["shared"]}' if t.get('shared') else ''))
    if a.out:
        with open(a.out, 'w', newline='') as f:
            w = csv.DictWriter(f, extrasaction='ignore', fieldnames=['kic', 'block', 'quarters', 'months', 'npass', 'dur_h', 'mes', 'period', 'epoch_bkjd', 'ntr', 'det', 'known', 'match', 'leak', 'shared'])
            w.writeheader(); w.writerows(rows)
    # known short-period signals on searched stars that no detection matched (recovery check)
    miss, seen = [], set()
    for k, s in stars.items():
        for P, e, lab, disp, src, dk in sorted(known.get(k, []), key=lambda r: not str(r[2]).startswith('K')):
            if not (0.1 <= P <= 2) or (k, round(P, 3)) in seen:
                continue
            seen.add((k, round(P, 3)))
            if not any(abs(t['period'] / P - 1) < 2e-3 and fold_offset_h(t['epoch_bkjd'], e, P) < epoch_tol_h(t, e, P, dk)
                       for t in s['tces'] if t['det'] and e == e):
                near = [t['mes'] for t in s['tces'] if abs(t['period'] / P - 1) < 2e-3]
                miss.append(f'{k} {lab} {disp} P {P:.5f} ' + (f'(below threshold, best MES {max(near):.1f})' if near else '(no tce at this period)'))
    print(f'known signals with 0.1 <= P <= 2 d not detected at their period: {len(miss)}')
    for m in miss:
        print('  ' + m)


if __name__ == '__main__':
    sys.exit(main())
