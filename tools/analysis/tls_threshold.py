#!/usr/bin/env python3
"""Empirical false-alarm SDE thresholds for tls_rescore.py output, and the candidates that clear them.

Definition (the '1 false alarm per 100 stars' rule). The control stars are inverted light curves (no real transit
signal; known catalogued signals masked), run with exactly the detrend window of each class
(tls_rescore.WINDOW_CLASSES). For every control star the statistic is
    S = max over the searches that would count as a detection of the candidate of the TLS SDE,
i.e. the window search (period +-2 % around the star's own control period) and the blind search (1-100 d). A star is a
false alarm at threshold T if ANY of those searches exceeds T, i.e. S > T. T(class) is the smallest value for which
the fraction of control stars with S > T is <= FAR (default 0.01): the (floor(FAR n) + 1)-th largest S. One threshold
per window class, because a different detrend window is a different statistic. The 95 % interval is a bootstrap
over control stars.

A candidate row 'clears' when one of its real-curve searches that counts as a detection (window search, and the
blind search when its period range covers the candidate) matches the candidate (period_match and epoch_match) and has
SDE > T of the row's class. Rows are deduplicated to stars (a star with several rows clears if any row does).
P > pmax candidates have only the window search, compared with the same T (which also covers the blind search,
so it is conservative for them).

The script refuses to report anything when the controls are not complete: error rows, a control star without both
searches, a star missing or duplicated in a class, or a count different from --expect (default 1000) all exit 1.

Usage: tls_threshold.py --controls 'out/ctrl_w*.csv' --candidates 'out/cand*.csv' --controls-list data/tls_rescore/controls.csv
       [--far 0.01] [--expect 1000] [--summary-out aggregate.json] [--private-out /path/outside/repo.csv]
Only aggregates (thresholds, counts) go to --summary-out/stdout; per-candidate-star verdicts go to --private-out.
"""
import argparse, csv, glob, json, math, sys
import os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tls_rescore import WINDOW_CLASSES  # noqa: E402

SEARCHES = ('window', 'blind')


ALLOW_UNTESTABLE_WINDOW = False


class Incomplete(Exception):
    pass


def read_rows(patterns):
    rows = []
    for pat in patterns:
        for p in sorted(glob.glob(pat)):
            rows += list(csv.DictReader(open(p)))
    return rows


def counted_searches(period_d, pmin=1.0, pmax=100.0):
    """searches whose peak would count as a detection of a candidate with this period"""
    return ('window', 'blind') if pmin <= period_d <= pmax else ('window',)


def control_stats(rows, expected_kics, expect_n, expected_classes=None):
    """{window_class: {kic: S}} from control rows (inverted curves); raises Incomplete unless every class has exactly
    the expected stars, each with one error-free row for every search in SEARCHES"""
    if any(r.get('error') for r in rows):
        bad = sum(1 for r in rows if r.get('error'))
        raise Incomplete(f'{bad} control row(s) with an error')
    if len(set(expected_kics)) != expect_n:
        raise Incomplete(f'control list has {len(set(expected_kics))} stars, expected {expect_n}')
    by = {}
    for r in rows:
        if r.get('variant') != 'inv':
            raise Incomplete(f'control row with variant {r.get("variant")!r}')
        key = (float(r['detrend_window_d']), str(int(r['kic'])), r['search'])
        if key in by:
            raise Incomplete(f'duplicate control row {key}')
        if (not r.get('sde')) and ALLOW_UNTESTABLE_WINDOW and r['search'] == 'window' \
                and str(r.get('note', '')).startswith('untestable'):
            continue    # window search cannot run on this star: it cannot detect, S = blind search only
        if not r.get('sde') or not math.isfinite(float(r['sde'])):
            raise Incomplete(f'control row {key} has no finite SDE')
        by[key] = float(r['sde'])
    classes = sorted({k[0] for k in by})
    if not classes:
        raise Incomplete('no control rows')
    if expected_classes is not None and set(classes) != set(expected_classes):
        raise Incomplete(f'control window classes {classes}, expected {sorted(expected_classes)}')
    out = {}
    exp = {str(int(k)) for k in expected_kics}
    for w in classes:
        stats = {}
        for kic in exp:
            vals = []
            for s in SEARCHES:
                if (w, kic, s) not in by and s == 'window' and ALLOW_UNTESTABLE_WINDOW:
                    continue
                if (w, kic, s) not in by:
                    raise Incomplete(f'class {w}: star {kic} lacks the {s} search')
                vals.append(by[(w, kic, s)])
            stats[kic] = max(vals)
        extra = {k[1] for k in by if k[0] == w} - exp
        if extra:
            raise Incomplete(f'class {w}: {len(extra)} stars not in the control list')
        if len(stats) != expect_n:
            raise Incomplete(f'class {w}: {len(stats)} stars, expected {expect_n}')
        out[w] = stats
    return out


def threshold(values, far, n_boot=2000, seed=1):
    """(T, lo, hi): smallest T with fraction(S > T) <= far, and a 95 % bootstrap interval over stars"""
    v = np.sort(np.asarray(values, float))[::-1]
    k = int(math.floor(far * len(v) + 1e-9))
    t = float(v[k])
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        b = np.sort(rng.choice(v, len(v), replace=True))[::-1]
        boots.append(b[k])
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return t, float(lo), float(hi)


def false_alarm_fraction(values, t):
    v = np.asarray(values, float)
    return float((v > t).mean())


def candidate_verdicts(rows, thr, pmin=1.0, pmax=100.0):
    """per candidate star (deduplicated over rows): dict(kic, n_rows, clears, best_sde, best_row, window_class);
    best_* is the largest margin SDE - T over matching, counted real-curve searches"""
    if any(r.get('error') for r in rows):
        raise Incomplete(f'{sum(1 for r in rows if r.get("error"))} candidate row(s) with an error')
    inv = {}
    for r in rows:
        if r['variant'] == 'inv' and r.get('sde'):
            inv[(r['kic'], r['period_d'], r['search'])] = float(r['sde'])
    per = {}
    for r in rows:
        if r['variant'] != 'real' or not r.get('period_d'):
            continue
        P = float(r['period_d'])
        w = float(r['detrend_window_d'])
        if r['search'] not in counted_searches(P, pmin, pmax):
            continue
        t = thr[w]
        if not r.get('sde'):      # untestable row (note says why): cannot clear
            per.setdefault(r['kic'], dict(kic=r['kic'], rows=set(), clears=False, best_margin=-1e9, best_sde='',
                                          best_row='', window_class=w, matched_any=False, inv_exceeds=False,
                                          untestable=0))['untestable'] = 1
            continue
        sde = float(r['sde'])
        matched = r['period_match'] == '1' and r['epoch_match'] == '1'
        d = per.setdefault(r['kic'], dict(kic=r['kic'], rows=set(), clears=False, best_margin=-1e9, best_sde='',
                                           best_row='', window_class=w, matched_any=False, inv_exceeds=False,
                                           untestable=0))
        d['rows'].add(r['period_d'])
        if not matched:
            continue
        d['matched_any'] = True
        margin = sde - t
        if margin > d['best_margin']:
            d.update(best_margin=margin, best_sde=sde, best_row=f'{r["period_d"]}:{r["search"]}', window_class=w)
        if sde > t:
            d['clears'] = True
            if inv.get((r['kic'], r['period_d'], r['search']), -1) > t:
                d['inv_exceeds'] = True
    for d in per.values():
        d['n_rows'] = len(d.pop('rows'))
    return per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--controls', action='append', required=True)
    ap.add_argument('--candidates', action='append', default=[])
    ap.add_argument('--controls-list', required=True)
    ap.add_argument('--far', type=float, default=0.01)
    ap.add_argument('--expect', type=int, default=1000)
    ap.add_argument('--pmin', type=float, default=1.0)
    ap.add_argument('--pmax', type=float, default=100.0)
    ap.add_argument('--summary-out', default='')
    ap.add_argument('--private-out', default='')
    ap.add_argument('--allow-untestable-window', action='store_true',
                    help='control stars whose window search is untestable (empty period grid) use the blind search only')
    a = ap.parse_args()
    globals()["ALLOW_UNTESTABLE_WINDOW"] = a.allow_untestable_window
    exp = [r['kic'] for r in csv.DictReader(open(a.controls_list))]
    try:
        stats = control_stats(read_rows(a.controls), exp, a.expect, WINDOW_CLASSES)
    except Incomplete as e:
        print('INCOMPLETE controls:', e, file=sys.stderr)
        return 1
    thr, summ = {}, dict(far=a.far, n_controls=a.expect, classes={})
    for w, st in stats.items():
        t, lo, hi = threshold(list(st.values()), a.far)
        thr[w] = t
        summ['classes'][f'{w:g}'] = dict(threshold=round(t, 2), ci95=[round(lo, 2), round(hi, 2)],
                                         false_alarm_fraction=false_alarm_fraction(list(st.values()), t),
                                         median_S=round(float(np.median(list(st.values()))), 2),
                                         max_S=round(max(st.values()), 2))
    if a.candidates:
        try:
            v = candidate_verdicts(read_rows(a.candidates), thr, a.pmin, a.pmax)
        except Incomplete as e:
            print('INCOMPLETE candidates:', e, file=sys.stderr)
            return 1
        summ['candidate_stars'] = len(v)
        summ['candidate_stars_with_untestable_search'] = sum(1 for d in v.values() if d['untestable'])
        summ['candidate_stars_clearing'] = sum(1 for d in v.values() if d['clears'])
        summ['by_class'] = {f'{w:g}': dict(stars=sum(1 for d in v.values() if d['window_class'] == w),
                                           clearing=sum(1 for d in v.values() if d['window_class'] == w and d['clears']))
                            for w in sorted(thr)}
        if a.private_out:
            with open(a.private_out, 'w', newline='') as fh:
                wr = csv.DictWriter(fh, fieldnames=['kic', 'window_class', 'n_rows', 'matched_any', 'clears', 'best_sde',
                                                    'best_margin', 'best_row', 'inv_exceeds'], extrasaction='ignore')
                wr.writeheader()
                for d in sorted(v.values(), key=lambda d: -d['best_margin']):
                    wr.writerow(d)
    print(json.dumps(summ, indent=1))
    if a.summary_out:
        json.dump(summ, open(a.summary_out, 'w'), indent=1)
    return 0


if __name__ == '__main__':
    sys.exit(main())
