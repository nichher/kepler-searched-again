#!/usr/bin/env python3
"""Weirdness-search pilot, step 2: turn per-star features (weird_features.py) into a weirdness rank.

Score. Each feature is mapped to a normal score by its rank in the sample (so no feature dominates by its
units). Two scores are combined:
  iforest   an isolation forest over all features (how easily a star is separated from the rest);
  extreme   the root-sum-square of the star's three most extreme normal scores (one strange property is
            enough).
weirdness = mean of the two percentile ranks (100 = the strangest star in the sample).

Glitch checks attached to each star (shown, and used to mark rows; nothing is dropped silently):
  shared    fraction of the star's five strongest events that coincide (within 0.5 d) with events in at least
            --shared-min other stars of the sample: the same moment in many stars is the spacecraft, not the
            star. Weighted toward the strongest event.
  rb        rolling-band flag fraction of the strongest events' cadences
  season    variability ratio between the CCDs the star lands on (season), from weird_features.py

Known labels: DR25 KOI disposition and whether the star has a DR25 TCE (a periodic transit or eclipse the
NASA pipeline already found), and the answer-key class (known.csv).

Usage: weird_score.py FEATURES.csv --koi dr25_koi.csv --tce dr25_tce.csv --known known.csv --out ranked.csv
"""
import argparse, csv, math, sys
from collections import defaultdict

import numpy as np

FEATS = ['amp_snr', 'skew', 'tail', 'vn', 'per_frac', 'fold_skew', 'res_amp', 'res_skew', 'n_dip', 'dip_max',
         'dip_cv', 'dip_aper', 'dip_dur', 'n_brt', 'brt_max', 'brt_cv', 'brt_aper', 'brt_dur', 'slow_brt', 'nonstat']
LOGC = {'n_dip', 'n_brt', 'tail'}


def events_of(r):
    out = []
    for nm in ('dip', 'brt'):
        for tok in (r.get(f'{nm}_top') or '').split(';'):
            if tok:
                t, d, dur, rb = (float(x) for x in tok.split(':'))
                out.append((t, d, nm))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('features'); ap.add_argument('--koi'); ap.add_argument('--tce'); ap.add_argument('--known')
    ap.add_argument('--shared-min', type=int, default=0, help='0: chosen from the sample size')
    ap.add_argument('--seed', type=int, default=20261216)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(a.features)) if r.get('status') == 'ok']
    known = {}
    if a.known:
        for r in csv.DictReader(open(a.known)):
            known[int(r['kic'])] = (r['class'], r['name'])
    X = np.array([[math.log1p(float(r[f])) if f in LOGC else float(r[f]) for f in FEATS] for r in rows])
    n = len(rows)
    from scipy.stats import norm, rankdata
    isref = np.array([int(r['kic']) not in known for r in rows])
    Z = np.empty_like(X)
    for j in range(X.shape[1]):
        rv = np.sort(X[isref, j])
        lo = np.searchsorted(rv, X[:, j], side='left'); hi = np.searchsorted(rv, X[:, j], side='right')
        Z[:, j] = norm.ppf(np.clip(((lo + hi) / 2 + 0.5) / (len(rv) + 1), 1e-4, 1 - 1e-4))
    from sklearn.ensemble import IsolationForest
    ref = np.array([int(r['kic']) not in known for r in rows])   # the random sample defines "normal"
    iso = IsolationForest(n_estimators=1000, random_state=a.seed).fit(Z[ref])
    s_if = -iso.score_samples(Z)
    top3 = np.sort(np.abs(Z), axis=1)[:, -3:]
    s_ex = np.sqrt((top3 ** 2).sum(1))

    def pr(v):   # percentile among the random-sample stars
        rv = np.sort(v[ref])
        return 100 * (np.searchsorted(rv, v, side='left') + 0.5) / len(rv)
    weird = (pr(s_if) + pr(s_ex)) / 2

    # shared-event glitch check: for each of a star's strongest events, count the other stars with an event
    # within +-0.25 d and compare with the local rate (other stars' events within +-15 d). An event is shared
    # when that count is improbable (Poisson p < 1e-3 per event). The local rate follows quarter gaps and
    # the changing number of stars observed.
    from scipy.stats import poisson
    allev = []
    for i, r in enumerate(rows):
        for t, d, nm in events_of(r):
            allev.append((t, i))
    allev.sort()
    ts = np.array([e[0] for e in allev])
    owner = np.array([e[1] for e in allev])
    shared = np.zeros(n)
    nshared = np.zeros(n, int)
    for i, r in enumerate(rows):
        ev = sorted(events_of(r), key=lambda e: -e[1])
        if not ev:
            continue
        wsum = wsh = 0.0
        for k, (t, d, nm) in enumerate(ev):
            lo, hi = np.searchsorted(ts, t - 0.25), np.searchsorted(ts, t + 0.25)
            near = len(set(owner[lo:hi].tolist()) - {i})
            lo2, hi2 = np.searchsorted(ts, t - 15), np.searchsorted(ts, t + 15)
            wide = int(np.sum(owner[lo2:hi2] != i))
            lam = max(wide * 0.5 / 30.0, 0.05)
            sh = poisson.sf(near - 1, lam) < 1e-3 if near > 0 else False
            w = 1.0 / (k + 1)
            wsum += w
            wsh += w * sh
            nshared[i] += int(sh)
        shared[i] = wsh / wsum

    koi = defaultdict(list)
    if a.koi:
        for r in csv.DictReader(open(a.koi)):
            koi[int(r['kepid'])].append(r['koi_disposition'])
    tce = set()
    if a.tce:
        for r in csv.DictReader(open(a.tce)):
            tce.add(int(r['kepid']))

    p_if, p_ex = pr(s_if), pr(s_ex)
    order = np.argsort(-weird)
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['rank', 'kic', 'category', 'weirdness', 'iforest_pct', 'extreme_pct', 'drivers', 'shared', 'rb', 'season',
                     'koi', 'has_tce', 'answer_key', 'dip_top', 'brt_top', 'per_p_d', 'per_frac', 'noise_ppm', 'dip_sap', 'brt_sap', 'q_ramp', 'edge', 'slow_sap'])
        for rk, i in enumerate(order, 1):
            r = rows[i]
            k = int(r['kic'])
            drv = ' '.join(f'{FEATS[j]}{Z[i, j]:+.1f}' for j in np.argsort(-np.abs(Z[i]))[:3])
            rb = max(float(r.get('dip_rb') or 0), float(r.get('brt_rb') or 0))
            ramp = float(r.get('q_ramp') or 1) > 20 and float(r.get('q_ramp_snr') or 0) > 200
            # PDC-only: the strongest events (of the stronger kind, dips or brightenings) are not in the SAP flux
            strongest = 'dip' if float(r.get('dip_max') or 0) >= float(r.get('brt_max') or 0) else 'brt'
            pdc_only = float(r.get(f'{strongest}_max') or 0) > 1.0 and float(r.get(f'{strongest}_sap') or 1) < 0.3
            # slow structure that only PDC shows, when slow brightening is what makes the star stand out
            pdc_only = pdc_only or (float(r.get('slow_brt') or 0) > 1.0 and float(r.get('slow_sap') or 1) < 0.3)
            # gap-edge share is reported but not used to label: in testing it also fired on a real heartbeat star
            if k in known:
                cat = 'answer_key'
            elif shared[i] >= 0.5 or ramp or rb > 0.5 or pdc_only:
                cat = 'glitch?' + ('_shared' if shared[i] >= 0.5 else '') + ('_ramp' if ramp else '') + \
                    ('_rollband' if rb > 0.5 else '') + ('_pdconly' if pdc_only else '')
            elif koi.get(k) or k in tce:
                cat = 'known_signal'
            elif float(r['per_frac']) >= 0.8:
                cat = 'periodic_variable'
            else:
                cat = 'unexplained'
            w.writerow([rk, k, cat, f'{weird[i]:.2f}', f'{p_if[i]:.1f}', f'{p_ex[i]:.1f}', drv, f'{shared[i]:.2f}',
                        f'{rb:.2f}', f'{float(r["season"]):.2f}', '|'.join(sorted(set(koi.get(k, [])))),
                        int(k in tce), ':'.join(known[k]) if k in known else '', r['dip_top'], r['brt_top'],
                        f'{10 ** float(r["per_p"]):.3f}', f'{float(r["per_frac"]):.3f}', f'{float(r["noise_ppm"]):.0f}',
                        r.get('dip_sap', ''), r.get('brt_sap', ''), r.get('q_ramp', ''),
                        r.get(f'{strongest}_edge', ''), r.get('slow_sap', '')])
    print(f'{n} stars ranked ({int(ref.sum())} in the reference sample)', file=sys.stderr)


if __name__ == '__main__':
    sys.exit(main())
