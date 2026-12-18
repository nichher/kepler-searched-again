#!/usr/bin/env python3
"""Weirdness-search pilot, step 2: turn per-star features (weird_features.py) into a weirdness rank.

Score. Each feature is mapped to a normal score by its rank in the sample (so no feature dominates by its
units). Two scores are combined:
  iforest   an isolation forest over all features (how easily a star is separated from the rest);
  extreme   the root-sum-square of the star's three most extreme normal scores (one strange property is
            enough).
weirdness = mean of the two percentile ranks (100 = the strangest star in the sample).

Glitch checks attached to each star (shown, and used to mark rows; nothing is dropped silently):
  shared    share of the star's three strongest events that coincide (within 0.25 d) with events on
            significantly more other stars than the local background (Poisson p < 1e-3): the same moment in
            many stars is the spacecraft, not the star. Weights 1, 1/2, 1/3 with a fixed denominator, so the
            value does not depend on how many events (how much data) the star has.
  rb        rolling-band flag fraction of the strongest events' cadences
  season    variability ratio between the CCDs the star lands on (season), from weird_features.py

Known labels: DR25 KOI disposition and whether the star has a DR25 TCE (a periodic transit or eclipse the
NASA pipeline already found), and the answer-key class (known.csv).

Usage: weird_score.py FEATURES.csv --koi dr25_koi.csv --tce dr25_tce.csv --known known.csv --out ranked.csv
"""
import argparse, csv, math, os, sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mask_util import Mask

FEATS = ['amp_snr', 'skew', 'tail', 'vn', 'per_frac', 'fold_skew', 'res_amp', 'res_skew', 'n_dip', 'dip_max',
         'dip_cv', 'dip_aper', 'dip_dur', 'n_brt', 'brt_max', 'brt_cv', 'brt_aper', 'brt_dur', 'slow_brt', 'slow_dip', 'nonstat']
LOGC = {'n_dip', 'n_brt', 'tail'}


def normal_score(rv, x, eps):
    """Normal score of values x against the sorted reference values rv: Z = norm.ppf of the mid-rank percentile,
    capped at +-norm.ppf(1 - eps). With eps = 1/(M+1) the largest value of any reference of at least M stars (a
    reference member, or a star beyond every member) gets the same Z whatever the reference size."""
    from scipy.stats import norm
    lo = np.searchsorted(rv, x, side='left'); hi = np.searchsorted(rv, x, side='right')
    q = ((lo + hi) / 2 + 0.5) / (len(rv) + 1)
    return norm.ppf(np.clip(q, eps, 1 - eps))


def tail_excess(rv, x):
    """Tie-breaker for stars at the cap: how far x lies above the largest reference value (log1p of the excess in units
    of the reference's 1-99% spread; the same below the smallest value). Zero for stars inside the reference range.
    Only used as the last sort key."""
    sp = max(float(np.quantile(rv, 0.99) - np.quantile(rv, 0.01)), 1e-9)
    return np.log1p(np.maximum(np.maximum(x - rv[-1], rv[0] - x), 0.0) / sp)


def events_of(r, with_rb=False):
    out = []
    for nm in ('dip', 'brt'):
        for tok in (r.get(f'{nm}_top') or '').split(';'):
            if tok:
                t, d, dur, rb = (float(x) for x in tok.split(':'))
                out.append((t, d, nm, rb) if with_rb else (t, d, nm))
    return out


TOPK = 3                                    # glitch shares look at the three strongest events only
TOPW = [1.0 / (k + 1) for k in range(TOPK)]


def top_share(flags):
    """Weighted share of a star's TOPK strongest events that carry a flag (flags ordered strongest first).
    The denominator is fixed (missing events count as unflagged), so the share does not depend on how many
    events, i.e. how much data, the star has: one flagged strongest event gives 0.545 on any star."""
    return sum(w for w, f in zip(TOPW, flags[:TOPK]) if f) / sum(TOPW)


def early_pvalue(k, n, n_good, cad_before=2100.0):
    """Binomial tail probability of >= k of a star's n stored events falling before BKJD 165 (Q0/Q1) when
    events are spread evenly over its good cadences (about 2,100 long cadences lie before BKJD 165)."""
    from scipy.stats import binom
    p = min(1.0, cad_before / max(float(n_good), 1.0))
    return float(binom.sf(k - 1, n, p)) if k > 0 else 1.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('features'); ap.add_argument('--koi'); ap.add_argument('--tce'); ap.add_argument('--known')
    ap.add_argument('--seed', type=int, default=20261216)
    ap.add_argument('--mask', help='shared-glitch intervals CSV (start_bkjd,end_bkjd,...): events inside are removed before scoring')
    ap.add_argument('--nbins', type=int, default=60, help='data-quantity bins (n_good quantiles) for the feature correction')
    ap.add_argument('--minbin', type=int, default=1500, help='minimum reference stars per data-quantity bin')
    ap.add_argument('--out', required=True)
    ap.add_argument('--clean-ref', help='ranked CSV from an earlier pass: its glitch?-labelled stars leave the reference sample')
    ap.add_argument('--two-pass', action='store_true', help='run a first pass, then score against the glitch-free reference')
    a = ap.parse_args()
    if a.two_pass and not a.clean_ref:
        import subprocess, tempfile
        p1 = os.path.join(tempfile.mkdtemp(), 'pass1.csv')
        argv = [x for x in sys.argv[1:] if x != '--two-pass']
        oi = argv.index('--out'); argv[oi + 1] = p1
        subprocess.run([sys.executable, os.path.abspath(__file__)] + argv, check=True)
        a.clean_ref = p1
    rows = [r for r in csv.DictReader(open(a.features)) if r.get('status') == 'ok']
    # v2 (2026-12-17 review fixes): (1) shared-glitch mask: events inside masked intervals are dropped from each
    # star's top-event lists, the strongest-event feature (dip_max / brt_max) is recomputed from the remaining
    # top events and the event count is lowered by the number masked; the masked share of the strongest events is
    # kept for labelling. Only each star's five strongest events per kind are stored, so this is exact for the
    # *_max features and a lower bound for the counts; tail/amp-type features cannot be corrected without a rerun.
    in_mask = Mask.load(a.mask)   # overlapping or nested intervals are merged on load (mask_util.py)
    for r in rows:
        wsum = wm = 0.0
        for nm in ('dip', 'brt'):
            toks = [x for x in (r.get(f'{nm}_top') or '').split(';') if x]
            keep, nmask = [], 0
            for k, tok in enumerate(toks):
                t, dsig = float(tok.split(':')[0]), float(tok.split(':')[1])
                w = dsig   # v2.1: weight by event strength (was 1/(rank+1): a 24-sigma gap-edge event outweighed a 1700-sigma real one)
                wsum += w
                if in_mask(t):
                    nmask += 1; wm += w
                else:
                    keep.append(tok)
            if nmask:
                r[f'{nm}_top'] = ';'.join(keep)
                r[f'{nm}_max'] = str(math.log10(max([float(x.split(':')[1]) for x in keep], default=1.0)))
                r[f'n_{nm}'] = str(max(0, int(float(r[f'n_{nm}'])) - nmask))
        r['masked_frac'] = wm / wsum if wsum else 0.0
    known = {}
    if a.known:
        for r in csv.DictReader(open(a.known)):
            known[int(r['kic'])] = (r['class'], r['name'])
    X = np.array([[math.log1p(float(r[f])) if f in LOGC else float(r[f]) for f in FEATS] for r in rows])
    bad = ~np.isfinite(X).all(1)
    if bad.any():   # a non-finite feature would break the forest; such stars are dropped and counted
        print(f'{int(bad.sum())} stars dropped for non-finite features', file=sys.stderr)
        rows = [r for r, b in zip(rows, bad) if not b]
        X = X[~bad]
    n = len(rows)
    # v2: data-quantity correction. Short data sets ranked high (45% of the old top-300 unexplained had < ~6
    # quarters vs 12% overall), and a mean/MAD re-centring is not enough: short-data stars have heavier tails
    # (slow_brt p99 1.64 at n_good 14-15.5k vs 1.38 at full length). So each feature is rank-normalized against
    # the reference stars holding a similar amount of data (n_good quantile bins, --nbins, each >= --minbin
    # reference stars). The cap is the same for every bin (1/(minbin+1), v2.3).
    from scipy.stats import rankdata
    # v2.1: the reference ("normal") sample can leave out the stars an earlier pass labelled glitch?. The glitch labels
    # do not depend on the score, but they fire far more on full-length stars (67% vs 43% of the top 3000: the
    # strongest events in 17 quarters are mostly instrumental), so ranking against a reference that still holds them
    # made the clean full-length stars look tame and filled the unexplained list with short data sets.
    glitchy = set()
    if a.clean_ref:
        glitchy = {int(r['kic']) for r in csv.DictReader(open(a.clean_ref)) if r['category'].startswith('glitch')}
        print(f'reference sample excludes {len(glitchy)} glitch-labelled stars from {a.clean_ref}', file=sys.stderr)
    isref = np.array([int(r['kic']) not in known and int(r['kic']) not in glitchy for r in rows])
    ng = np.array([float(r['n_good']) for r in rows])
    edges = np.unique(np.quantile(ng[isref], np.linspace(0, 1, a.nbins + 1)))
    b = np.clip(np.searchsorted(edges, ng, side='right') - 1, 0, len(edges) - 2)
    # merge every bin holding fewer than --minbin reference stars (empty ones included) into its neighbour,
    # repeating until all bins are big enough (a bin with no reference stars would leave nothing to rank against)
    while True:
        ks = np.unique(b); cnt = {int(k): int(np.sum((b == k) & isref)) for k in ks}
        small = [k for k in ks if cnt[int(k)] < a.minbin]
        if not small or len(ks) == 1: break
        k = int(small[0]); i = int(np.searchsorted(ks, k))
        nbs = [int(ks[j]) for j in (i - 1, i + 1) if 0 <= j < len(ks)]
        nb = min(nbs, key=lambda j: cnt[j])   # the smaller neighbour, so merges stay local instead of snowballing
        b[b == k] = nb
    nref_min = min(int(np.sum((b == k) & isref)) for k in np.unique(b))
    if nref_min < a.minbin:   # only possible when the whole reference sample is smaller than --minbin
        print(f'WARNING: {nref_min} reference stars in the only bin, below --minbin {a.minbin}; clip set from {nref_min}', file=sys.stderr)
    # v2.3: one cap for every bin, set by --minbin (or the sample size when smaller). A star at or beyond a bin's
    # largest reference value gets exactly the same normal score, norm.ppf(1 - 1/(minbin+1)), whether its bin holds
    # 1,500 or 3,000 reference stars (v2.2 added a percentile-dependent tail on top of the clip, which scored a unique
    # maximum about 0.25 higher in a 3,000-star bin). Below the cap the score is the plain rank percentile. Stars
    # that tie at the cap keep their order through tail_excess() below, used only as the last sort key.
    eps = 1.0 / (min(a.minbin, nref_min) + 1)
    Z = np.empty_like(X)
    tailx = np.zeros(n)
    for k in np.unique(b):
        m = b == k; mr = m & isref
        for j in range(X.shape[1]):
            rv = np.sort(X[mr, j])
            Z[m, j] = normal_score(rv, X[m, j], eps)
            tailx[m] += tail_excess(rv, X[m, j])
    print(f'{len(np.unique(b))} data-quantity bins, smallest {min(int(np.sum((b == k) & isref)) for k in np.unique(b))} reference stars', file=sys.stderr)
    # v2: per_frac is one-sided: a low periodic fraction is not weird (3.7k stars have per_frac < 0 from noise in
    # the variance subtraction, and drove 'per_frac -6' at the top of the unexplained list)
    jp = FEATS.index('per_frac'); Z[:, jp] = np.maximum(Z[:, jp], 0.0)
    from sklearn.ensemble import IsolationForest
    ref = isref   # the random sample (less any glitch-labelled stars, with --clean-ref) defines "normal"
    iso = IsolationForest(n_estimators=1000, random_state=a.seed, n_jobs=-1).fit(Z[ref])
    s_if = -iso.score_samples(Z)
    top3 = np.sort(np.abs(Z), axis=1)[:, -3:]
    s_ex = np.sqrt((top3 ** 2).sum(1))

    def pr(v):   # percentile among the random-sample stars (mid-rank, 0..100)
        rv = np.sort(v[ref])
        lo, hi = np.searchsorted(rv, v, side='left'), np.searchsorted(rv, v, side='right')
        return 100 * ((lo + hi) / 2 + 0.5) / (len(rv) + 1)
    weird = (pr(s_if) + pr(s_ex)) / 2

    # shared-event glitch check: for each of a star's strongest events, count the other stars with an event
    # within +-0.25 d, and compare with the local background: the number of other stars with an event per 0.5-d
    # bin, averaged over the bins within +-15 d that have any events at all (so quarter gaps and the mission
    # ends do not dilute it) and leaving out the bins next to the event itself (so a spacecraft burst does not
    # raise its own background). Stars are counted once per bin on both sides. Shared when Poisson p < 1e-3.
    from scipy.stats import poisson
    BW = 0.5
    allev = sorted((t, i) for i, r in enumerate(rows) for t, d, nm in events_of(r))
    ts = np.array([e[0] for e in allev])
    owner = np.array([e[1] for e in allev])
    shared = np.zeros(n)
    nshared = np.zeros(n, int)
    if len(ts):
        b0 = np.floor(ts.min() / BW).astype(int)
        eb = np.floor(ts / BW).astype(int) - b0
        pairs = np.unique(np.c_[eb, owner], axis=0)          # one entry per (bin, star)
        per_bin = np.bincount(pairs[:, 0], minlength=eb.max() + 1)
        mine = {}                                             # bins where each star itself has an event
        for bb, i in pairs:
            mine.setdefault(int(i), set()).add(int(bb))
        half = int(round(15 / BW))
    for i, r in enumerate(rows):
        ev = sorted(events_of(r), key=lambda e: -e[1])
        if not ev:
            continue
        flags = []
        for k, (t, d, nm) in enumerate(ev):
            lo, hi = np.searchsorted(ts, t - 0.25), np.searchsorted(ts, t + 0.25)
            near = len(set(owner[lo:hi].tolist()) - {i})
            bc = int(np.floor(t / BW)) - b0
            idx = np.r_[max(bc - half, 0):max(bc - 1, 0), bc + 2:min(bc + half + 1, len(per_bin))]
            cnt = per_bin[idx] - np.array([1 if j in mine.get(i, ()) else 0 for j in idx], int)
            used = per_bin[idx] > 0
            lam = max(float(cnt[used].mean()) if used.any() else 0.0, 0.05)
            sh = bool(poisson.sf(near - 1, lam) < 1e-3) if near > 0 else False
            flags.append(sh)
            nshared[i] += int(sh)
        # v2.2: fixed-denominator share of the three strongest events (was a 1/(rank+1)-weighted fraction over
        # however many events the star had: a single shared event gave 1.0 on a short data set and 0.34 on a
        # star with ten stored events)
        shared[i] = top_share(flags)

    koi = defaultdict(list)
    if a.koi:
        for r in csv.DictReader(open(a.koi)):
            koi[int(r['kepid'])].append(r['koi_disposition'])
    tce = set()
    if a.tce:
        for r in csv.DictReader(open(a.tce)):
            tce.add(int(r['kepid']))

    p_if, p_ex = pr(s_if), pr(s_ex)
    # v2: the percentiles saturate for stars beyond every reference star; break those ties with the raw scores
    tb = (rankdata(s_if) + rankdata(s_ex)) / (2.0 * n)
    order = np.lexsort((-tailx, -tb, -np.round(weird, 6)))
    zt = [int(np.sum(Z[:, j] >= Z[:, j].max() - 1e-9)) for j in range(Z.shape[1])]   # ties at the high (weird) end
    print('top-Z ties: ' + ' '.join(f'{FEATS[j]}={zt[j]}' for j in range(len(zt)) if zt[j] > 1), file=sys.stderr)
    print(f'top-|Z| ties per feature: max {max(zt)}, median {int(np.median(zt))}', file=sys.stderr)
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['rank', 'kic', 'category', 'weirdness', 'iforest_pct', 'extreme_pct', 'drivers', 'shared', 'rb', 'season',
                     'koi', 'has_tce', 'answer_key', 'dip_top', 'brt_top', 'per_p_d', 'per_frac', 'noise_ppm', 'dip_sap', 'brt_sap', 'q_ramp', 'edge', 'slow_sap', 'n_good', 'masked_frac'])
        for rk, i in enumerate(order, 1):
            r = rows[i]
            k = int(r['kic'])
            drv = ' '.join(f'{FEATS[j]}{Z[i, j]:+.1f}' for j in np.argsort(-np.abs(Z[i]))[:3])
            evr = sorted(events_of(r, with_rb=True), key=lambda e: -e[1])
            # v2.2: rollband share of the three strongest events (an event counts when > 20% of its cadences carry
            # the rolling-band flag), fixed denominator; was max(dip_rb, brt_rb), a fraction over the stored events
            rb = top_share([e[3] > 0.2 for e in evr])
            ramp = float(r.get('q_ramp') or 1) > 20 and float(r.get('q_ramp_snr') or 0) > 200
            # PDC-only: the strongest events (of the stronger kind, dips or brightenings) are not in the SAP flux
            strongest = 'dip' if float(r.get('dip_max') or 0) >= float(r.get('brt_max') or 0) else 'brt'
            pdc_only = float(r.get(f'{strongest}_max') or 0) > 1.0 and float(r.get(f'{strongest}_sap') or 1) < 0.3
            # slow structure that only PDC shows, when slow brightening is what makes the star stand out
            pdc_only = pdc_only or (float(r.get('slow_brt') or 0) > 1.0 and float(r.get('slow_sap') or 1) < 0.3)
            # early-mission settling: most of the strongest events sit in Q0/Q1 (before BKJD 165), which are
            # known to carry thermal and pointing settling that the quality flags miss
            # v2.2: tested against the share of the star's own data that lies before BKJD 165 (binomial, p < 0.01),
            # so a star observed only in Q0/Q1 is not labelled for having its events there; was ">= half of >= 2"
            ev = events_of(r)
            early = len(ev) >= 2 and early_pvalue(sum(t < 165.0 for t, _, _ in ev), len(ev), r['n_good']) < 0.01
            # gap-edge share is reported but not used to label: in testing it also fired on a real heartbeat star
            if k in known:
                cat = 'answer_key'
            elif r['masked_frac'] >= 0.5 or shared[i] >= 0.5 or ramp or rb > 0.5 or pdc_only or early:
                cat = 'glitch?' + ('_masked' if r['masked_frac'] >= 0.5 else '') + ('_shared' if shared[i] >= 0.5 else '') + ('_ramp' if ramp else '') + \
                    ('_rollband' if rb > 0.5 else '') + ('_pdconly' if pdc_only else '') + ('_q01' if early else '')
            elif koi.get(k) or k in tce:
                cat = 'known_signal'
            elif float(r['per_frac']) >= 0.8:
                cat = 'periodic_variable'
            else:
                cat = 'unexplained'
            w.writerow([rk, k, cat, f'{weird[i]:.4f}', f'{p_if[i]:.1f}', f'{p_ex[i]:.1f}', drv, f'{shared[i]:.2f}',
                        f'{rb:.2f}', f'{float(r["season"]):.2f}', '|'.join(sorted(set(koi.get(k, [])))),
                        int(k in tce), ':'.join(known[k]) if k in known else '', r['dip_top'], r['brt_top'],
                        (f'{10 ** float(r["per_p"]):.3f}' if float(r['per_frac']) > 0 else ''), f'{float(r["per_frac"]):.3f}', f'{float(r["noise_ppm"]):.0f}',
                        r.get('dip_sap', ''), r.get('brt_sap', ''), r.get('q_ramp', ''),
                        r.get(f'{strongest}_edge', ''), r.get('slow_sap', ''), r['n_good'], f"{r['masked_frac']:.2f}"])
    print(f'{n} stars ranked ({int(ref.sum())} in the reference sample)', file=sys.stderr)


if __name__ == '__main__':
    sys.exit(main())
