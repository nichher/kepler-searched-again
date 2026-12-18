"""Out-of-fold scoring: K folds by star, so every star's events are scored by a model that never saw that star.
Writes OUTDIR/oof.jsonl (rows with 'score'), candidate lists, and a report of real-vs-flipped candidate counts
and injection completeness. Completeness goes through the SAME per-star selection as the candidate list: the
injected star's event list is its real-curve events (minus any within the injected windows) plus the events
matched to the injection, and the injection counts only if star_candidates() returns a single/double whose
times are the injected ones. Depth convention: inj_depth is the trapezoid's peak depth (st_inject.trap); the
mean depth over the full duration (what a box measures) is 0.9 x that, reported as 'box' bins.
Usage: st_oof.py EVENTS.jsonl OUTDIR KNOWN.csv [K]"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_train as T
import st_search as S


def dbin(d):
    return '100-250' if d < 250 else '250-500' if d < 500 else '500-1000' if d < 1000 else '1000-2000'


def main():
    from sklearn.ensemble import HistGradientBoostingClassifier
    path, outdir, known = sys.argv[1:4]
    K = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    os.makedirs(outdir, exist_ok=True)
    ebs = S.eb_stars(known)
    rows = [r for r in T.load(path) if r['kic'] not in ebs]
    T.add_nshare(rows)
    ev = [r for r in rows if r['kind'] in ('real', 'flip', 'glitch', 'inj')]
    kics = np.array(sorted({r['kic'] for r in rows}))
    fold = dict(zip(kics.tolist(), np.random.default_rng(7).permutation(len(kics)) % K))
    for k in range(K):
        tr = [r for r in ev if fold[r['kic']] != k and r['label'] in (0, 1)]
        te = [r for r in ev if fold[r['kic']] == k]
        y = np.array([r['label'] for r in tr])
        w = np.where(y == 1, 1.0, (y == 1).sum() / max(1, (y == 0).sum()))
        clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
                                             l2_regularization=1.0, random_state=k)
        clf.fit(T.X(tr), y, sample_weight=w)
        for r, s in zip(te, clf.predict_proba(T.X(te))[:, 1]):
            r['score'] = float(s)
    with open(os.path.join(outdir, 'oof.jsonl'), 'w') as fo:
        for r in ev:
            fo.write(json.dumps(r) + '\n')
    real = [r for r in ev if r['kind'] == 'real']
    flip = [r for r in ev if r['kind'] == 'flip']
    inj = [r for r in ev if r['kind'] == 'inj']
    miss = [r for r in rows if r['kind'] == 'inj_miss']
    realby = {}
    for r in real:
        realby.setdefault(r['kic'], []).append(r)
    injby = {}
    for r in inj:
        injby.setdefault(r['inj_id'], []).append(r)
    info = {r['inj_id']: r for r in inj}
    info.update({r['inj_id']: r for r in miss})
    rep = []
    print('stars', len(kics), 'EB stars dropped', len(ebs & {r['kic'] for r in T.load(path)}))
    for thr in (0.5, 0.7, 0.8, 0.9, 0.95, 0.98):
        cr = T.star_candidates(real, [r['score'] for r in real], thr, thr)
        cf = T.star_candidates(flip, [r['score'] for r in flip], thr, thr)
        bins = {}
        for iid, r in info.items():
            ts, dd = r['inj_t'], r['inj_dur'] / 24
            near = lambda t: any(abs(t - c) < max(0.5, dd) for c in ts)
            lst = [e for e in realby.get(r['kic'], []) if not near(e['t'])] + injby.get(iid, [])
            ok = False
            if injby.get(iid):
                c = T.star_candidates(lst, [e['score'] for e in lst], thr, thr)
                if c:
                    c = c[0]
                    want = 'double' if r['ntr'] == 2 else 'single'
                    ok = c['kind'] == want and all(near(t) for t in c['t'])
            d, u = r['inj_depth'], r['inj_dur']
            for key in (dbin(d), 'box ' + dbin(0.9 * d), '4-8h' if u < 8 else '8-14h' if u < 17 else '17-20h',
                        f"ntr{r['ntr']}"):
                bins.setdefault(key, []).append(ok)
        row = dict(thr=thr, real_single=sum(c['kind'] == 'single' for c in cr),
                   real_double=sum(c['kind'] == 'double' for c in cr),
                   flip_single=sum(c['kind'] == 'single' for c in cf),
                   flip_double=sum(c['kind'] == 'double' for c in cf),
                   completeness={k: [round(sum(v) / len(v), 3), len(v)] for k, v in sorted(bins.items())})
        rep.append(row)
        print(json.dumps(row))
        json.dump(cr, open(os.path.join(outdir, f'cand_real_{thr}.json'), 'w'))
        json.dump(cf, open(os.path.join(outdir, f'cand_flip_{thr}.json'), 'w'))
    json.dump(rep, open(os.path.join(outdir, 'report.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
