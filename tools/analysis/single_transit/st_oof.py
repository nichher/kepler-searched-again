"""Out-of-fold scoring: K folds by star, so every star's events are scored by a model that never saw that star.
Writes OUTDIR/oof.jsonl (rows with 'score' and 'fold'), candidate lists, and a report of real-vs-flipped candidate
counts and injection completeness.

One event selection everywhere (st_train.event_pool / top_pool, as the catalogue scan): per star and kind the
non-edge events with SES >= 5, top 8 by SES. Completeness runs star_candidates() on the injected light curve's own
pool (st_train.completeness): an injection counts only if the candidate rule returns a single/double at the
injected times. Event files written before the inj_bg rows existed fall back to an approximate pool (see
st_train.injection_pool). The classifier uses the production features (st_train.MODEL_FEATS: no nshare), as
st_score.py does. Depth convention: inj_depth is the trapezoid's peak depth (st_inject.trap); the box bins use
0.9 x that, the trapezoid's mean over its duration.
Usage: st_oof.py EVENTS.jsonl OUTDIR KNOWN.csv [K] [--drop=f1,f2]"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_train as T
import st_search as S

THRS = (0.5, 0.7, 0.8, 0.9, 0.95, 0.98)


def folds(kics, K, seed=7):
    kics = np.array(sorted(kics))
    return dict(zip(kics.tolist(), (np.random.default_rng(seed).permutation(len(kics)) % K).tolist()))


def main():
    from sklearn.ensemble import HistGradientBoostingClassifier
    drop = [x.split('=', 1)[1] for x in sys.argv if x.startswith('--drop=')]
    args = [x for x in sys.argv[1:] if not x.startswith('--drop=')]
    path, outdir, known = args[:3]
    K = int(args[3]) if len(args) > 3 else 5
    if drop:   # ablation: features left out of the model
        T.MODEL_FEATS = tuple(k for k in T.MODEL_FEATS if k not in set(drop[0].split(',')))
    os.makedirs(outdir, exist_ok=True)
    ebs = S.eb_stars(known)
    allrows = T.load(path)
    rows = [r for r in allrows if r['kic'] not in ebs]
    T.add_nshare(rows)
    ev = [r for r in rows if r['kind'] in ('real', 'flip', 'glitch', 'inj', 'inj_bg')]
    fold = folds({r['kic'] for r in rows}, K)
    for k in range(K):
        tr = [r for r in ev if fold[r['kic']] != k and r.get('label') in (0, 1)]
        te = [r for r in ev if fold[r['kic']] == k]
        assert not ({r['kic'] for r in tr} & {r['kic'] for r in te})   # out of fold
        y = np.array([r['label'] for r in tr])
        w = np.where(y == 1, 1.0, (y == 1).sum() / max(1, (y == 0).sum()))
        clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
                                             l2_regularization=1.0, random_state=k)
        clf.fit(T.Xm(tr), y, sample_weight=w)
        for r, s in zip(te, clf.predict_proba(T.Xm(te))[:, 1]):
            r['score'] = float(s)
            r['fold'] = k
    with open(os.path.join(outdir, 'oof.jsonl'), 'w') as fo:
        for r in ev:
            fo.write(json.dumps(r) + '\n')
    real = T.event_pool([r for r in ev if r['kind'] == 'real'])
    flip = T.event_pool([r for r in ev if r['kind'] == 'flip'])
    pk = T.pool_kind(rows)   # 'exact' only when EVERY injection carries its own pool
    comp = T.completeness(rows, THRS)
    parts = {p: T.completeness(rows, THRS, part=p) for p in ('exact', 'approximate')} if pk == 'mixed' else {}
    print('stars', len(fold), 'EB stars dropped', len(ebs & {r['kic'] for r in allrows}), 'injection pools', pk)
    rep = []
    for thr in THRS:
        cr = T.star_candidates(real, [r['score'] for r in real], thr, thr)
        cf = T.star_candidates(flip, [r['score'] for r in flip], thr, thr)
        row = dict(thr=thr, real_single=sum(c['kind'] == 'single' for c in cr),
                   real_double=sum(c['kind'] == 'double' for c in cr),
                   flip_single=sum(c['kind'] == 'single' for c in cf),
                   flip_double=sum(c['kind'] == 'double' for c in cf),
                   pools=pk, completeness=comp[thr])
        for p, c in parts.items():   # a mixed table: the exact and approximate injections separately
            row['completeness_' + p] = c[thr]
        rep.append(row)
        print(json.dumps(row))
        json.dump(cr, open(os.path.join(outdir, f'cand_real_{thr}.json'), 'w'))
        json.dump(cf, open(os.path.join(outdir, f'cand_flip_{thr}.json'), 'w'))
    json.dump(rep, open(os.path.join(outdir, 'report.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
