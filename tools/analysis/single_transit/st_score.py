"""Score a catalogue scan (st_scan.py output) and build the real and flipped candidate lists with one per-star rule.

The classifier is trained here (HistGradientBoosting, production features st_train.MODEL_FEATS) on the labelled
rows of a training event table (st_train.py events). Same-star leakage guard: a star whose rows trained a model is
never scored by that model. Its flipped events were training negatives, so in-sample scoring would push its flipped
events down and not its real ones, inflating real-vs-flipped. Two modes:
  default      the training stars are left out of the candidate lists (real and flipped alike);
  --oof K      the training stars are split into K folds by star; each training star's scan events are scored by
               the model trained without its fold, every other star by the model trained on all training stars.
Every scored event records the model that scored it, and check_disjoint() asserts that model's training stars
exclude the event's star (the run stops otherwise). OUTDIR/train_kics.txt lists the training stars; st_cuts.py
reads it.

Event selection (st_train.event_pool): per star and kind the non-edge events with SES >= 5, top 8 by SES, the same
pool st_oof.py and the injection completeness use. nshare (stars with an event within +-0.25 d) is recomputed on
the scan's own pools as nshare_scan and used as a post-cut (st_cuts.py), not as a model feature.
Usage: st_score.py TRAIN_EVENTS.jsonl SCAN_EVENTS.jsonl KNOWN.csv OUTDIR [thr ...] [--oof K]"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_train as T  # noqa: E402
import st_search as S  # noqa: E402


def make_clf(seed=0):
    from sklearn.ensemble import HistGradientBoostingClassifier
    return HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
                                          l2_regularization=1.0, random_state=seed)


def fit(tr, factory, seed=0):
    y = np.array([r['label'] for r in tr])
    w = np.where(y == 1, 1.0, (y == 1).sum() / max(1, (y == 0).sum()))
    clf = factory(seed)
    clf.fit(T.Xm(tr), y, sample_weight=w)
    return clf


def training_rows(rows, ebs=()):
    return [r for r in rows if r['kic'] not in ebs and r.get('label') in (0, 1)
            and r['kind'] in ('flip', 'glitch', 'inj')]


def score_events(tr, ev, oof=0, factory=make_clf):
    """Scores ev in place (r['score'], r['model']); returns {model name: set of its training stars}.
    oof == 0: training stars are not scored (they get no 'score'); oof >= 2: they are scored out of fold."""
    trk = sorted({r['kic'] for r in tr})
    models = {'all': (fit(tr, factory), set(trk))}
    if oof >= 2:
        fold = dict(zip(trk, (np.random.default_rng(11).permutation(len(trk)) % oof).tolist()))
        for k in range(oof):
            sub = [r for r in tr if fold[r['kic']] != k]
            models[f'fold{k}'] = (fit(sub, factory, seed=k + 1), {r['kic'] for r in sub})
    trset = set(trk)
    groups = {}
    for r in ev:
        if r['kic'] in trset:
            if oof < 2:
                continue
            groups.setdefault(f'fold{fold[r["kic"]]}', []).append(r)
        else:
            groups.setdefault('all', []).append(r)
    for name, rs in groups.items():
        for r, s in zip(rs, models[name][0].predict_proba(T.Xm(rs))[:, 1]):
            r['score'] = float(s)
            r['model'] = name
    used = {name: m[1] for name, m in models.items()}
    check_disjoint(ev, used)
    return used


def check_disjoint(ev, used):
    """No scored event's star is among the training stars of the model that scored it."""
    bad = [r['kic'] for r in ev if 'score' in r and r['kic'] in used[r['model']]]
    if bad:
        raise AssertionError(f'{len(bad)} events scored by a model trained on their own star')


def load_scan(path, ebs, nmax=T.NMAX, ses_min=T.SES_POOL):
    """Streaming read of a (multi-million row) scan file: per (kic, kind) the top_pool() events."""
    keep, nst = {}, set()
    with open(path) as f:
        for line in f:
            r = json.loads(line)
            if r['kic'] in ebs or 't' not in r:
                continue
            nst.add(r['kic'])
            if r['kind'] not in ('real', 'flip') or r.get('ses') is None or r['ses'] < ses_min:
                continue
            lst = keep.setdefault((r['kic'], r['kind']), [])
            lst.append(r)
            if len(lst) > 3 * nmax:
                lst[:] = T.top_pool(lst, nmax, ses_min)
    ev = []
    for lst in keep.values():
        ev += T.top_pool(lst, nmax, ses_min)
    return ev, len(nst)


def add_nshare_scan(ev, w=0.25):
    for kind in ('real', 'flip'):
        pairs = sorted((r['t'], r['kic']) for r in ev if r['kind'] == kind)
        tt = np.array([p[0] for p in pairs]); kk = np.array([p[1] for p in pairs])
        for r in ev:
            if r['kind'] == kind:
                lo, hi = np.searchsorted(tt, r['t'] - w), np.searchsorted(tt, r['t'] + w)
                r['nshare_scan'] = float(len(set(kk[lo:hi].tolist()) - {r['kic']}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('train'); ap.add_argument('scan'); ap.add_argument('known'); ap.add_argument('outdir')
    ap.add_argument('thr', nargs='*', type=float)
    ap.add_argument('--oof', type=int, default=0, help='score the training stars out of fold with K folds')
    ap.add_argument('--drop', default='', help='comma-separated features left out of the model (ablations)')
    ap.add_argument('--all-scores', action='store_true', help='also write scored_all.jsonl (every pool event, slim)')
    a = ap.parse_args()
    if a.drop:
        drop = set(a.drop.split(','))
        assert drop <= set(T.MODEL_FEATS), drop - set(T.MODEL_FEATS)
        T.MODEL_FEATS = tuple(k for k in T.MODEL_FEATS if k not in drop)
    thrs = a.thr or [0.8, 0.9, 0.95, 0.98]
    os.makedirs(a.outdir, exist_ok=True)
    ebs = S.eb_stars(a.known)
    tr = training_rows(T.load(a.train), ebs)
    ev, scan_n = load_scan(a.scan, ebs)
    add_nshare_scan(ev)
    used = score_events(tr, ev, a.oof)
    trk = used['all']
    with open(os.path.join(a.outdir, 'train_kics.txt'), 'w') as fo:
        fo.write('\n'.join(map(str, sorted(trk))) + '\n')
    ev = [r for r in ev if 'score' in r]
    real = [r for r in ev if r['kind'] == 'real']
    flip = [r for r in ev if r['kind'] == 'flip']
    info = dict(features=list(T.MODEL_FEATS), stars_with_events=scan_n, real_ev=len(real), flip_ev=len(flip), train_stars=len(trk),
                train_stars_scored=len(trk & {r['kic'] for r in ev}), mode=f'oof{a.oof}' if a.oof >= 2 else 'exclude')
    print(json.dumps(info))
    json.dump(info, open(os.path.join(a.outdir, 'score_info.json'), 'w'))
    for thr in thrs:
        cr = T.star_candidates(real, [r['score'] for r in real], thr, thr)
        cf = T.star_candidates(flip, [r['score'] for r in flip], thr, thr)
        print(json.dumps(dict(thr=thr, real_single=sum(c['kind'] == 'single' for c in cr),
                              real_double=sum(c['kind'] == 'double' for c in cr),
                              flip_single=sum(c['kind'] == 'single' for c in cf),
                              flip_double=sum(c['kind'] == 'double' for c in cf),
                              real_train_oof=sum(c['kic'] in trk for c in cr), flip_train_oof=sum(c['kic'] in trk for c in cf))))
        json.dump(cr, open(os.path.join(a.outdir, f'cand_real_{thr}.json'), 'w'))
        json.dump(cf, open(os.path.join(a.outdir, f'cand_flip_{thr}.json'), 'w'))
    with open(os.path.join(a.outdir, 'scored.jsonl'), 'w') as fo:
        for r in ev:
            if r['score'] >= 0.5:
                fo.write(json.dumps(r) + '\n')
    if a.all_scores:
        keep = ('kic', 'kind', 't', 'ses', 'dur_h', 'depth_ppm', 'score', 'model', 'nshare_scan', 'cen_z', 'pos_z',
                'bkg_z', 'sap_pdc', 'step_z', 'gap_d', 'uv_ratio', 'desat2', 'bad2', 'qphase')
        with open(os.path.join(a.outdir, 'scored_all.jsonl'), 'w') as fo:
            for r in ev:
                fo.write(json.dumps({k: r.get(k) for k in keep}) + '\n')


if __name__ == '__main__':
    main()
