"""Build the event table for the engineering-data classifier, train it and measure it against injections and the
flipped-curve control, holding out whole stars.

Stage 'events' (per star, in parallel), writes JSONL rows {kic, kind, label, ev features...}:
  real     top events of the light curve as observed                         (label -1, scored only)
  flip     top events of the flipped light curve (brightenings)              (label 0)
  glitch   events inside shared-glitch intervals on the real light curve      (label 0; mask not applied)
  inj      events matching injected 1-2 trapezoid transits (100-2000 ppm, 4-20 h)  (label 1)
Stage 'fit': star-level split (seeded) into train/test, HistGradientBoosting on FEATS, then on the test stars:
  injection completeness by depth/duration, and candidate counts real vs flipped per score threshold.
Usage:
  st_train.py events LCDIR KNOWN GLITCH STARS.csv KICS OUT.jsonl [n_inj_per_star] [workers]
  st_train.py fit EVENTS.jsonl OUTDIR
"""
import csv
import json
import math
import os
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_search as S  # noqa: E402
import st_feat as F  # noqa: E402
from st_inject import trap  # noqa: E402

G = {}


def _init(lcdir, known, glitch, stars, nin, shared):
    G.update(lcdir=lcdir, known=S.load_known(known), gl=S.load_glitches(glitch), nin=nin)
    G['kmag'] = {}
    with open(stars) as f:
        for r in csv.DictReader(f):
            try:
                G['kmag'][int(r['kic'])] = float(r['kepmag'])
            except (ValueError, TypeError):
                pass
    G['shared'] = np.load(shared) if shared and os.path.exists(shared) else None


def _rows(kic, kind, label, tg, r, ev, g, extra=None, keep=None):
    out = []
    for e in ev:
        if e['edge'] or (keep is not None and not keep(e)):
            continue
        f = F.event_features(e, ev, tg, r, g, G['shared'], G['kmag'].get(kic, np.nan),
                             self_kic_times=[x['t'] for x in ev])
        row = dict(kic=kic, kind=kind, label=label, t=e['t'])
        row.update({k: (None if (isinstance(v, float) and not math.isfinite(v)) else v) for k, v in f.items()})
        if extra:
            row.update(extra)
        out.append(row)
    return out


def star_job(kic):
    p = os.path.join(G['lcdir'], f'{kic}.npz')
    if not os.path.exists(p):
        return []
    sig = G['known'].get(kic, ())
    gl = G['gl']
    rng = np.random.default_rng(kic)
    out = []
    try:
        g = F.raw_grid(p)
        tg, r, ev = F.star_events(p, sig, gl)
        out += _rows(kic, 'real', -1, tg, r, ev, g)
        tg2, r2, ev2 = F.star_events(p, sig, gl, invert=True)
        fr = _rows(kic, 'flip', 0, tg2, r2, ev2, g)
        for r_ in fr:   # the raw SAP grid is not flipped: its depth has the opposite sign to the flipped PDC depth
            if r_.get('sap_pdc') is not None:
                r_['sap_pdc'] = -r_['sap_pdc']
        out += fr
        tg3, r3, ev3 = F.star_events(p, sig, [])
        ing = lambda e: any(a - 0.25 <= e['t'] <= b + 0.25 for a, b in gl)
        out += _rows(kic, 'glitch', 0, tg3, r3, ev3, g, keep=ing)
        z = np.load(p)
        tt = z['time'][np.isfinite(z['time']) & np.isfinite(z['pdc']) & (z['qual'] == 0)]
        import st_ttv
        out.append(dict(kic=kic, kind='cov', seg=st_ttv.segments(tt)))
        if tt.size < 1000:
            return out
        for j in range(G['nin']):
            ntr = int(rng.integers(1, 3))
            depth = float(np.exp(rng.uniform(math.log(100), math.log(2000)))) * 1e-6
            dur_h = float(rng.uniform(4, 20))
            dd = dur_h / 24
            ok = False
            for _ in range(50):
                ts = [float(rng.choice(tt))]
                if ntr == 2:
                    tb = ts[0] + float(rng.uniform(300, 900)) * (1 if rng.random() < 0.5 else -1)
                    if not np.any(np.abs(tt - tb) < 0.02):
                        continue
                    ts = sorted(ts + [tb])
                good = all(np.sum(np.abs(tt - c) <= dd / 2) >= 0.75 * dd / S.CAD for c in ts)
                good &= not any(a - 0.25 - dd <= c <= b + 0.25 + dd for a, b in gl for c in ts)
                good &= not any(S.mask_known(np.array(ts), sig, ttv=dd + S.EDGE))
                if good:
                    ok = True
                    break
            if not ok:
                continue
            inj = lambda t, ts=ts: np.prod([trap(t, c, dd, depth) for c in ts], axis=0)
            tgi, ri, evi = F.star_events(p, sig, gl, inject=inj, nmax=None)
            hit = lambda e: any(abs(e['t'] - c) < max(0.5, dd) for c in ts)
            info = dict(inj_id=f'{kic}_{j}', ntr=ntr, inj_depth=round(depth * 1e6, 1), inj_dur=round(dur_h, 2),
                        inj_t=[round(c, 4) for c in ts])
            rows = _rows(kic, 'inj', 1, tgi, ri, evi, F.inject_grid(g, inj), extra=info, keep=hit)
            for r_ in rows:   # which injected transit this event matched
                r_['match'] = int(np.argmin([abs(r_['t'] - c) for c in ts]))
            if not rows:
                out.append(dict(kic=kic, kind='inj_miss', label=1, **info))
            out += rows
    except Exception as e:  # one bad star must not stop the run
        print(kic, 'error', type(e).__name__, e, file=sys.stderr)
    return out


def events_stage(lcdir, known, glitch, stars, kicf, out, nin=3, workers=2, shared=None):
    kics = [int(x) for x in open(kicf).read().split()]
    done = set()
    if os.path.exists(out):
        with open(out) as f:
            for line in f:
                try:
                    done.add(json.loads(line)['kic'])
                except Exception:
                    pass
    todo = [k for k in kics if k not in done]
    with Pool(workers, _init, (lcdir, known, glitch, stars, nin, shared)) as pool, open(out, 'a') as fo:
        for i, rows in enumerate(pool.imap_unordered(star_job, todo, chunksize=4)):
            for row in rows:
                fo.write(json.dumps(row) + '\n')
            fo.flush()
            if i % 50 == 0:
                print(i, len(todo), flush=True)


def load(path):
    with open(path) as f:
        return [json.loads(x) for x in f]


def X(rows):
    a = np.array([[np.nan if r.get(k) is None else r[k] for k in F.FEATS] for r in rows], float)
    j = F.FEATS.index('n_close')   # real/flipped rows see only the top events (<= 7 others); injected rows see all
    a[:, j] = np.minimum(a[:, j], 7.0)
    return a


def star_candidates(rows, score, thr1, thr2, sec=0.75):
    """Per star, events ranked by classifier score:
    double: the two best both score >= thr2, are >= 2 d apart, depths and durations within a factor 2, and every
            other event of the star has SES < sec x the weaker one's SES;
    single: otherwise, the best scores >= thr1 and every other event has SES < sec x its SES (as st_search)."""
    by = {}
    for r, s in zip(rows, score):
        by.setdefault(r['kic'], []).append((s, r))
    out = []
    for kic, lst in by.items():
        lst.sort(key=lambda x: -x[0])
        s1, a = lst[0]
        if len(lst) >= 2:
            s2, b = lst[1]
            rest = [r['ses'] for _, r in lst[2:]]
            if (s2 >= thr2 and abs(a['t'] - b['t']) >= 2.0
                    and max(a['depth_ppm'], b['depth_ppm']) <= 2 * min(a['depth_ppm'], b['depth_ppm'])
                    and max(a['dur_h'], b['dur_h']) <= 2 * min(a['dur_h'], b['dur_h'])
                    and all(x < sec * min(a['ses'], b['ses']) for x in rest)):
                out.append(dict(kic=kic, kind='double', t=[a['t'], b['t']], score=[s1, s2]))
                continue
        others = [r['ses'] for _, r in lst[1:]]
        if s1 >= thr1 and all(x < sec * a['ses'] for x in others):
            out.append(dict(kic=kic, kind='single', t=[a['t']], score=[s1]))
    return out


def add_nshare(rows, w=0.25):
    """nshare = number of other stars with an event within +-w d: flipped events against the flipped table,
    everything else against the real-curve table (the same rule for the candidate list and its control)."""
    tabs = {}
    for kind in ('real', 'flip'):
        lst = sorted((r['t'], r['kic']) for r in rows if r['kind'] == kind)
        tabs[kind] = (np.array([x[0] for x in lst]), np.array([x[1] for x in lst]))
    for r in rows:
        if 't' not in r:
            continue
        tt, kk = tabs['flip' if r['kind'] == 'flip' else 'real']
        lo, hi = np.searchsorted(tt, r['t'] - w), np.searchsorted(tt, r['t'] + w)
        r['nshare'] = float(len(set(kk[lo:hi].tolist()) - {r['kic']}))


def fit_stage(path, outdir, seed=1):
    from sklearn.ensemble import HistGradientBoostingClassifier
    os.makedirs(outdir, exist_ok=True)
    rows = load(path)
    add_nshare(rows)
    ev = [r for r in rows if r['kind'] in ('real', 'flip', 'glitch', 'inj')]
    kics = sorted({r['kic'] for r in rows})
    rng = np.random.default_rng(seed)
    test = set(rng.choice(kics, size=int(0.4 * len(kics)), replace=False).tolist())
    tr = [r for r in ev if r['kic'] not in test and r['label'] in (0, 1)]
    clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
                                         l2_regularization=1.0, random_state=seed)
    y = np.array([r['label'] for r in tr])
    w = np.where(y == 1, 1.0, (y == 1).sum() / max(1, (y == 0).sum()))   # balance the classes
    clf.fit(X(tr), y, sample_weight=w)
    te = [r for r in ev if r['kic'] in test]
    sc = clf.predict_proba(X(te))[:, 1]
    for r, s in zip(te, sc):
        r['score'] = float(s)
    # per-event AUC on held-out stars: injections vs flipped/glitch
    from sklearn.metrics import roc_auc_score
    lab = [(r['label'], r['score']) for r in te if r['label'] in (0, 1)]
    auc = roc_auc_score([a for a, _ in lab], [b for _, b in lab]) if lab else float('nan')
    rep = dict(n_train_events=len(tr), n_test_stars=len(test), auc_test=auc, thresholds=[])
    real = [r for r in te if r['kind'] == 'real']
    flip = [r for r in te if r['kind'] == 'flip']
    inj = [r for r in te if r['kind'] == 'inj']
    miss = [r for r in rows if r['kind'] == 'inj_miss' and r['kic'] in test]
    for thr in (0.5, 0.7, 0.8, 0.9, 0.95, 0.98):
        cr = star_candidates(real, [r['score'] for r in real], thr, thr)
        cf = star_candidates(flip, [r['score'] for r in flip], thr, thr)
        # injection completeness: an injection counts if every injected event is matched by a test event
        # scoring >= thr (per-event; the per-star candidate rule is checked on the real/flipped counts)
        hit = {}
        for r in inj:
            if r['score'] >= thr:
                hit.setdefault(r['inj_id'], set()).add(r['match'])
        info = {r['inj_id']: r for r in inj}
        info.update({r['inj_id']: r for r in miss})
        bins = {}
        for iid, r in info.items():
            ok = len(hit.get(iid, ())) >= r['ntr']   # every injected transit matched by its own event
            d = r['inj_depth']
            db = '100-250' if d < 250 else '250-500' if d < 500 else '500-1000' if d < 1000 else '1000-2000'
            bins.setdefault(db, []).append(ok)
        rep['thresholds'].append(dict(
            thr=thr, real_single=sum(c['kind'] == 'single' for c in cr), real_double=sum(c['kind'] == 'double' for c in cr),
            flip_single=sum(c['kind'] == 'single' for c in cf), flip_double=sum(c['kind'] == 'double' for c in cf),
            completeness={k: round(sum(v) / len(v), 3) for k, v in sorted(bins.items())}))
    imp = None
    try:
        from sklearn.inspection import permutation_importance
        lab_rows = [r for r in te if r['label'] in (0, 1)]
        pi = permutation_importance(clf, X(lab_rows), np.array([r['label'] for r in lab_rows]), n_repeats=3,
                                    random_state=seed, scoring='roc_auc')
        imp = sorted(zip(F.FEATS, pi.importances_mean.round(4).tolist()), key=lambda x: -x[1])
    except Exception as e:
        imp = str(e)
    rep['importance'] = imp
    json.dump(rep, open(os.path.join(outdir, 'report.json'), 'w'), indent=1)
    with open(os.path.join(outdir, 'test_scores.jsonl'), 'w') as fo:
        for r in te:
            fo.write(json.dumps(r) + '\n')
    import pickle
    pickle.dump(clf, open(os.path.join(outdir, 'model.pkl'), 'wb'))
    print(json.dumps({k: v for k, v in rep.items() if k != 'importance'}, indent=1))
    print('importance', imp)


if __name__ == '__main__':
    if sys.argv[1] == 'events':
        a = sys.argv[2:]
        events_stage(a[0], a[1], a[2], a[3], a[4], a[5], int(a[6]) if len(a) > 6 else 3,
                     int(a[7]) if len(a) > 7 else 2, a[8] if len(a) > 8 else None)
    elif sys.argv[1] == 'fit':
        fit_stage(sys.argv[2], sys.argv[3])
