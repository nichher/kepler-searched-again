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


def _rows(kic, kind, label, tg, r, ev, g, extra=None, keep=None, which=None):
    """Feature rows for the events in `which` (default: the scan's pool of `ev`, see top_pool); features such as
    n_close and ses_ratio2 are computed against the full event list `ev`, as st_scan.py does."""
    out = []
    for e in (top_pool(ev) if which is None else which):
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
        tg, r, ev = F.star_events(p, sig, gl, nmax=None)
        out += _rows(kic, 'real', -1, tg, r, ev, g)
        tg2, r2, ev2 = F.star_events(p, sig, gl, invert=True, nmax=None)
        fr = _rows(kic, 'flip', 0, tg2, r2, ev2, g)
        for r_ in fr:   # the raw SAP grid is not flipped: its depth has the opposite sign to the flipped PDC depth
            if r_.get('sap_pdc') is not None:
                r_['sap_pdc'] = -r_['sap_pdc']
        out += fr
        tg3, r3, ev3 = F.star_events(p, sig, [], nmax=None)
        ing = lambda e: any(a - 0.25 <= e['t'] <= b + 0.25 for a, b in gl)
        out += _rows(kic, 'glitch', 0, tg3, r3, ev3, g, which=top_pool([e for e in ev3 if ing(e)]))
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
                        inj_t=[round(c, 4) for c in ts], inj_pool=True)
            # the injected curve's whole scan pool (so completeness runs the candidate rule on the same events the
            # scan would score: kind 'inj' if the event matches an injected transit, else 'inj_bg', scored only),
            # plus matched events outside the pool (training positives, in_pool False)
            pool = top_pool(evi)
            inpool = {id(e) for e in pool}
            sel = pool + [e for e in evi if id(e) not in inpool and not e['edge'] and hit(e)]
            gi = F.inject_grid(g, inj)
            rows = []
            for e in sel:
                m = hit(e)
                rr = _rows(kic, 'inj' if m else 'inj_bg', 1 if m else -1, tgi, ri, evi, gi, extra=info, which=[e])
                for r_ in rr:
                    r_['in_pool'] = id(e) in inpool
                    if m:   # which injected transit this event matched
                        r_['match'] = int(np.argmin([abs(r_['t'] - c) for c in ts]))
                rows += rr
            if not any(r_['kind'] == 'inj' for r_ in rows):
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


NMAX = 8         # events per star (and kind) that are scored: the top NMAX by SES ...
SES_POOL = 5.0   # ... among the non-edge events with SES >= SES_POOL (what st_scan.py writes)


def top_pool(ev, nmax=NMAX, ses_min=SES_POOL):
    """The scan's per-star event pool: non-edge events with SES >= ses_min, the nmax highest SES. Rows without an
    'edge' key count as non-edge (st_scan.py writes only non-edge events)."""
    lst = [e for e in ev if not e.get('edge') and e.get('ses') is not None and e['ses'] >= ses_min]
    lst.sort(key=lambda e: -e['ses'])
    return lst[:nmax]


def event_pool(rows, nmax=NMAX, ses_min=SES_POOL):
    """top_pool() per (kic, kind): the one event selection used for candidate lists (scan and training stars),
    the flipped control and, per injection, the completeness test."""
    by = {}
    for r in rows:
        by.setdefault((r['kic'], r['kind']), []).append(r)
    out = []
    for lst in by.values():
        out += top_pool(lst, nmax, ses_min)
    return out


MODEL_FEATS = tuple(k for k in F.FEATS if k != 'nshare')   # nshare has another scale in a catalogue scan: post-cut


def X(rows, feats=F.FEATS):
    a = np.array([[np.nan if r.get(k) is None else r[k] for k in feats] for r in rows], float)
    if 'n_close' in feats:   # n_close counts the star's other events >= 0.75 SES; capped as for a top-8 list
        j = feats.index('n_close')
        a[:, j] = np.minimum(a[:, j], 7.0)
    return a


def Xm(rows):
    """Feature matrix of the production classifier (st_score.py): FEATS without nshare."""
    return X(rows, MODEL_FEATS)


def injection_pool(info, inj_rows, real_rows):
    """The event pool the scan would score on the injected light curve. New event files (info['inj_pool']) hold
    the injected curve's own pool (kinds inj/inj_bg, in_pool True). Older files hold only the matched events: then
    the pool is approximated by the star's real-curve events away from the injected transits plus the matched
    events, cut to the same top_pool (the real rows are themselves only a top-8 list, so a real event displaced by
    an injection near it cannot be replaced: approximate)."""
    if info.get('inj_pool'):
        return top_pool([r for r in inj_rows if r.get('in_pool', True)])
    ts, dd = info['inj_t'], info['inj_dur'] / 24
    near = lambda t: any(abs(t - c) < max(0.5, dd) for c in ts)
    return top_pool([e for e in real_rows if not near(e['t'])] + [r for r in inj_rows if r['kind'] == 'inj'])


def injection_recovered(info, pool, thr):
    """star_candidates() on the injected curve's pool returns a single (one injected transit) or double (two)
    whose times are the injected ones."""
    if not any(r['kind'] == 'inj' for r in pool):
        return False
    ts, dd = info['inj_t'], info['inj_dur'] / 24
    near = lambda t: any(abs(t - c) < max(0.5, dd) for c in ts)
    c = star_candidates(pool, [r['score'] for r in pool], thr, thr)
    if not c:
        return False
    c = c[0]
    return c['kind'] == ('double' if info['ntr'] == 2 else 'single') and all(near(t) for t in c['t'])


def dbin(d):
    return '100-250' if d < 250 else '250-500' if d < 500 else '500-1000' if d < 1000 else '1000-2000'


def pool_kind(rows):
    """'exact' if every injection of the table carries its own pool (inj_pool), 'approximate' if none does,
    'mixed' otherwise (then report the parts separately with completeness(..., part=...))."""
    f = [bool(r.get('inj_pool')) for r in rows if r['kind'] in ('inj', 'inj_bg', 'inj_miss')]
    return 'none' if not f else 'exact' if all(f) else 'approximate' if not any(f) else 'mixed'


def completeness(rows, thrs, kics=None, part=None):
    """Injection completeness through the candidate path: per injection, injection_pool() then
    injection_recovered(). rows: the event table with 'score' set on every real/inj/inj_bg row of the stars in
    `kics` (default all); part='exact' / 'approximate' keeps only injections with / without their own pool. Returns {thr: {bin: [fraction, n]}} with peak-depth, box-depth (0.9 x peak, the
    trapezoid's mean over its duration), duration and transit-count bins."""
    realby, injby, info = {}, {}, {}
    for r in rows:
        if kics is not None and r['kic'] not in kics:
            continue
        if r['kind'] == 'real':
            realby.setdefault(r['kic'], []).append(r)
        elif r['kind'] in ('inj', 'inj_bg'):
            injby.setdefault(r['inj_id'], []).append(r)
            info.setdefault(r['inj_id'], r)
        elif r['kind'] == 'inj_miss':
            info[r['inj_id']] = r
    if part is not None:
        info = {k: v for k, v in info.items() if bool(v.get('inj_pool')) == (part == 'exact')}
    out = {}
    pools = {iid: injection_pool(r, injby.get(iid, []), realby.get(r['kic'], [])) for iid, r in info.items()}
    for thr in thrs:
        bins = {}
        for iid, r in info.items():
            ok = injection_recovered(r, pools[iid], thr)
            d, u = r['inj_depth'], r['inj_dur']
            for key in ('all', dbin(d), 'box ' + dbin(0.9 * d), '4-8h' if u < 8 else '8-17h' if u < 17 else '17-20h',
                        f"ntr{r['ntr']}"):
                bins.setdefault(key, []).append(ok)
        out[thr] = {k: [round(sum(v) / len(v), 3), len(v)] for k, v in sorted(bins.items())}
    return out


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
    ev = [r for r in rows if r['kind'] in ('real', 'flip', 'glitch', 'inj', 'inj_bg')]
    kics = sorted({r['kic'] for r in rows})
    rng = np.random.default_rng(seed)
    test = set(rng.choice(kics, size=int(0.4 * len(kics)), replace=False).tolist())
    tr = [r for r in ev if r['kic'] not in test and r['label'] in (0, 1)]
    clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
                                         l2_regularization=1.0, random_state=seed)
    y = np.array([r['label'] for r in tr])
    w = np.where(y == 1, 1.0, (y == 1).sum() / max(1, (y == 0).sum()))   # balance the classes
    clf.fit(Xm(tr), y, sample_weight=w)
    te = [r for r in ev if r['kic'] in test]
    sc = clf.predict_proba(Xm(te))[:, 1]
    for r, s in zip(te, sc):
        r['score'] = float(s)
    # per-event AUC on held-out stars: injections vs flipped/glitch
    from sklearn.metrics import roc_auc_score
    lab = [(r['label'], r['score']) for r in te if r['label'] in (0, 1)]
    auc = roc_auc_score([a for a, _ in lab], [b for _, b in lab]) if lab else float('nan')
    rep = dict(n_train_events=len(tr), n_test_stars=len(test), auc_test=auc, thresholds=[])
    real = event_pool([r for r in te if r['kind'] == 'real'])
    flip = event_pool([r for r in te if r['kind'] == 'flip'])
    thrs = (0.5, 0.7, 0.8, 0.9, 0.95, 0.98)
    comp = completeness(rows, thrs, kics=test)   # the same candidate path as the real/flipped lists
    for thr in thrs:
        cr = star_candidates(real, [r['score'] for r in real], thr, thr)
        cf = star_candidates(flip, [r['score'] for r in flip], thr, thr)
        rep['thresholds'].append(dict(
            thr=thr, real_single=sum(c['kind'] == 'single' for c in cr), real_double=sum(c['kind'] == 'double' for c in cr),
            flip_single=sum(c['kind'] == 'single' for c in cf), flip_double=sum(c['kind'] == 'double' for c in cf),
            completeness=comp[thr]))
    imp = None
    try:
        from sklearn.inspection import permutation_importance
        lab_rows = [r for r in te if r['label'] in (0, 1)]
        pi = permutation_importance(clf, Xm(lab_rows), np.array([r['label'] for r in lab_rows]), n_repeats=3,
                                    random_state=seed, scoring='roc_auc')
        imp = sorted(zip(MODEL_FEATS, pi.importances_mean.round(4).tolist()), key=lambda x: -x[1])
    except Exception as e:
        imp = str(e)
    rep['importance'] = imp
    json.dump(rep, open(os.path.join(outdir, 'report.json'), 'w'), indent=1)
    with open(os.path.join(outdir, 'test_scores.jsonl'), 'w') as fo:
        for r in te:
            fo.write(json.dumps(r) + '\n')
    import pickle
    pickle.dump(clf, open(os.path.join(outdir, 'model.pkl'), 'wb'))
    # the stars this model was trained on: st_score.py must never use it to score them (same-star leakage)
    with open(os.path.join(outdir, 'model_train_kics.txt'), 'w') as fo:
        fo.write('\n'.join(str(k) for k in sorted({r['kic'] for r in tr})) + '\n')
    print(json.dumps({k: v for k, v in rep.items() if k != 'importance'}, indent=1))
    print('importance', imp)


if __name__ == '__main__':
    if sys.argv[1] == 'events':
        a = sys.argv[2:]
        events_stage(a[0], a[1], a[2], a[3], a[4], a[5], int(a[6]) if len(a) > 6 else 3,
                     int(a[7]) if len(a) > 7 else 2, a[8] if len(a) > 8 else None)
    elif sys.argv[1] == 'fit':
        fit_stage(sys.argv[2], sys.argv[3])
