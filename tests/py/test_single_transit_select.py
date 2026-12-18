"""Single-transit detector: one event selection for candidates, control and completeness; no same-star leakage in
scan scoring; known-signal epochs in BKJD. Synthetic only (numpy + scipy; no sklearn, no network).
Run: python3 -m pytest -q tests/py/test_single_transit_select.py"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'tools', 'analysis', 'single_transit'))
import st_search as S  # noqa: E402
import st_train as T  # noqa: E402
import st_score as SC  # noqa: E402


def ev(kic, t, ses, score, kind='real', **kw):
    r = dict(kic=kic, kind=kind, t=float(t), ses=float(ses), depth_ppm=500.0, dur_h=8.0, score=float(score))
    r.update(kw)
    return r


# ---- finding: training kept the top-8 SES events, the scan every SES >= 5 event ------------------------------------
def reviewer_rows():
    """Top-8 by SES: (SES 10, score .99) and 7 x (SES 5, score .5); a ninth event (SES 5, score 1.0) ranks 9th by SES
    (equal SES, later in the list)."""
    rows = [ev(1, 100, 10, 0.99)] + [ev(1, 200 + 10 * i, 5, 0.5) for i in range(7)] + [ev(1, 400, 5, 1.0)]
    return rows


def test_reviewer_counterexample_pool_decides():
    rows = reviewer_rows()
    top8 = rows[:8]
    c8 = T.star_candidates(top8, [r['score'] for r in top8], 0.98, 0.98)
    call = T.star_candidates(rows, [r['score'] for r in rows], 0.98, 0.98)
    # on the top-8 list the SES-10 event is a single; on the full list the best-scored event (SES 5) has a
    # louder neighbour (10 >= 0.75 x 5) and nothing is returned: the event pool changes the answer
    assert [c['t'] for c in c8] == [[100.0]]
    assert call == []


def test_one_pool_for_scan_training_and_injections():
    rows = reviewer_rows()
    pool = T.top_pool(rows)
    assert len(pool) == T.NMAX and pool[0]['ses'] == 10
    assert all(r['t'] != 400 for r in pool)          # the 9th event is not scored, in the scan or anywhere else
    # event_pool groups by star and kind and drops SES < 5 and edge events
    more = rows + [ev(1, 500, 4.9, 1.0), ev(1, 600, 20, 1.0, edge=True), ev(2, 50, 6, 0.99, kind='flip')]
    p = T.event_pool(more)
    assert {(r['kic'], r['kind']) for r in p} == {(1, 'real'), (2, 'flip')}
    assert not any(r['ses'] < T.SES_POOL or r.get('edge') for r in p)
    # st_score's streaming scan reader keeps exactly the same pool
    import json, tempfile
    with tempfile.NamedTemporaryFile('w', suffix='.jsonl', delete=False) as f:
        for r in more:
            if not r.get('edge'):
                f.write(json.dumps({k: v for k, v in r.items() if k != 'score'}) + '\n')
    sc, n = SC.load_scan(f.name, set())
    os.remove(f.name)
    key = lambda r: (r['kic'], r['kind'], r['t'])
    assert sorted(map(key, sc)) == sorted(map(key, p)) and n == 2


def test_completeness_uses_candidate_rule_on_the_scan_pool():
    info = dict(kic=1, inj_id='1_0', ntr=1, inj_depth=800.0, inj_dur=8.0, inj_t=[400.0], inj_pool=True)
    # injected curve: the injected transit is the 9th by SES; a louder background event (SES 10) is in the pool
    bg = [ev(1, 100, 10, 0.99, kind='inj_bg', in_pool=True, **{k: info[k] for k in ('inj_id',)})]
    bg += [ev(1, 200 + 10 * i, 5, 0.5, kind='inj_bg', in_pool=True, inj_id='1_0') for i in range(7)]
    hit = ev(1, 400, 5, 1.0, kind='inj', in_pool=False, inj_id='1_0', match=0)
    pool = T.injection_pool(info, bg + [hit], [])
    assert all(r['kind'] == 'inj_bg' for r in pool)
    assert not T.injection_recovered(info, pool, 0.98)      # a per-event test (score >= thr) would say recovered
    # the same injection as the loudest event of the pool is recovered
    hit2 = dict(hit, ses=12.0, in_pool=True)
    pool2 = T.injection_pool(info, bg[1:] + [hit2], [])
    assert T.injection_recovered(info, pool2, 0.98)
    # completeness() runs that path per injection
    rows = bg + [hit] + [dict(info, kind='inj_miss', label=1)]
    out = T.completeness(rows, [0.98])
    assert out[0.98]['all'] == [0.0, 1]


def test_completeness_fallback_for_old_event_files():
    info = dict(kic=1, inj_id='1_0', ntr=2, inj_depth=1500.0, inj_dur=10.0, inj_t=[300.0, 900.0])
    real = [ev(1, 300.2, 7, 0.3), ev(1, 50, 5.5, 0.2)]   # the first one lies under the injected transit: dropped
    inj = [ev(1, 300, 15, 0.99, kind='inj', inj_id='1_0', match=0), ev(1, 900, 14, 0.99, kind='inj', inj_id='1_0', match=1)]
    pool = T.injection_pool(info, inj, real)
    assert sorted(r['t'] for r in pool) == [50, 300, 900]
    assert T.injection_recovered(info, pool, 0.98)


# ---- finding: scan scoring must never use a model trained on the scored star -----------------------------------------
class StubClf:
    """Records the stars it was trained on; scores 0.99 for every event."""
    fitted = []

    def __init__(self, seed=0):
        self.kics = None

    def fit(self, X, y, sample_weight=None):
        StubClf.fitted.append(self)

    def predict_proba(self, X):
        return np.tile([0.01, 0.99], (len(X), 1))


def scan_and_train():
    tr = [dict(kic=k, kind=kind, label=lab, t=10.0 * i, ses=6.0, depth_ppm=300.0, dur_h=6.0)
          for i, (k, kind, lab) in enumerate([(k, kd, lb) for k in (11, 12, 13, 14, 15)
                                               for kd, lb in (('flip', 0), ('inj', 1))])]
    scan = [ev(k, 100, 8, 0, kind=kd) for k in (11, 12, 21, 22) for kd in ('real', 'flip')]
    for r in scan:
        del r['score']
    return tr, scan


def test_scored_stars_disjoint_from_training_stars_default():
    tr, scan = scan_and_train()
    used = SC.score_events(tr, scan, oof=0, factory=StubClf)
    scored = {r['kic'] for r in scan if 'score' in r}
    assert scored == {21, 22}
    assert not (scored & used['all'])                       # train ∩ scored = ∅


def test_training_stars_scored_out_of_fold():
    tr, scan = scan_and_train()
    used = SC.score_events(tr, scan, oof=5, factory=StubClf)
    assert {r['kic'] for r in scan if 'score' in r} == {11, 12, 21, 22}
    for r in scan:
        assert r['kic'] not in used[r['model']]               # each star scored by a model that never saw it
        assert (r['model'] == 'all') == (r['kic'] not in used['all'])


def test_check_disjoint_catches_leakage():
    used = {'all': {11, 12}}
    rows = [dict(kic=11, score=0.9, model='all')]
    try:
        SC.check_disjoint(rows, used)
    except AssertionError:
        return
    raise AssertionError('leak not detected')


# ---- finding: known-signal epochs in raw BJD were used as BKJD ----------------------------------------------------
def write_known(tmp_path, rows):
    p = os.path.join(str(tmp_path), 'known.csv')
    with open(p, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['source', 'kic', 'label', 'disposition', 'period_d', 'epoch_bkjd', 'duration_h'])
        w.writerows(rows)
    return p


def test_bjd_epoch_masks_bkjd_light_curve(tmp_path):
    p = write_known(tmp_path, [['PSCOMP', 1, 'x b', 'CONFIRMED', 2, 2455008.95561, 4]])
    sig = S.load_known(p)[1]
    assert abs(sig[0][1] - 175.95561) < 1e-6
    t = np.array([175.95561, 175.95561 + 2 * 50, 176.95561])
    assert S.mask_known(t, sig).tolist() == [True, True, False]


def test_epoch_conversions_and_range(tmp_path):
    assert abs(S.to_bkjd(55000.027476) - 167.027476) < 1e-6       # Kirk 2016 BJD - 2400000
    assert abs(S.to_bkjd(170.53875) - 170.53875) < 1e-12          # already BKJD
    assert S.to_bkjd(5008.95561) is None                          # BJD - 2450000: ambiguous, rejected
    assert S.to_bkjd(-49332.573116) is None
    p = write_known(tmp_path, [['EB_Kirk2016', 2, 'morph 0.3', '', 3.8, -49332.573116, ''],
                               ['KOI', 3, 'K1.01', 'CONFIRMED', 10, 2455010.0, 3]])
    k = S.load_known(p)
    assert 2 not in k and abs(k[3][0][1] - 177.0) < 1e-9
    assert S.eb_stars(p) == {2}                                    # EB stars are still dropped from the lists


def test_build_known_converts_raw_epochs(tmp_path):
    import gzip
    import build_known as B
    raw = str(tmp_path)
    open(os.path.join(raw, 'cumulative_all.csv'), 'w').write(
        'kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_period,koi_time0bk,koi_duration,koi_depth,koi_prad\n'
        '1,"K00001.01","Kepler-1 b","CONFIRMED","CANDIDATE",9.0,170.5,3.0,600,2\n')
    for tab in ('q1_q16_tce.csv', 'q1_q17_dr24_tce.csv', 'q1_q17_dr25_tce.csv'):
        open(os.path.join(raw, tab), 'w').write('kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth,tce_max_mult_ev\n'
                                                 '1,1,9.0,170.5,3.0,600,10\n')
    open(os.path.join(raw, 'pscomppars_kepler.csv'), 'w').write(
        'pl_name,hostname,pl_orbper,pl_tranmid,pl_trandur,disc_year\n'
        '"Kepler-1 b","Kepler-1",9.0,2455003.5,3.0,2010\n'          # already KOI K00001.01
        '"Kepler-1 c","Kepler-1",2,2455008.95561,4,2020\n'
        '"KIC 5 b","KIC 5",800,2455200.0,,2016\n'
        '"Kepler-1 d","Kepler-1",30,,3,2020\n')                       # no epoch: skipped
    open(os.path.join(raw, 'kirk2016_ebs.tsv'), 'w').write(
        '#INFO\nrecno\tKIC\tPer\tBJD0\tMorph\n \t \td\td\t \n---\t---\t---\t---\t---\n'
        '1\t00000007\t1.5\t55000.027476\t0.99\n2\t00000008\t2.0\t\t0.5\n\nrecno\tKIC\tPer\n \t \td\n---\t---\t---\n3\t00000009\t4.0\n')
    out = os.path.join(raw, 'known.csv.gz')
    sys.argv = ['build_known.py', raw, out]
    B.main()
    rows = list(csv.DictReader(gzip.open(out, 'rt')))
    ps = [r for r in rows if r['source'] == 'PSCOMP']
    assert [r['label'] for r in ps] == ['Kepler-1 c', 'KIC 5 b']
    assert abs(float(ps[0]['epoch_bkjd']) - 175.95561) < 1e-6 and abs(float(ps[1]['epoch_bkjd']) - 367.0) < 1e-6
    eb = [r for r in rows if r['source'] == 'EB_Kirk2016']
    assert [int(r['kic']) for r in eb] == [7, 8, 9] and abs(float(eb[0]['epoch_bkjd']) - 167.027476) < 1e-6
    assert eb[1]['epoch_bkjd'] == '' and eb[2]['epoch_bkjd'] == ''
    k = S.load_known(_gunzip(out))
    assert S.mask_known(np.array([175.95561]), k[1]).tolist() == [True]


def _gunzip(p):
    import gzip
    q = p[:-3]
    open(q, 'w').write(gzip.open(p, 'rt').read())
    return q


def test_pool_kind_requires_every_injection():
    a = dict(kic=1, kind='inj', inj_id='a', inj_pool=True)
    b = dict(kic=1, kind='inj_miss', inj_id='b')
    assert T.pool_kind([a]) == 'exact'
    assert T.pool_kind([b]) == 'approximate'
    assert T.pool_kind([a, b]) == 'mixed'
    ia = dict(kic=1, inj_id='a', ntr=1, inj_depth=800.0, inj_dur=8.0, inj_t=[400.0], inj_pool=True)
    ib = dict(kic=1, inj_id='b', ntr=1, inj_depth=800.0, inj_dur=8.0, inj_t=[400.0])
    rows = [dict(ia, kind='inj', t=400.0, ses=9.0, depth_ppm=800.0, dur_h=8.0, score=0.99, in_pool=True, match=0),
            dict(ib, kind='inj_miss', label=1)]
    assert T.completeness(rows, [0.9], part='exact')[0.9]['all'] == [1.0, 1]
    assert T.completeness(rows, [0.9], part='approximate')[0.9]['all'] == [0.0, 1]


def _sps_lc(flag_bit, flag_at):
    cad = S.CAD
    t = 100.0 + np.arange(int(20 / cad)) * cad
    q = np.zeros(t.size, int)
    if flag_at is not None:
        q[np.argmin(np.abs(t - flag_at))] = flag_bit
    return t, q, np.ones(t.size, int)


def test_spsd_veto_inputs():
    import st_vet as V
    t0, dur = 110.0, 6.0
    ing, egr = t0 - dur / 48, t0 + dur / 48
    t, q, quarter = _sps_lc(0, None)
    f = np.ones(t.size); f[np.abs(t - t0) <= dur / 48] -= 1e-3
    o = V.spsd_checks(dict(time=t, qual=q, quarter=quarter, pdc=f), t0, dur)
    assert not o['spsd_edge'] and o['cr128_edge'] == 0 and abs(o['noegress_frac']) < 0.1
    # SPSD: bit 1024 at the cadence just before the ingress, step that does not recover within 3 d
    f2 = np.where(t >= ing, 1 - 1e-3 * np.exp(-(t - ing) / 10.0), 1.0)
    t, q2, quarter = _sps_lc(1024, ing - S.CAD)
    o2 = V.spsd_checks(dict(time=t, qual=q2, quarter=quarter, pdc=f2), t0, dur)
    assert o2['spsd_edge'] and o2['noegress_frac'] > 0.5


def test_spsd_bit1024_edge_windows_and_other_bits():
    import st_vet as V
    t0, dur = 110.0, 6.0
    ing, egr = t0 - dur / 48, t0 + dur / 48
    for at, expect in ((ing - S.CAD, True), (ing, True), (egr + S.CAD, True), (t0, False), (ing - 3.0, False)):
        t, q, quarter = _sps_lc(1024, at)
        o = V.spsd_checks(dict(time=t, qual=q, quarter=quarter, pdc=np.ones(t.size)), t0, dur)
        assert o['spsd_edge'] is expect, at
    # the mid-event flag is inside the event but not at an edge
    t, q, quarter = _sps_lc(1024, t0)
    o = V.spsd_checks(dict(time=t, qual=q, quarter=quarter, pdc=np.ones(t.size)), t0, dur)
    assert o['spsd_in_event'] and not o['spsd_edge']
    # 128 (cosmic ray) and 2048 (impulsive outlier) are not SPSD: no hard-veto input, 128 is counted for the down-weight
    for bit in (128, 2048):
        t, q, quarter = _sps_lc(bit, ing)
        o = V.spsd_checks(dict(time=t, qual=q, quarter=quarter, pdc=np.ones(t.size)), t0, dur)
        assert not o['spsd_edge']
        assert o['cr128_edge'] == (1 if bit == 128 else 0) and o['imp2048_edge'] == (1 if bit == 2048 else 0)


def test_verdict_hard_veto_1024_downweight_128(tmp_path):
    import json, subprocess
    base = dict(t=1.0, score=0.99, depth_ppm=500.0, dur_h=6.0, shape=dict(snr=9.0, tau_frac=0.1), p_min_d=100.0,
                sap_depth_ppm=500.0, n_scored_events_same_time=1, momentum_dump_in_event=False, flag_in_event=0,
                dist_gap_d=10.0, noegress_frac=0.0)
    evs = [dict(base, spsd_edge=False, cr128_edge=0), dict(base, spsd_edge=True, cr128_edge=0),
           dict(base, spsd_edge=False, cr128_edge=2)]
    vet = tmp_path / 'v.json'; json.dump([dict(kic=1, kind='x', events=evs, kepmag=12)], open(vet, 'w'))
    lit = tmp_path / 'l.json'; json.dump({}, open(lit, 'w'))
    out = tmp_path / 'o.json'
    ver = os.path.join(HERE, '..', '..', 'tools', 'analysis', 'single_transit', 'st_verdict.py')
    subprocess.run([sys.executable, '-I', ver, str(vet), str(lit), str(out)], check=True, capture_output=True)
    r = json.load(open(out))
    assert [o['passes'] for o in r] == [True, False, True]
    assert 'SPSD flag (bit 1024) in ingress/egress window' in r[1]['fail']
    assert [o['weight'] for o in r] == [1.0, 1.0, 0.5]


def test_spsd_noegress_ignores_slow_trend():
    import st_vet as V
    t = 100.0 + np.arange(int(20 / S.CAD)) * S.CAD
    t0, dur = 110.0, 6.0
    f = 1 - 2e-4 * (t - 100.0)          # slow downward trend: 0.6 ppt over the 3 d after egress
    f[np.abs(t - t0) <= dur / 48] -= 1e-3
    o = V.spsd_checks(dict(time=t, qual=np.zeros(t.size, int), quarter=np.ones(t.size, int), pdc=f), t0, dur)
    assert o['noegress_frac'] < 0.2
