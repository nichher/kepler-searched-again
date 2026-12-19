"""vetter v3 prototype (tools/analysis/vet_v3): events.py features and combine.py on synthetic light curves."""
import math, os, sys
import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'tools', 'analysis'))
sys.path.insert(0, os.path.join(ROOT, 'tools', 'analysis', 'vet_v3'))
import events as ev      # noqa: E402
import combine as cb     # noqa: E402
from vet_events import CAD  # noqa: E402


def make_lc(seed=1, nq=8, sigma=2e-4, heavy=0.0):
    rng = np.random.default_rng(seed)
    n = int(nq * 90 / CAD)
    t = 55000.0 + np.arange(n) * CAD
    qt = (np.arange(n) // (n // nq)).clip(0, nq - 1) + 1
    x = 1 + rng.normal(0, sigma, n)
    if heavy:
        k = rng.random(n) < heavy
        x[k] += rng.normal(0, 6 * sigma, k.sum())
    return dict(t=t, pdc=x.copy(), sap=x.copy(), q=np.zeros(n, int), qt=qt, crowd=np.ones(n))


def test_box_ses_unit_variance_and_sign():
    rng = np.random.default_rng(0)
    g = rng.normal(0, 1, 20000)
    s = ev.box_ses(g, 7)
    assert abs(np.nanstd(s) - 1) < 0.05
    g2 = np.zeros(100); g2[50:57] = -1.0
    assert ev.box_ses(g2, 7)[53] == pytest.approx(math.sqrt(7))
    g2[40:60] = np.nan
    assert np.isnan(ev.box_ses(g2, 7)[50])


def test_mixture_and_gaussianise():
    rng = np.random.default_rng(2)
    u = np.r_[rng.normal(0, 1, 9000), rng.normal(0, 4, 1000)]
    w, s1, s2 = ev.fit_mixture(u)
    assert 0.05 < w < 0.2 and 0.8 < s1 < 1.2 and 3 < s2 < 5
    assert ev.gaussianise(np.array([5.0]), w, s1, s2)[0] < 3.5          # a 5-sigma event on a heavy-tailed star counts for less
    assert ev.gaussianise(np.array([5.0, -5.0, 300.0]), 1e-6, 1.0, 1.05) == pytest.approx([5.0, -5.0, 300.0 / 1.05], rel=0.02)   # far tail: the wide component rules
    assert ev.fit_mixture(np.zeros(10)) == (0.0, 1.0, 1.0)


def test_marshall_shapes():
    rng = np.random.default_rng(3)
    tau = np.linspace(-3, 3, 90)
    noise = rng.normal(0, 1e-4, tau.size)
    box = np.where(np.abs(tau) < 0.5, -1e-3, 0.0)
    d, kind, d0 = ev.marshall_event(tau, box + noise)
    assert d > 10 and d0 > 10
    step = np.where(tau > 0.1, -1e-3, 0.0)
    d, kind, _ = ev.marshall_event(tau, step + noise)
    assert d < -10 and kind == 'step'
    spsd = np.where(tau > -0.2, -1e-3 * np.exp(-(tau + 0.2) / 1.5), 0.0)
    d, kind, _ = ev.marshall_event(tau, spsd + noise)
    assert d < -6 and kind == 'spsd'
    spike = np.zeros(tau.size); spike[45] = -2e-3
    d, kind, _ = ev.marshall_event(tau, spike + noise)
    assert d < 0 and kind == 'spike'


def test_planted_transit_scores_as_a_transit():
    lc = make_lc()
    P, ep, dur = 11.3, 55003.2, 4.0 / 24
    f = ev.event_features(ev.inject(lc, P, ep, dur, 6e-4), P, ep, dur)
    assert f['n_ev'] > 50 and f['mes'] > 20
    assert f['mes_drop1'] > 0.95 * f['mes'] and f['ses_max_frac'] < 0.4
    assert f['cmes'] == pytest.approx(f['mes'], rel=0.2)
    assert f['mes_phase_z'] > 10 and f['mes_nullmax_ratio'] > 3
    assert f['ms_art_share'] < 0.2 and f['ms_dbic_w'] > 0
    assert f['robust_ratio'] > 0.6
    f0 = ev.event_features(lc, P, ep, dur)
    assert abs(f0['mes']) < 4


def test_one_step_event_is_flagged():
    lc = make_lc(seed=5)
    P, ep, dur = 150.0, 55100.0, 6.0 / 24
    t = lc['t']
    k = (t > ep - 0.1 * dur) & (t < ep + 2.0)
    lc['pdc'] = lc['pdc'].copy(); lc['pdc'][k] -= 2e-3 * np.exp(-(t[k] - ep) / 0.6)    # one sudden drop with slow recovery
    f = ev.event_features(lc, P, ep, dur)
    assert f['n_ev'] >= 4
    assert f['ses_max_frac'] > 0.8                 # one event carries the detection
    assert f['mes_drop1'] < 3
    assert f['ms_dbic_min'] < -6 and f['ms_art_share'] > 0.5
    assert f['mes_clean'] < 3


def test_heavy_tails_lower_cmes():
    P, ep, dur = 40.0, 55010.0, 3.0 / 24
    a = ev.event_features(ev.inject(make_lc(seed=7), P, ep, dur, 5e-4), P, ep, dur)
    b = ev.event_features(ev.inject(make_lc(seed=7, heavy=0.05), P, ep, dur, 5e-4), P, ep, dur)
    assert b['ses_kurt'] > a['ses_kurt'] + 0.5
    assert b['cmes_ratio'] < a['cmes_ratio']


def test_instrument_features():
    lc = make_lc(seed=9)
    P, ep, dur = 372.5 / 2, 55050.0, 5.0 / 24
    lc['q'] = lc['q'].copy()
    j = np.argmin(np.abs(lc['t'] - ep)); lc['q'][j + 2] = 1024
    f = ev.event_features(lc, P, ep, dur)
    assert f['p_year_frac'] < 1e-6
    assert f['flag_frac'] > 0 and f['spsd_frac'] > 0
    lc['q'][:] = 0; lc['q'][j + 2] = 128            # a cosmic-ray flag alone does not count
    assert ev.event_features(lc, P, ep, dur)['flag_frac'] == 0


def test_few_cadences_reports_error():
    lc = make_lc(nq=1); lc = {k: v[:100] for k, v in lc.items()}
    assert ev.event_features(lc, 3.0, 55000.5, 0.1)['ev_err'] == 'few-cadences'


def _toy(n=600, seed=0):
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < 0.4).astype(float)
    rows = [dict(snr=float(np.exp(rng.normal(2.6 if v else 1.8, 0.4))), max_frac=float(np.clip(rng.normal(0.15 if v else 0.45, 0.15), 0, 1)),
                 n_tr=float(rng.integers(3, 60)), e_ses_kurt=float(abs(rng.normal(0.5 if v else 0.3, 0.5))), kic=int(i // 2)) for i, v in enumerate(y)]
    return rows, y


def test_fit_is_sign_constrained_and_monotone():
    rows, y = _toy()
    m = cb.fit(rows, y)
    spec = {f[0]: f[5] for f in cb.FEATURES}
    for f, c in zip(m['feats'], m['coef']):
        assert c * spec[f] >= 0
    # ses_kurt is higher for the positives in this toy: its expected sign is negative, so it must get zero weight
    assert m['coef'][m['feats'].index('ses_kurt')] == 0
    base = dict(snr=8.0, max_frac=0.3, n_tr=10.0, e_ses_kurt=1.0)
    p = [cb.predict(m, [dict(base, snr=s)])[0] for s in (4, 6, 9, 15, 40)]
    assert all(b >= a for a, b in zip(p, p[1:]))
    q = [cb.predict(m, [dict(base, max_frac=s)])[0] for s in (0.05, 0.3, 0.6, 0.9)]
    assert all(b <= a for a, b in zip(q, q[1:]))
    assert 0 < cb.predict(m, [dict()])[0] < 1      # all-missing row: imputed, finite


def test_cv_folds_keep_stars_together():
    rows, y = _toy()
    g = [r['kic'] for r in rows]
    f = cb.star_folds(g, 5)
    assert all(f[i] == f[i + 1] for i in range(0, len(g), 2))
    s = cb.cv_scores(rows, y, g)
    assert np.isfinite(s).all() and np.mean(s[y == 1]) > np.mean(s[y == 0]) + 0.2


def test_v3_verdict_modes():
    assert cb.v3_verdict('', 0.9, 0.5, 'gate') == (True, '')
    assert cb.v3_verdict('', 0.2, 0.5, 'gate') == (False, 'v3-score')
    assert cb.v3_verdict('one-event', 0.9, 0.5, 'gate')[0] is False
    assert cb.v3_verdict('one-event snr', 0.9, 0.5, 'full')[0] is True      # noise-type fails are left to the score
    assert cb.v3_verdict('secondary', 0.9, 0.5, 'full') == (False, 'secondary')
    assert cb.v3_verdict(float('nan'), 0.9, 0.5, 'gate')[0] is True


def test_gb_is_monotone():
    pytest.importorskip('sklearn')
    rows, y = _toy(1500, seed=4)
    m = cb.fit_gb(rows, y, feats=['snr', 'max_frac', 'n_tr', 'ses_kurt'])
    base = dict(snr=8.0, max_frac=0.3, n_tr=10.0, e_ses_kurt=1.0)
    p = [cb.predict(m, [dict(base, snr=s)])[0] for s in (4, 6, 9, 15, 40)]
    assert all(b >= a - 1e-12 for a, b in zip(p, p[1:])) and p[-1] > p[0] + 0.2
    q = [cb.predict(m, [dict(base, e_ses_kurt=s)])[0] for s in (0.0, 1.0, 3.0, 6.0)]
    assert all(b <= a + 1e-12 for a, b in zip(q, q[1:]))
    assert 0 <= cb.predict(m, [dict()])[0] <= 1


def test_gb_json_export_matches_sklearn():
    pytest.importorskip('sklearn')
    import json
    rows, y = _toy(1500, seed=5)
    m = cb.fit_gb(rows, y, feats=['snr', 'max_frac', 'n_tr', 'ses_kurt'])
    j = json.loads(json.dumps(cb.export_gb_json(m)))
    test = rows[:200] + [dict(snr=8.0)]   # last row: missing values
    assert np.allclose(cb.predict(m, test), cb.predict_gb_json(j, test), atol=1e-9)


def test_central_duration_ratio():
    # Sun-like star (1.408 g/cm3), 1 yr: the central transit lasts 13 h
    assert cb.dur_ratio_c(365.25, 13.0, 1.408) == pytest.approx(1.0)
    assert np.isnan(cb.dur_ratio_c(10.0, 3.0, float('nan')))
    X = cb.transform([dict(period_d=365.25, duration_h=26.0, dens_rho=1.408)], ['dur_excess'])
    assert X[0, 0] == pytest.approx(0.0, abs=1e-9)      # ratio 2 = middle of the log range 1..4
