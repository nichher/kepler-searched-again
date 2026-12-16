"""Synthetic checks of tools/analysis/tess_deep.py's numerical core (no network)."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import tess_deep as td

rng = np.random.default_rng(3)
P, T0, DUR = 24.2479, 55000.123, 4.5 / 24


def kepler(depth, noise=60e-6):
    t = np.arange(54964.0, 56424.0, 29.4244 / 1440)
    t = t[(t % 93) > 1.0]                                    # quarter gaps
    r = rng.normal(0, noise, t.size)
    ph = ((t - T0) / P + 0.5) % 1 - 0.5
    r[np.abs(ph * P) < DUR / 2] += depth
    return td.Series(t, r)


def tess(depth, noise, P_true=P, t_true=T0, sectors=(0, 1, 2, 3, 4, 5)):
    ts, ss = [], []
    for k, s in enumerate(sectors):
        a = 58680.0 + 365.25 * (k // 2) * 2 + 27.4 * (k % 2)
        t = np.arange(a, a + 26.0, 10 / 1440)
        t = t[np.abs(t - (a + 13)) > 0.6]                    # orbit gap
        ts.append(t); ss.append(np.full(t.size, s))
    t = np.concatenate(ts); s = np.concatenate(ss)
    r = rng.normal(0, noise, t.size)
    ph = ((t - t_true) / P_true + 0.5) % 1 - 0.5
    r[np.abs(ph * P_true) < DUR / 2] += depth
    return td.Series(t, r, s)


def prior_for(kser, depth):
    post = td.kepler_posterior(kser, P * (1 + 2e-6), T0 + 0.01, DUR)
    assert abs(post['P'] - P) < 5 * post['sig_P'] + 1e-5, (post['P'], post['sig_P'])
    assert abs(post['depth'] - depth) < 0.25 * depth, post['depth']
    pr = td.gaussian_prior_grid(post['P'], post['tref'], post['sig_P'], post['sig_t'], post['cov_tp'], 3000 / P, DUR)
    pr.update(P0=post['P'], t0=post['tref'], sig_P=post['sig_P'], lost=False)
    return post, pr


def test_backs_and_rules_out():
    depth = 400e-6
    kser = kepler(depth)
    post, pr = prior_for(kser, depth)
    print('kepler refit', post['P'], post['sig_P'], post['sig_t'] * 24, post['depth'] * 1e6, post['snr'])
    for tdepth, want in ((depth, 'backs'), (0.0, 'rules out')):
        ts = tess(tdepth, 600e-6)
        noise, cad = td.sector_noise(ts, DUR, td.windows_mask(ts.t, post['P'], post['tref'], post['sig_P'], post['sig_t'], DUR),
                                     np.random.default_rng(0))
        a = td.analyse_periodic(ts, pr, DUR, post['depth'], noise, cad, np.random.default_rng(1), n_inj=8, n_null=49)
        print(tdepth, a['label'], a['note'], a['n_cov'], round(a['snr_exp'], 1))
        assert a['label'] == want, (want, a['label'], a['note'])
        if want == 'rules out':
            assert a['depth_limit'] < depth, a['depth_limit']


def test_cant_test_shallow():
    depth = 60e-6
    kser = kepler(depth, noise=20e-6)
    post, pr = prior_for(kser, depth)
    ts = tess(depth, 3000e-6)
    noise, cad = td.sector_noise(ts, DUR, None, np.random.default_rng(0))
    a = td.analyse_periodic(ts, pr, DUR, post['depth'], noise, cad, np.random.default_rng(1), n_inj=5, n_null=10)
    assert a['label'] == "can't test", a


def test_wrong_ephemeris_is_not_backed():
    """A real TESS dip at a different phase must not count as backing the Kepler ephemeris."""
    depth = 400e-6
    kser = kepler(depth)
    post, pr = prior_for(kser, depth)
    ts = tess(depth, 600e-6, t_true=T0 + 7.3)
    noise, cad = td.sector_noise(ts, DUR, None, np.random.default_rng(0))
    a = td.analyse_periodic(ts, pr, DUR, post['depth'], noise, cad, np.random.default_rng(1), n_inj=5, n_null=20)
    assert a['label'] != 'backs', a['note']


def test_log_bf_and_limit():
    d = np.array([0.0]); e = np.array([1e-4]); w = np.array([1.0])
    assert td.log_bf(d, e, w, 5e-4) < -math.log(100)
    lim = td.depth_limit(d, e, w)
    assert 2.5e-4 < lim < 3.5e-4, lim                       # sqrt(2 ln 100) * 1e-4 = 3.03e-4


def test_single_period_scan():
    t1, dur, depth = 55990.74, 15 / 24, 1150e-6
    kt = np.arange(54964.0, 56424.0, 29.4244 / 1440)
    kser = td.Series(kt, rng.normal(0, 100e-6, kt.size) + np.where(np.abs(kt - t1) < dur / 2, depth, 0))
    ts = tess(0.0, 300e-6, sectors=(0, 1, 2, 3))
    noise, cad = td.sector_noise(ts, dur, None, np.random.default_rng(0))
    out, Ps, cls, lbf = td.analyse_single(ts, kser, t1, dur, depth, 434, 1400, noise, cad, 100e-6)
    assert out['frac_kepler_excluded'] > 0.5                # Kepler data rule out most periods < ~1460 d
    assert out['frac_tess_supported'] == 0


def test_detrend_keeps_masked_transit():
    t = np.arange(0, 13, 2 / 1440)
    f = 1 + 0.002 * np.sin(t / 2) + rng.normal(0, 2e-4, t.size)
    m = np.abs(t - 6.0) < 0.1
    f[m] -= 1e-3
    out = td.detrend(t, f, np.abs(t - 6.0) < 0.3, 0.2)
    assert abs((1 - out[m].mean()) - 1e-3) < 2e-4


def test_uneven_depths_keep_timing():
    """Per-transit depths that disagree (spots, systematics) must not inflate the timing error by sqrt(chi2r)."""
    t = np.arange(54964.0, 56424.0, 29.4244 / 1440)
    r = rng.normal(0, 60e-6, t.size)
    n = np.round((t - T0) / P)
    ph = t - (T0 + n * P)
    amp = 400e-6 * (1 + 0.6 * np.sin(n))                      # depths vary by +-60 % from transit to transit
    r[np.abs(ph) < DUR / 2] += amp[np.abs(ph) < DUR / 2]
    post = td.kepler_posterior(td.Series(t, r), P * (1 + 2e-6), T0 + 0.01, DUR)
    print('uneven: chi2r', round(post['chi2r'], 1), 'sig_t h', round(post['sig_t'] * 24, 3), 'sig_P', post['sig_P'])
    assert post['chi2r'] > 10
    assert post['sig_t'] * 24 < 0.5 and post['sig_P'] < 5e-4


def test_prepare_path_reprocesses_raw_flux():
    """Nulls and injections rebuilt from raw products (variability + detrending) give the right verdicts."""
    depth = 400e-6
    kser = kepler(depth)
    post, pr = prior_for(kser, depth)
    for tdepth, want in ((depth, 'backs'), (0.0, 'rules out')):
        ts = tess(tdepth, 600e-6)
        products = {}
        for s in np.unique(ts.sec):
            m = ts.sec == s
            t = ts.t[m]
            f = (1 - ts.r[m]) * (1 + 0.003 * np.sin(2 * np.pi * t / 3.1))
            products[int(s)] = [('FFI r1.5', t, f, None, 1.0)]
        mask_fn = lambda t, offset=0.0: td.windows_mask(t, post['P'], post['tref'] + offset, post['sig_P'],
                                                        post['sig_t'], DUR, cov_tp=post['cov_tp'])
        g = np.random.default_rng(5)
        tser, table, choice = td.build_tess(products, mask_fn, DUR, post['depth'], g, None, period=post['P'])

        def prepare(offset=0.0, event=None):
            s2, _, _ = td.build_tess(products, lambda t: mask_fn(t, offset), DUR, post['depth'], g, None,
                                     period=post['P'], event=event, choice=choice)
            nz, cz = td.sector_noise(s2, DUR, mask_fn(s2.t, offset), g, period=post['P'])
            return s2, nz, cz
        noise, cad = td.sector_noise(tser, DUR, mask_fn(tser.t), g, period=post['P'])
        a = td.analyse_periodic(tser, pr, DUR, post['depth'], noise, cad, np.random.default_rng(1), n_inj=6,
                                n_null=49, prepare=prepare)
        print('prepare', tdepth, a['label'], a['note'])
        assert a['label'] == want, (want, a['note'])


def test_short_period_noise_defined():
    """At P < 2 d every baseline window touches a protected window; the noise must still be measured."""
    Ps, dur = 0.8375, 1.8 / 24
    ts = tess(0.0, 300e-6)
    m = td.windows_mask(ts.t, Ps, T0, 1e-7, 0.002, dur)
    noise, cad = td.sector_noise(ts, dur, m, np.random.default_rng(0), period=Ps)
    assert all(np.isfinite(v) for v in noise.values()), noise


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_'):
            v(); print('ok', k)
