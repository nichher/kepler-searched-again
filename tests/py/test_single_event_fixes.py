"""Review fixes (MAI-2, 2026-12-17) for weird_score.py and tools/analysis/single_event/."""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
AN = os.path.join(HERE, '..', '..', 'tools', 'analysis')
sys.path.insert(0, AN); sys.path.insert(0, os.path.join(AN, 'single_event'))
from mask_util import Mask, merge_intervals
import weird_score as ws
import stage1, stage2, inject
from weird_features import features


def test_mask_nested_and_overlapping():
    m = Mask([(0, 10), (1, 2), (20, 30), (25, 40)])
    assert m.ivals == [(0.0, 10.0), (20.0, 40.0)]
    assert m(5) and m(35) and m(10) and not m(15) and not m(-1) and not m(41)   # 5 was missed with [1,2] nested in [0,10]
    assert not Mask()(5)


def test_top_share_is_exposure_independent():
    # one flagged strongest event: same share whether the star stores 1 event or 10
    assert ws.top_share([True]) == ws.top_share([True] + [False] * 9) >= 0.5
    assert ws.top_share([False, True, True]) < 0.5 and ws.top_share([]) == 0


def test_early_test_uses_the_stars_own_span():
    assert ws.early_pvalue(2, 2, 2000) == 1.0            # Q0/Q1-only star: events there are expected
    assert ws.early_pvalue(2, 4, 60000) < 0.01           # full-length star with half its events in Q0/Q1
    assert ws.early_pvalue(1, 10, 60000) > 0.01


def _row(kic, brt, n_brt, per_frac=0.1, noise=100.0):
    return dict(kic=str(kic), brt_top=brt, dip_top='', n_brt=str(n_brt), n_dip='0', per_frac=str(per_frac), noise_ppm=str(noise), n_good='60000')


def test_stage1_population_and_competition():
    rows = [_row(1, '500.00:50.0:0.50:0.00', 1)] + [_row(100 + i, '700.00:20.0:0.30:0.00', 1) for i in range(40)]
    pop = stage1.Population(rows); mk = Mask([(900, 901)])
    assert stage1.star_select(rows[0], 'brt', mk, pop)[1] == 'ok'
    assert stage1.star_select(rows[1], 'brt', mk, pop)[1] == 'shared'          # 39 other stars at the same time
    busy = _row(2, '500.00:50.0:0.50:0.00;600.00:30.0:0.50:0.00', 2)
    assert stage1.star_select(busy, 'brt', mk, pop)[1] == 'not-single'         # second event > 40% as strong
    many = _row(3, '500.00:50.0:0.50:0.00', 6)
    assert stage1.star_select(many, 'brt', mk, pop)[1] == 'not-single'         # > 4 brightenings over the mission


def _full_mission_star(red_amp, seed=1):
    rng = np.random.default_rng(seed)
    n = 40000; t = 130 + np.arange(n) * 0.0204336
    phi = np.exp(-0.0204336 / 0.3); e = rng.normal(0, 5e-4 * np.sqrt(1 - phi ** 2), n); red = np.zeros(n)
    for i in range(1, n): red[i] = phi * red[i - 1] + e[i]
    f = 1 + rng.normal(0, 1e-4, n) + red_amp * red
    return t, f, np.minimum(((t - 130) // 90).astype(int) + 1, 17).astype(np.int32)


def _measured_sig(red_amp, tmp_path):
    """Significance production feature extraction gives an injected 30-sigma (white noise) event on a full-mission light curve."""
    t, f, qtr = _full_mission_star(red_amp)
    m = inject.paczynski(t, 500.0, 0.5, 0.3, 30, 1e-4)
    p = str(tmp_path / '12345.npz')
    np.savez(p, time=t, pdc=f * m, sap=f * m, qual=np.zeros(t.size, np.int64), quarter=qtr)
    r = features(p)
    return [e for e in stage1.toks(r['brt_top']) if abs(e[0] - 500.0) < 0.3][0][1], r


def test_injection_uses_production_full_mission_significance(tmp_path):
    # quiet star: the measured significance is the injected S/N; star with 5x red-noise scatter: production divides by the
    # full-mission residual scatter, so the same injection is far less significant (the old noise_ppm rescaling kept ~30)
    quiet, _ = _measured_sig(0.0, tmp_path)
    noisy, row = _measured_sig(1.0, tmp_path)
    assert quiet > 25 and noisy < 0.4 * 30, (quiet, noisy)
    # and it is the row production would store, so star_select judges exactly it
    assert not hasattr(inject, 'merged_row')
    o, why = stage1.star_select(row, 'brt', Mask(), stage1.Population([row]))
    assert o is None or abs(o['sig'] - noisy) < 1e-9


def test_quarter_slice_matches_qfetch():
    t = np.linspace(130, 1590, 3000); q = np.repeat(np.arange(0, 18), 3000 // 18 + 1)[:3000].astype(np.int32)
    z = dict(time=t, pdc=t, sap=t, qual=np.zeros(3000, np.int64), quarter=q)
    s = inject.quarter_slice(z, 540.0)
    assert set(s['quarter'].tolist()) == {6} and set(s) == {'time', 'pdc', 'sap', 'qual', 'quarter'}


def _lc(shape, seed=3):
    rng = np.random.default_rng(seed)
    t = 500 + np.arange(4000) * 0.0204336; s = 2e-4
    f = 1 + rng.normal(0, s, t.size) + shape(t - 540.0)
    return dict(time=t, pdc=f, sap=f.copy(), qual=np.zeros(t.size, np.int64), quarter=np.full(t.size, 5, np.int32))


class _Z(dict):
    files = property(lambda self: list(self))


def test_gaussian_and_box_are_not_microlensing():
    box = stage2.test(_Z(_lc(lambda x: 6e-3 * (np.abs(x) < 0.3))), 540.0, 1)
    assert box['dchi_pt'] < 0 and not stage2.credible(box)                     # the trapezoid fits better: rejected
    gau = stage2.test(_Z(_lc(lambda x: 6e-3 * np.exp(-0.5 * (x / 0.15) ** 2))), 540.0, 1)
    assert gau['dchi_pg'] < stage2.MARGIN and not stage2.credible(gau)
    u = lambda x: np.sqrt(0.3 ** 2 + (x / 0.3) ** 2)
    pac = stage2.test(_Z(_lc(lambda x: 3e-3 * ((u(x) ** 2 + 2) / (u(x) * np.sqrt(u(x) ** 2 + 4)) - 1))), 540.0, 1)
    assert pac['dchi_alt'] > stage2.MARGIN and pac['dbic_det'] > stage2.DBIC_MIN and stage2.credible(pac)


def test_null_is_refitted_and_penalised():
    o = stage2.test(_Z(_lc(lambda x: 0 * x)), 540.0, 1)                           # no event at all
    assert o['dbic_det'] < o['dchi_det'] and abs(o['dbic_det'] - (o['dchi_det'] - 4 * math.log(o['n']))) < 0.01
    assert o['dbic_det'] < stage2.DBIC_MIN


def test_shared_min_option_is_gone():
    assert '--shared-min' not in open(os.path.join(AN, 'weird_score.py')).read().split('"""', 2)[2]


def test_injection_cadences_are_productions(tmp_path):
    # a star whose every cadence carries the reaction-wheel flag 16 is kept by production clean(), so injection must sample it
    t, f, qtr = _full_mission_star(0.0)
    z = dict(time=t, pdc=f, sap=f, qual=np.full(t.size, 16, np.int64), quarter=qtr)
    from weird_features import clean
    assert len(clean(z)[0]) > 30000 and inject.clean is clean
