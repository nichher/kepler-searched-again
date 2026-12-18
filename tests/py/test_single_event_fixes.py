"""Review fixes (MAI-2, 2026-12-17) for weird_score.py and tools/analysis/single_event/."""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
AN = os.path.join(HERE, '..', '..', 'tools', 'analysis')
sys.path.insert(0, AN); sys.path.insert(0, os.path.join(AN, 'single_event'))
from mask_util import Mask, merge_intervals
import weird_score as ws
import stage1, stage2, inject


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


def test_injection_meets_full_mission_competition():
    # the injected event (30 sigma in its quarter) joins a full-mission row that already has four brightenings
    prod = _row(5, '300.00:9.0:0.20:0.00;400.00:9.0:0.20:0.00;800.00:9.0:0.20:0.00;900.00:9.0:0.20:0.00', 4)
    m = inject.merged_row(prod, (1000.0, 30.0, 0.5, 0.0), 100.0)
    pop = stage1.Population([prod])
    assert stage1.star_select(m, 'brt', Mask(), pop)[1] == 'not-single'        # n_brt 5 > 4: production rejects it
    quiet = _row(6, '', 0)
    o, why = stage1.star_select(inject.merged_row(quiet, (1000.0, 30.0, 0.5, 0.0), 200.0), 'brt', Mask(), stage1.Population([quiet]))
    assert why == 'ok' and abs(o['sig'] - 60.0) < 1e-6                           # strength rescaled to the full-mission noise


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
