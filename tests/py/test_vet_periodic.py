#!/usr/bin/env python3
"""vet_periodic on synthetic light curves (no network): a real 400 ppm transit passes, and the
centroid statistic is about 1 when the centroid is pure noise (it was ~sqrt(n_tr) too large)."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import vet_periodic as vp  # noqa: E402


def fake_lc(seed, depth=400e-6, P=5.0, ep=55000.3, dur_h=3.0, cen_shift=0.0, other=None, red=0.0):
    rng = np.random.default_rng(seed)
    t = np.concatenate([55000 + 93 * q + np.arange(0, 88, vp.CAD) for q in range(4)])
    qt = np.concatenate([np.full(np.arange(0, 88, vp.CAD).size, q) for q in range(4)])
    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    intr = np.abs(ph) < 0.5 * dur_h / 24
    pdc = 1 + 150e-6 * rng.standard_normal(t.size); pdc[intr] -= depth
    if red:   # correlated noise on ~1 h scales (AR(1)): the out-of-transit scatter alone underestimates it
        x = np.zeros(t.size); a = math.exp(-vp.CAD / (1 / 24)); g = rng.standard_normal(t.size) * red * math.sqrt(1 - a * a)
        for i in range(1, t.size):
            x[i] = a * x[i - 1] + g[i]
        pdc += x
    if other:   # a second planet (P2, ep2, dur2_h, depth2)
        P2, ep2, d2, dep2 = other
        pdc[np.abs((t - ep2 + 0.5 * P2) % P2 - 0.5 * P2) < 0.5 * d2 / 24] -= dep2
    sap = pdc + 20e-6 * rng.standard_normal(t.size)
    cx = 500 + 1e-3 * rng.standard_normal(t.size); cy = 300 + 1e-3 * rng.standard_normal(t.size)
    cx[intr] += cen_shift
    return dict(t=t, pdc=pdc, sap=sap, q=np.zeros(t.size, int), qt=qt, cx=cx, cy=cy)


def run(lc, P=5.0, ep=55000.3, dur_h=3.0, others=()):
    vp.load_lc = lambda files: {k: v.copy() for k, v in lc.items()}
    out, _ = vp.vet(dict(kic='1', period_d=P, epoch_mjd=ep, duration_h=dur_h), [], others)
    vp.verdict(out, 3)
    return out


def test_transit_passes():
    o = run(fake_lc(1))
    assert o['n_tr'] > 60, o
    assert abs(o['depth_ppm'] - 400) < 60, o
    assert o['pass'] == 1, o


def test_null_centroid_near_one():
    sig = [run(fake_lc(s))['cen_sig'] for s in range(12)]
    med = float(np.median(sig))
    # hypot of two unit normals: median ~1.18. The old error gave ~sqrt(70) ~ 8 times more.
    assert 0.5 < med < 2.5, sig


def test_real_centroid_shift_detected():
    o = run(fake_lc(3, cen_shift=2e-4))
    assert o['cen_sig'] > 5, o


def test_other_planet_masked():
    # a deeper second planet whose transits sometimes fall in the first one's windows
    lc = fake_lc(4, other=(3.1, 55001.0, 4.0, 1500e-6))
    o = run(lc, others=[(3.1, 55001.0, 4.0 / 24), (5.0, 55000.3, 3.0 / 24)])   # the second entry is the candidate itself
    assert o['n_other'] == 1 and o['n_masked_other'] > 0, o
    assert o['pass'] == 1 and abs(o['depth_ppm'] - 400) < 60, o


def test_null_calibration_tracks_red_noise():
    white = run(fake_lc(5))['null_chi2red']
    red = run(fake_lc(5, red=150e-6))['null_chi2red']
    assert 0.6 < white < 1.6, white
    assert red > white, (white, red)


def test_wings_flag_modulation_not_transit():
    o = run(fake_lc(6))
    assert abs(o['wing_frac']) < 0.3 and 'wide-dip' not in o['warn'], o
    # a 400 ppm sinusoid at the candidate's period, no transit: the dip runs far past the window
    lc = fake_lc(6, depth=0.0)
    lc['pdc'] = lc['pdc'] - 400e-6 * np.cos(2 * np.pi * (lc['t'] - 55000.3) / 5.0)
    o = run(lc)
    assert o['wing_frac'] > 0.3 and o['wing_sig'] > 3 and 'wide-dip' in o['warn'], o


def test_v22_consistency_checks():
    # a real transit: same depth in both halves and all seasons, nothing at phase 0.5
    o = run(fake_lc(6))
    assert o['half_z'] < 4 and abs(o['ph05_frac']) < 0.4, o
    assert not {'antiphase', 'half-period', 'half-mission', 'seasonal'} & set(o['fails'].split()), o
    # a sinusoid at the period brightens at phase 0.5 by as much as it dims at the transit
    lc = fake_lc(6, depth=0.0)
    lc['pdc'] = lc['pdc'] - 400e-6 * np.cos(2 * np.pi * (lc['t'] - 55000.3) / 5.0)
    o = run(lc)
    assert o['ph05_frac'] < -0.4 and 'antiphase' in o['fails'], o


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f(); print('ok', name)
