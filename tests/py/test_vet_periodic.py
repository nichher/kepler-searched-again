#!/usr/bin/env python3
"""vet_periodic on synthetic light curves (no network): a real 400 ppm transit passes, and the
centroid statistic is about 1 when the centroid is pure noise (it was ~sqrt(n_tr) too large)."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import vet_periodic as vp  # noqa: E402


def fake_lc(seed, depth=400e-6, P=5.0, ep=55000.3, dur_h=3.0, cen_shift=0.0):
    rng = np.random.default_rng(seed)
    t = np.concatenate([55000 + 93 * q + np.arange(0, 88, vp.CAD) for q in range(4)])
    qt = np.concatenate([np.full(np.arange(0, 88, vp.CAD).size, q) for q in range(4)])
    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    intr = np.abs(ph) < 0.5 * dur_h / 24
    pdc = 1 + 150e-6 * rng.standard_normal(t.size); pdc[intr] -= depth
    sap = pdc + 20e-6 * rng.standard_normal(t.size)
    cx = 500 + 1e-3 * rng.standard_normal(t.size); cy = 300 + 1e-3 * rng.standard_normal(t.size)
    cx[intr] += cen_shift
    return dict(t=t, pdc=pdc, sap=sap, q=np.zeros(t.size, int), qt=qt, cx=cx, cy=cy)


def run(lc, P=5.0, ep=55000.3, dur_h=3.0):
    vp.load_lc = lambda files: {k: v.copy() for k, v in lc.items()}
    out, _ = vp.vet(dict(kic='1', period_d=P, epoch_mjd=ep, duration_h=dur_h), [])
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


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f(); print('ok', name)
