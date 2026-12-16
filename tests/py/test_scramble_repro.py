#!/usr/bin/env python3
"""VET_TRANSFORM=scramble gives the same light curve with and without Q0 in the cache (the search never sees Q0)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import vet_periodic as vp  # noqa: E402


def lc_for(quarters, seed=1):
    rng = np.random.default_rng(seed)
    t, qt = [], []
    for q in quarters:
        n = 300 if q else 100
        t.append(55000 + 93 * q + np.arange(n) * vp.CAD); qt.append(np.full(n, q))
    t = np.concatenate(t); qt = np.concatenate(qt)
    pdc = 1 + 1e-4 * np.sin(t) + 1e-5 * qt     # each quarter distinguishable
    return dict(t=t, pdc=pdc, sap=pdc.copy(), q=np.zeros(t.size, int), qt=qt, cx=rng.normal(size=t.size),
                cy=rng.normal(size=t.size), crowd=np.ones(t.size))


def test_scramble_same_with_and_without_q0():
    full = lc_for(range(0, 18)); noq0 = lc_for(range(1, 18))
    # same data in Q1-Q17 for both (generated per quarter from t)
    a = vp.transform_lc(full, 'scramble'); b = vp.transform_lc(noq0, 'scramble')
    assert not (a['qt'] == 0).any()
    for k in ('t', 'pdc', 'qt'):
        assert np.array_equal(a[k], b[k]), k
    # and it really moved data between years: Q1's slot now holds Q13's flux
    s1 = a['qt'] == 1
    assert np.allclose(a['pdc'][s1] - 1e-4 * np.sin(a['t'][s1]), 1e-5 * 13, atol=1e-6) or not np.allclose(
        a['pdc'][s1], noq0['pdc'][noq0['qt'] == 1])


if __name__ == '__main__':
    test_scramble_same_with_and_without_q0(); print('ok test_scramble_same_with_and_without_q0')
