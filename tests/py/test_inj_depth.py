import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools'))
from inj_depth import target_depth_ppm


def test_white_noise_depth_matches_box_snr():
    rng = np.random.default_rng(1)
    dt = 29.4243814 / 1440
    t = 55000 + np.arange(4 * 4400) * dt             # four ~90 d quarters
    qtr = np.repeat(np.arange(4), 4400)
    sigma = 300e-6
    flux = 1e4 * (1 + sigma * rng.standard_normal(t.size))
    P, t0, dur = 10.0, 55003.0, 4.0
    nd = round(dur / 24 / dt)
    ntr = 36                                          # 360 d / 10 d
    dep = target_depth_ppm(flux, qtr, t, P, t0, dur, 7.0)
    expect = 1e6 * 7.0 * sigma / np.sqrt(nd) / np.sqrt(ntr)
    assert abs(dep / expect - 1) < 0.15, (dep, expect)


def test_gaps_reduce_transit_count():
    dt = 29.4243814 / 1440
    t = 55000 + np.arange(4400) * dt
    qtr = np.zeros(t.size, int)
    rng = np.random.default_rng(2)
    flux = 1e4 * (1 + 2e-4 * rng.standard_normal(t.size))
    full = target_depth_ppm(flux, qtr, t, 10.0, 55003.0, 4.0, 7.0)
    flux[t > 55045] = np.nan                           # lose the second half
    half = target_depth_ppm(flux, qtr, t, 10.0, 55003.0, 4.0, 7.0)
    assert 1.1 < half / full < 1.6   # sqrt(9/5) = 1.34, scatter estimate from ~45 bins varies ~10%
