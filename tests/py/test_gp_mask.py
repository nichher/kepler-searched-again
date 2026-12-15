#!/usr/bin/env python3
"""Synthetic test for gp_depth --mask (task 18, no network).

Intended repo location: tests/py/test_gp_mask.py.  Runnable both under
pytest and directly (`python3 test_gp_mask.py`); gp_depth is found next
to this file, or at ../../tools/analysis/gp_depth.py in the repo layout.

Synthetic: planet B (the candidate: 400 ppm, P = 18.52 d, T14 = 6 h)
plus planet A (2,000 ppm, same period, T14 = 2 h, centre 2 h after
every B centre, so A's dip sits inside B's transit and biases B's
fitted depth deep), on a 3,000 ppm, 23.2 d spot signal with a first
harmonic and evolving amplitude/phase, 200 ppm white noise, Kepler
long cadence, ~22 transits.  Masking A's ephemeris with FACTOR 1
(drops cadences within 1 h of A's centres, i.e. the +1..+3 h part of
B's transit) must remove the bias; without the mask the depth must
come out biased deep by far more than its error.
"""
import importlib.util
import os
import sys

import numpy as np


def _load_gp_depth():
    here = os.path.dirname(os.path.abspath(__file__))
    for cand in (os.path.join(here, "gp_depth.py"),
                 os.path.join(here, "..", "..", "tools", "analysis",
                              "gp_depth.py")):
        if os.path.isfile(cand):
            spec = importlib.util.spec_from_file_location("gp_depth", cand)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
    raise ImportError("gp_depth.py not found next to the test or in "
                      "../../tools/analysis/")


gd = _load_gp_depth()

P_B, EPOCH_B, T14_B_H, DEPTH_B = 18.52, 54980.599162, 6.0, 400.0
P_A, EPOCH_A, T14_A_H, DEPTH_A = P_B, EPOCH_B + 2.0 / 24.0, 2.0, 2000.0


def test_parse_mask():
    m = gd.parse_mask("34.4359387,55025.538,5.82")
    assert m == {"period_d": 34.4359387, "epoch_mjd": 55025.538,
                 "t14_h": 5.82, "factor": 2.0}
    assert gd.parse_mask("34.4359387,55025.538,5.82,3")["factor"] == 3.0
    # dict form (as read back from a gp_depth out-json)
    assert gd.parse_mask(m) == m
    for bad in ("1,2", "1,2,3,4,5", "a,b,c", "-1,2,3", "1,2,0",
                "1,2,3,0", {"period_d": 1.0}):
        try:
            gd.parse_mask(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("parse_mask accepted %r" % (bad,))


def test_mask_drop_geometry():
    # cadences on a fine grid around one A centre; FACTOR 2, T14 5.82 h
    # drops centres within 5.82 h of the transit centre, periodically
    t = EPOCH_A + np.arange(-200, 201) * 0.01
    drop = gd.mask_drop(t, ["%r,%r,5.82" % (P_A, EPOCH_A)])
    half_d = 5.82 / 24.0
    assert np.all(drop[np.abs(t - EPOCH_A) <= half_d - 0.01])
    assert not drop[np.abs(t - EPOCH_A) > half_d + 0.01].any()
    # one period later the same cadences are dropped
    drop2 = gd.mask_drop(t + P_A, ["%r,%r,5.82" % (P_A, EPOCH_A)])
    assert (drop == drop2).all()
    # no masks -> nothing dropped, lc unchanged
    assert not gd.mask_drop(t, []).any()
    lc = {"t": t, "y": t, "err": t, "quarter": np.ones(t.size, int)}
    same, stats = gd.apply_masks(lc, [])
    assert same is lc and stats["cadences_dropped"] == 0


def _synthetic(seed=18):
    rng = np.random.default_rng(seed)
    t = np.arange(54964.0, 54964.0 + 420.0, gd.CAD_D)
    amp = 3000.0 * (0.75 + 0.25 * np.sin(2 * np.pi * (t - t[0]) / 170.0))
    phase = 2 * np.pi * t / 23.2 + 0.6 * np.sin(2 * np.pi * (t - t[0]) / 230.0)
    spot = amp * np.sin(phase) + 0.35 * amp * np.sin(2 * phase + 1.1)
    y = spot + rng.normal(0.0, 200.0, t.size)
    for period, epoch, t14_h, depth in ((P_B, EPOCH_B, T14_B_H, DEPTH_B),
                                        (P_A, EPOCH_A, T14_A_H, DEPTH_A)):
        for tc in gd.transit_centres(t.min(), t.max(), period, epoch):
            y = y - depth * gd.box_template(t, tc, t14_h)
    lc = {"t": t, "y": y, "err": np.full_like(t, 200.0),
          "quarter": np.ones(t.size, dtype=int)}
    centres = gd.transit_centres(t.min(), t.max(), P_B, EPOCH_B)
    return lc, centres


def test_mask_removes_depth_bias():
    lc, centres = _synthetic()
    windows = gd.extract_windows(lc, centres, T14_B_H)
    assert len(windows) >= 20
    unmasked = gd.fit_gp_depth(windows, rot_period=23.2)

    mask = "%r,%r,%r,1" % (P_A, EPOCH_A, T14_A_H)
    masked_lc, stats = gd.apply_masks(lc, [mask])
    assert stats["cadences_dropped"] > 0
    masked_windows = gd.extract_windows(masked_lc, centres, T14_B_H)
    # A's mask eats part of every B transit but removes no B window
    assert len(masked_windows) == len(windows)
    assert sum(w.n_in for w in masked_windows) < sum(
        w.n_in for w in windows)
    masked = gd.fit_gp_depth(masked_windows, rot_period=23.2)

    print("synthetic two-planet: B depth unmasked %.1f +- %.1f ppm, "
          "masked %.1f +- %.1f ppm (true %.0f; A %.0f ppm, %d cadences "
          "dropped, %d windows)"
          % (unmasked["depth_ppm"], unmasked["depth_err_ppm"],
             masked["depth_ppm"], masked["depth_err_ppm"], DEPTH_B,
             DEPTH_A, stats["cadences_dropped"], len(windows)))
    # without the mask A's dip biases B deep, by >> the depth error
    assert unmasked["depth_ppm"] > DEPTH_B + max(
        5.0 * unmasked["depth_err_ppm"], 300.0)
    # with the mask the bias is gone
    assert abs(masked["depth_ppm"] - DEPTH_B) < max(
        3.0 * masked["depth_err_ppm"], 120.0)


if __name__ == "__main__":
    test_parse_mask()
    test_mask_drop_geometry()
    test_mask_removes_depth_bias()
    print("all gp_mask synthetic tests passed")
    sys.exit(0)
