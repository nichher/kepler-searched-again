#!/usr/bin/env python3
"""Synthetic test for gp_vet.py (no network).

Intended repo location: tests/py/test_gp_vet.py.  Runnable both under
pytest and directly (`python3 test_gp_vet.py`); gp_vet is found next
to this file, or at ../../tools/analysis/gp_vet.py in the repo layout.

Synthetic: 400 ppm box transits (P = 22.912 d, T14 = 2.5 h) plus a
150 ppm secondary box at phase 0.5, on a 5,000 ppm, 23.2 d spot signal
with a first harmonic and slowly evolving amplitude/phase (as in
test_gp_depth.py), 300 ppm white noise, Kepler long cadence, ~17
transits.  The GP hyperparameters are held fixed at a MAP-like theta
(gp_vet never refits them; in production they come from the gp_depth
--out-json file).  Checks: odd/even depths agree within 3 sigma, the
phase-0.5 secondary scan recovers the 150 ppm secondary above 3 sigma,
and the whole vet() run takes under 60 s.
"""
import importlib.util
import math
import os
import sys
import time

import numpy as np


def _load_gp_vet():
    here = os.path.dirname(os.path.abspath(__file__))
    for cand in (os.path.join(here, "gp_vet.py"),
                 os.path.join(here, "..", "..", "tools", "analysis",
                              "gp_vet.py")):
        if os.path.isfile(cand):
            spec = importlib.util.spec_from_file_location("gp_vet", cand)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
    raise ImportError("gp_vet.py not found next to the test or in "
                      "../../tools/analysis/")


gv = _load_gp_vet()
gd = gv.gd


def test_trapezoid_template():
    tc, t14_h = 100.0, 2.5
    t = tc + np.arange(-10, 11) * gd.CAD_D
    template = gv.trapezoid_template(t, tc, t14_h)
    assert template.min() >= 0.0 and template.max() <= 1.0
    # integrated template = T14 - ingress (flat bottom plus two ramps)
    expected = (t14_h - 0.25 * t14_h) / 24.0
    assert abs(template.sum() * gd.CAD_D - expected) < 1e-9
    assert template[10] > 0.999         # centre cadence on the flat bottom
    assert template[0] == 0.0 and template[-1] == 0.0
    # symmetric, and everywhere <= the box of the same T14
    assert np.allclose(template, template[::-1])
    assert np.all(template <= gd.box_template(t, tc, t14_h) + 1e-12)


def test_kernel_derivative():
    sigma, period, q0, dq = 3000.0, 23.2, 0.5, 1.3
    d = np.array([-2.0, -0.5, -0.05, 0.05, 0.5, 2.0])
    h = 1e-6
    numeric = (gd.rotation_kernel(np.abs(d + h), sigma, period, q0, dq)
               - gd.rotation_kernel(np.abs(d - h), sigma, period, q0, dq)
               ) / (2.0 * h)
    analytic = gv.rotation_kernel_deriv(d, sigma, period, q0, dq)
    assert np.allclose(analytic, numeric, rtol=1e-5, atol=1.0)


def _synthetic(seed=7):
    rng = np.random.default_rng(seed)
    period, epoch, t14_h = 22.91204228, 54970.907567, 2.5
    depth_true, secondary_true = 400.0, 150.0
    t = np.arange(54964.0, 54964.0 + 400.0, gd.CAD_D)
    amp = 5000.0 * (0.75 + 0.25 * np.sin(2 * np.pi * (t - t[0]) / 170.0))
    phase = 2 * np.pi * t / 23.2 + 0.6 * np.sin(2 * np.pi * (t - t[0]) / 230.0)
    spot = amp * np.sin(phase) + 0.35 * amp * np.sin(2 * phase + 1.1)
    centres = gd.transit_centres(t.min(), t.max(), period, epoch)
    template = np.zeros_like(t)
    for tc in centres:
        template += gd.box_template(t, tc, t14_h)
        template += (secondary_true / depth_true) * gd.box_template(
            t, tc + 0.5 * period, t14_h)
    err = np.full_like(t, 300.0)
    y = spot - depth_true * template + rng.normal(0.0, 300.0, t.size)
    lc = {"t": t, "y": y, "err": err,
          "quarter": np.ones(t.size, dtype=int)}
    return lc, period, epoch, t14_h, depth_true, secondary_true


def test_synthetic_vet():
    lc, period, epoch, t14_h, depth_true, secondary_true = _synthetic()
    # MAP-like hyperparameters, held fixed as gp_vet requires (theta is
    # log sigma_ppm, log period_d, log Q0, log dQ, log jitter_ppm)
    theta = [math.log(3000.0), math.log(23.2), math.log(0.5),
             math.log(1.3), math.log(100.0)]
    start = time.time()
    r = gv.vet(lc, period, epoch, t14_h, theta)
    elapsed = time.time() - start
    for line in r["lines"]:
        print(line)
    print("vet() took %.1f s" % elapsed)
    assert elapsed < 60.0
    assert len(r["lines"]) == 4

    oe = r["odd_even"]
    assert oe["even"]["n_windows"] >= 7 and oe["odd"]["n_windows"] >= 7
    assert abs(oe["diff_sigma"]) < 3.0
    assert abs(r["full_depth"]["depth_ppm"] - depth_true) < max(
        3.0 * r["full_depth"]["depth_err_ppm"], 120.0)

    half = r["secondary"]["at_phase_0p5"]
    assert half["phase"] == 0.5
    assert half["snr"] > 3.0
    assert abs(half["depth_ppm"] - secondary_true) < max(
        3.0 * half["depth_err_ppm"], 100.0)
    assert len(r["secondary"]["scan"]) == 91

    shape = r["shape"]
    assert [b["t14_h"] for b in shape["box_by_t14"]] == [1.5, 2.0, 2.5,
                                                         3.0, 3.5]
    assert np.isfinite(shape["delta_chi2_trap_minus_box"])
    assert shape["trapezoid_nominal"]["depth_ppm"] > 0.0

    slope = r["slope_split"]
    assert slope["rising"]["n_windows"] > 0
    assert slope["falling"]["n_windows"] > 0
    assert (slope["rising"]["n_windows"] + slope["falling"]["n_windows"]
            + slope["n_unclassified"]
            == r["full_depth"]["n_windows"])


if __name__ == "__main__":
    test_trapezoid_template()
    test_kernel_derivative()
    test_synthetic_vet()
    print("all gp_vet synthetic tests passed")
    sys.exit(0)
