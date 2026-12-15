#!/usr/bin/env python3
"""Synthetic test for gp_depth.py (no network).

Intended repo location: tests/py/test_gp_depth.py.  Runnable both under
pytest and directly (`python3 test_gp_depth.py`); gp_depth is found next
to this file, or at ../../tools/analysis/gp_depth.py in the repo layout.

Synthetic: 400 ppm box transits (P = 22.912 d, T14 = 2.5 h) on a
5,000 ppm, 23.2 d spot signal with a first harmonic, slowly evolving
amplitude and phase (spot evolution, so the signal is not an exact
draw from the fitted kernel), 300 ppm white noise, Kepler long
cadence, ~17 transits.  The GP fit must recover the depth.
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


def test_kernel_variance_and_decay():
    tau = np.array([0.0, 1.0, 5.0, 23.2])
    k = gd.rotation_kernel(tau, sigma=5000.0, period=23.2, q0=2.0, dq=2.0)
    assert abs(k[0] - 5000.0 ** 2) < 1e-6 * 5000.0 ** 2
    assert np.all(np.abs(k[1:]) < k[0])
    # covariance matrix of a window-sized lag grid is positive definite
    t = np.arange(147) * gd.CAD_D
    cov = gd.rotation_kernel(np.abs(t[:, None] - t[None, :]),
                             sigma=5000.0, period=23.2, q0=0.5, dq=1.0)
    cov[np.diag_indices_from(cov)] += 300.0 ** 2
    np.linalg.cholesky(cov)  # raises if not PD


def test_box_template():
    tc, t14_h = 100.0, 2.5
    t = tc + np.arange(-10, 11) * gd.CAD_D
    template = gd.box_template(t, tc, t14_h)
    assert template.min() >= 0.0 and template.max() <= 1.0
    # integrated template = T14 (box convolved with the cadence)
    assert abs(template.sum() * gd.CAD_D - t14_h / 24.0) < 1e-9
    assert template[10] > 0.999         # centre cadence fully in transit
    assert template[0] == 0.0 and template[-1] == 0.0


def _synthetic(seed=7):
    rng = np.random.default_rng(seed)
    period, epoch, t14_h, depth_true = 22.91204228, 54970.907567, 2.5, 400.0
    t = np.arange(54964.0, 54964.0 + 400.0, gd.CAD_D)
    # 5,000 ppm spot signal at 23.2 d + harmonic, evolving amplitude/phase
    amp = 5000.0 * (0.75 + 0.25 * np.sin(2 * np.pi * (t - t[0]) / 170.0))
    phase = 2 * np.pi * t / 23.2 + 0.6 * np.sin(2 * np.pi * (t - t[0]) / 230.0)
    spot = amp * np.sin(phase) + 0.35 * amp * np.sin(2 * phase + 1.1)
    centres = gd.transit_centres(t.min(), t.max(), period, epoch)
    template = np.zeros_like(t)
    for tc in centres:
        template += gd.box_template(t, tc, t14_h)
    err = np.full_like(t, 300.0)
    y = spot - depth_true * template + rng.normal(0.0, 300.0, t.size)
    lc = {"t": t, "y": y, "err": err,
          "quarter": np.ones(t.size, dtype=int)}
    return lc, centres, t14_h, depth_true


def test_synthetic_depth_recovery():
    lc, centres, t14_h, depth_true = _synthetic()
    windows = gd.extract_windows(lc, centres, t14_h)
    assert len(windows) >= 15
    fit = gd.fit_gp_depth(windows, rot_period=23.2)
    print("synthetic: depth %.1f +- %.1f ppm (true %.0f), sigma %.0f ppm, "
          "period %.3f d, %d windows"
          % (fit["depth_ppm"], fit["depth_err_ppm"], depth_true,
             fit["hyper"]["sigma_ppm"], fit["hyper"]["period_d"],
             fit["n_windows"]))
    assert fit["depth_err_ppm"] < 150.0
    assert abs(fit["depth_ppm"] - depth_true) < max(
        3.0 * fit["depth_err_ppm"], 120.0)
    # a shifted-epoch null on the same synthetic must not show the transit
    null = gd.null_test(lc, centres, 22.91204228, t14_h, fit["theta"],
                        n_null=10, seed=3)
    print("synthetic null depths (ppm):",
          np.round(null["depths_ppm"], 1).tolist())
    assert abs(np.median(null["depths_ppm"])) < 0.5 * depth_true


if __name__ == "__main__":
    test_kernel_variance_and_decay()
    test_box_template()
    test_synthetic_depth_recovery()
    print("all gp_depth synthetic tests passed")
    sys.exit(0)
