#!/usr/bin/env python3
"""Synthetic tests for tools/analysis/centroid_stack.py (task 19).

Run from the repo root:  python3 tests/py/test_centroid_stack.py
(or under pytest).  No network, no FITS files: the stack fit is fed
synthetic cadence arrays directly.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..",
                                "tools", "analysis"))
import centroid_stack as cs  # noqa: E402


def synthetic(shift_east_mas, shift_north_mas, seed=7, period=18.52384015,
              epoch=54980.599162, t14_h=1.5, n_windows=52,
              noise_mas=0.4):
    """Cadences in +-1.5 d windows with pointing drift + injected shift.

    Centroid = per-window offset/slope + 0.8 * POS_CORR (arcsec)
    + shift * template + white noise.  Quarters cycle 1..4 so the
    per-quarter POS_CORR coefficients are exercised.
    """
    rng = np.random.default_rng(seed)
    t, quarter, east, north, pe, pn = [], [], [], [], [], []
    for w in range(n_windows):
        tc = epoch + w * period
        tt = tc + np.arange(-1.5, 1.5, cs.CAD_D)
        templ = cs.box_template(tt, tc, t14_h)
        # Smooth pointing wander, ~30 mas amplitude over the window.
        pos_e = (0.03 * np.sin(2 * np.pi * (tt - tc) / 2.7 + w)
                 + rng.normal(0, 0.005, len(tt)))
        pos_n = (0.03 * np.cos(2 * np.pi * (tt - tc) / 3.1 + 2 * w)
                 + rng.normal(0, 0.005, len(tt)))
        off_e, off_n = rng.normal(0, 0.05, 2)          # arcsec
        slope_e, slope_n = rng.normal(0, 0.01, 2)      # arcsec/day
        e = (off_e + slope_e * (tt - tc) + 0.8 * pos_e
             + shift_east_mas / 1000.0 * templ
             + rng.normal(0, noise_mas / 1000.0, len(tt)))
        n = (off_n + slope_n * (tt - tc) + 0.8 * pos_n
             + shift_north_mas / 1000.0 * templ
             + rng.normal(0, noise_mas / 1000.0, len(tt)))
        t.append(tt); quarter.append(np.full(len(tt), 1 + w % 4, int))
        east.append(e); north.append(n); pe.append(pos_e); pn.append(pos_n)
    return {"t": np.concatenate(t), "quarter": np.concatenate(quarter),
            "east": np.concatenate(east), "north": np.concatenate(north),
            "pos_east": np.concatenate(pe), "pos_north": np.concatenate(pn)}


def test_recovers_injected_shift():
    # 88 ppm from a source at (-1.50, -0.55) arcsec -> (+0.132, +0.048) mas
    data = synthetic(0.132, 0.048, seed=0)
    r = cs.fit_shift(data, 18.52384015, 54980.599162, 1.5)
    assert r["n_windows"] == 52
    assert abs(r["east"]["shift_arcsec"] * 1000 - 0.132) < 0.05, r["east"]
    assert abs(r["north"]["shift_arcsec"] * 1000 - 0.048) < 0.05, r["north"]
    assert r["east"]["jackknife_err_arcsec"] > 0


def test_zero_shift():
    data = synthetic(0.0, 0.0, seed=11)
    r = cs.fit_shift(data, 18.52384015, 54980.599162, 1.5)
    assert abs(r["east"]["shift_arcsec"] * 1000) < 0.05, r["east"]
    assert abs(r["north"]["shift_arcsec"] * 1000) < 0.05, r["north"]


def test_predicted_shift():
    pred = cs.predicted_shift(88.1, (-1.50, -0.55)) * 1000.0
    assert abs(pred[0] - 0.132) < 0.001
    assert abs(pred[1] - 0.048) < 0.001


def test_wcs_matrix_scale():
    # KIC 11259686 Q4 APERTURE header values.
    ap = {"PC1_1": -0.4653179317746485, "PC1_2": 0.8935767893592896,
          "PC2_1": -0.8804650960062231, "PC2_2": -0.4582604963333119,
          "CDELT1": -0.00111126172218249, "CDELT2": 0.00111126172218249,
          "CRVAL2": 48.91674}
    m = cs.wcs_matrix(ap)
    # Each CCD axis maps to ~3.98 arcsec/pixel on the sky, axes ~orthogonal.
    assert abs(np.linalg.norm(m[:, 0]) - 3.98) < 0.05, m
    assert abs(np.linalg.norm(m[:, 1]) - 3.98) < 0.05, m
    assert abs(m[:, 0] @ m[:, 1]) < 0.2, m


def test_parse_mask():
    assert cs.parse_mask("34.4359387,55025.538,5.82") == \
        (34.4359387, 55025.538, 5.82, 2.0)
    assert cs.parse_mask("34.4359387,55025.538,5.82,3")[-1] == 3.0


if __name__ == "__main__":
    for name, fn in sorted(dict(globals()).items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
    print("all centroid_stack tests passed")

