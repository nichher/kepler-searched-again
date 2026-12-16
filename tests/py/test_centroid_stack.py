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



# ---------------------------------------------------------------------------
# Review fixes (MAI-2 review of task 19)
# ---------------------------------------------------------------------------

P0, EP0 = 18.52384015, 54980.599162

Q4_APERTURE = {"PC1_1": -0.4653179317746485, "PC1_2": 0.8935767893592896,
               "PC2_1": -0.8804650960062231, "PC2_2": -0.4582604963333119,
               "CDELT1": -0.00111126172218249,
               "CDELT2": 0.00111126172218249}


def continuous(shift_e_mas, shift_n_mas, period, epoch=EP0, days=60.0,
               t14_h=1.5, seed=3, noise_mas=0.4, common_mas=0.0):
    """Continuous cadences (no gaps) for short-period tests; quarter
    changes every 15 d.  common_mas adds noise shared by both axes."""
    rng = np.random.default_rng(seed)
    t = np.arange(epoch - 1.0, epoch + days, cs.CAD_D)
    k = np.round((t - epoch) / period)
    tmpl = cs.box_template(t, epoch + k * period, t14_h)
    pe = 0.03 * np.sin(2 * np.pi * t / 2.7) + rng.normal(0, 0.005, t.size)
    pn = 0.03 * np.cos(2 * np.pi * t / 3.1) + rng.normal(0, 0.005, t.size)
    c = rng.normal(0, common_mas / 1000.0, t.size)
    e = 0.01 * (t - epoch) / days + 0.8 * pe + shift_e_mas / 1e3 * tmpl \
        + rng.normal(0, noise_mas / 1e3, t.size) + c
    n = -0.01 * (t - epoch) / days + 0.8 * pn + shift_n_mas / 1e3 * tmpl \
        + rng.normal(0, noise_mas / 1e3, t.size) + c
    return {"t": t, "quarter": 1 + ((t - t[0]) // 15.0).astype(int),
            "east": e, "north": n, "pos_east": pe, "pos_north": pn}


def _subset(data, keep):
    return {k: v[keep] for k, v in data.items()}


def test_wcs_matrix_exact_entries():
    # 3600 * diag(CDELT) @ PC for KIC 11259686 Q4, entry by entry with
    # signs: +col -> (+1.862 E, -3.522 N), +row -> (-3.575 E, -1.833 N).
    m = cs.wcs_matrix(Q4_APERTURE)
    want = np.array([[1.861524022414645, -3.5747916546445357],
                     [-3.522337772074009, -1.8332904541088118]])
    assert np.allclose(m, want, rtol=0, atol=1e-12), m
    # A pure east step in the sky maps back to the pixel step we expect.
    dpix = np.linalg.solve(m, [1.0, 0.0])
    assert np.allclose(m @ dpix, [1.0, 0.0])
    assert dpix[0] > 0 and dpix[1] < 0, dpix


def _write_llc(path, quarter, aperture, t_bkjd, c1, c2, p1, p2,
               quality=None):
    from astropy.io import fits
    if quality is None:
        quality = np.zeros(t_bkjd.size, np.int32)
    cols = [fits.Column(name="TIME", format="D", array=t_bkjd),
            fits.Column(name="SAP_QUALITY", format="J",
                        array=np.asarray(quality, np.int32)),
            fits.Column(name="MOM_CENTR1", format="D", array=c1),
            fits.Column(name="MOM_CENTR2", format="D", array=c2),
            fits.Column(name="POS_CORR1", format="E", array=p1),
            fits.Column(name="POS_CORR2", format="E", array=p2)]
    prim = fits.PrimaryHDU()
    prim.header["QUARTER"] = quarter
    ap = fits.ImageHDU(np.ones((3, 3), np.int32), name="APERTURE")
    for key, val in aperture.items():
        ap.header[key] = val
    fits.HDUList([prim, fits.BinTableHDU.from_columns(cols), ap]).writeto(
        path)


def test_two_rotations_roundtrip_through_fits():
    """Same sky shift in two quarters whose apertures are rotated 90 deg
    apart: pixels -> FITS -> load_centroids -> fit gives the sky shift
    back with the right signs (catches a transposed/negated WCS)."""
    import tempfile
    sky = synthetic(1.0, -0.5, seed=5)      # sky arcsec, mas shift
    m4 = cs.wcs_matrix(Q4_APERTURE)
    rot = np.array([[0.0, -1.0], [1.0, 0.0]])    # 90 deg
    pc = np.array([[Q4_APERTURE["PC1_1"], Q4_APERTURE["PC1_2"]],
                   [Q4_APERTURE["PC2_1"], Q4_APERTURE["PC2_2"]]]) @ rot
    ap5 = dict(Q4_APERTURE, PC1_1=pc[0, 0], PC1_2=pc[0, 1],
               PC2_1=pc[1, 0], PC2_2=pc[1, 1])
    m5 = cs.wcs_matrix(ap5)
    assert not np.allclose(m4, m5)
    half = sky["t"] < sky["t"][0] + 26 * P0 - 3     # 26 windows each
    with tempfile.TemporaryDirectory() as d:
        files = []
        for q, (sel, ap, m) in enumerate(((half, Q4_APERTURE, m4),
                                          (~half, ap5, m5))):
            inv = np.linalg.inv(m)
            cen = inv @ np.vstack([sky["east"][sel], sky["north"][sel]])
            pos = inv @ np.vstack([sky["pos_east"][sel],
                                   sky["pos_north"][sel]])
            path = os.path.join(d, "q%d_llc.fits" % q)
            _write_llc(path, 4 + q, ap, sky["t"][sel] - cs.BKJD_TO_MJD,
                       cen[0] + 500.0, cen[1] + 700.0, pos[0], pos[1])
            files.append(path)
        data = cs.load_centroids(files)
    assert data["quarters"] == [4, 5]
    r = cs.fit_shift(data, P0, EP0, 1.5)
    assert abs(r["east"]["shift_arcsec"] * 1e3 - 1.0) < 0.15, r["east"]
    assert abs(r["north"]["shift_arcsec"] * 1e3 + 0.5) < 0.15, r["north"]


def test_one_sided_windows_rejected():
    data = synthetic(0.0, 0.0, seed=2)
    k = np.round((data["t"] - EP0) / P0)
    dt = data["t"] - (EP0 + k * P0)
    # Windows 0-9: nothing after egress; windows 10-14: nothing before.
    drop = ((k < 10) & (dt > 1.5 / 48 + cs.CAD_D)) | \
        ((k >= 10) & (k < 15) & (dt < -1.5 / 48 - cs.CAD_D))
    r = cs.fit_shift(_subset(data, ~drop), P0, EP0, 1.5)
    assert r["n_windows"] == 52 - 15, r["n_windows"]
    assert r["windows_rejected"]["one_sided"] == 15, r["windows_rejected"]
    # A window with only 5 cadences after egress is still one-sided.
    drop2 = (k == 20) & (dt > 1.5 / 48 + 6 * cs.CAD_D)
    r2 = cs.fit_shift(_subset(data, ~drop2), P0, EP0, 1.5)
    assert r2["n_windows"] == 51


def test_half_days_must_hold_transit_and_baseline():
    data = synthetic(0.0, 0.0, seed=1, n_windows=6)
    # T14 = 2 * half_days, and T14 leaving < 10 baseline cadences a side
    for t14 in (72.0, 64.0):
        try:
            cs.fit_shift(data, P0, EP0, t14, half_days=1.5)
        except ValueError as e:
            assert "half_days" in str(e)
        else:
            raise AssertionError("T14=%g h accepted" % t14)


def test_short_period_is_indeterminate_not_silent():
    data = continuous(0.0, 0.0, 0.2, days=20)
    # Either the window cannot hold transit + baseline (ValueError) or
    # windows would overlap (Indeterminate, a ValueError): never a result.
    for half in (1.5, 0.3, 0.1):
        try:
            cs.fit_shift(data, 0.2, EP0, 0.5, half_days=half)
        except ValueError as e:
            assert "period" in str(e) or "half_days" in str(e), e
            if half >= 0.3:
                assert isinstance(e, cs.Indeterminate)
                assert "multi-event" in str(e)
        else:
            raise AssertionError("P=0.2 d gave a result")


def test_short_period_measured_with_smaller_half_days():
    data = continuous(2.0, -1.0, 2.0, days=80, seed=4)
    r = cs.fit_shift(data, 2.0, EP0, 1.5, half_days=0.9)
    assert r["n_windows"] >= 35
    assert abs(r["east"]["shift_arcsec"] * 1e3 - 2.0) < 0.3
    assert abs(r["north"]["shift_arcsec"] * 1e3 + 1.0) < 0.3


def test_nulls_short_periods_do_not_crash():
    # P <= 4 d crashed with U[2, P-2]; both null modes now work.
    for period, half, mode in ((3.5, 1.5, "window-margin"),
                               (3.0, 1.5, "real-transit-modelled"),
                               (2.0, 0.98, "real-transit-modelled"),
                               (2.0, 0.9, "window-margin")):
        data = continuous(0.0, 0.0, period, days=80, seed=6)
        nulls, info = cs.null_shifts(data, period, EP0, 1.5, n_null=5,
                                     half_days=half)
        assert info["mode"] == mode, (period, info)
        assert nulls.shape == (5, 2), (period, nulls.shape, info)
        lo, hi = info["phase_range"]
        assert 0 < lo < hi < 1


def test_nulls_never_contain_the_real_transit():
    # A big real shift must not leak into the nulls.
    data = continuous(20.0, 20.0, 3.5, days=120, seed=8)
    nulls, info = cs.null_shifts(data, 3.5, EP0, 1.5, n_null=8)
    assert np.all(np.abs(nulls * 1e3) < 1.0), nulls * 1e3


def test_final_fit_is_on_final_sample():
    data = synthetic(0.3, -0.2, seed=9)
    rng = np.random.default_rng(1)
    jumps = rng.choice(len(data["t"]), 60, replace=False)
    sizes = np.repeat([50.0, 10.0, 5.0], 20) / 1e3    # arcsec
    data["east"][jumps] += sizes
    data["north"][jumps[::2]] -= sizes[::2]
    for passes in (1, 2, 3):
        r = cs.fit_shift(data, P0, EP0, 1.5, clip_passes=passes,
                         return_index=True)
        assert r["n_clipped"] > 0
        use = r["use_index"]
        k = np.round((data["t"] - EP0) / P0)
        tc = EP0 + k * P0
        X = cs._design(data["quarter"][use], data["pos_east"][use],
                       data["pos_north"][use],
                       cs.box_template(data["t"], tc, 1.5)[use],
                       (data["t"] - tc)[use], k[use])
        for j, axis in enumerate(("east", "north")):
            beta = np.linalg.lstsq(X, data[axis][use], rcond=None)[0]
            assert abs(beta[-1] - r[axis]["shift_arcsec"]) < 1e-9, \
                (passes, axis, beta[-1], r[axis]["shift_arcsec"])


def test_joint_covariance_and_projection_z():
    data = continuous(0.0, 0.0, 6.0, days=300, seed=12, noise_mas=0.2,
                      common_mas=0.4)
    r = cs.fit_shift(data, 6.0, EP0, 1.5)
    C = np.array(r["cov_jackknife_arcsec2"])
    assert np.allclose(C, C.T)
    assert np.all(np.linalg.eigvalsh(C) > 0)
    assert abs(np.sqrt(C[0, 0]) - r["east"]["jackknife_err_arcsec"]) < 1e-15
    rho = C[0, 1] / np.sqrt(C[0, 0] * C[1, 1])
    assert rho > 0.4, rho          # shared noise -> correlated errors
    Cf = np.array(r["cov_formal_arcsec2"])
    assert Cf[0, 1] / np.sqrt(Cf[0, 0] * Cf[1, 1]) > 0.6
    # projection_z on known numbers
    p, s, z = cs.projection_z([3.0, 4.0], [[1.0, 0.0], [0.0, 4.0]],
                              [2.0, 0.0])
    assert (p, s, z) == (3.0, 1.0, 3.0)
    p, s, z = cs.projection_z([3.0, 4.0], [[1.0, 0.0], [0.0, 4.0]],
                              [0.0, -1.0])
    assert (p, s, z) == (-4.0, 2.0, -2.0)
    assert abs(cs.chi2_2d([3.0, 4.0], [[1.0, 0.0], [0.0, 4.0]]) - 13.0) \
        < 1e-12


def test_rank_deficient_design_is_indeterminate():
    data = synthetic(0.0, 0.0, seed=13)
    q1 = data["quarter"] == 1
    data["pos_north"][q1] = 2.0 * data["pos_east"][q1]   # collinear
    try:
        cs.fit_shift(data, P0, EP0, 1.5, clip_sigma=None)
    except cs.Indeterminate as e:
        assert "rank" in str(e) or "condition" in str(e), e
    else:
        raise AssertionError("collinear POS_CORR columns accepted")


def test_input_validation():
    data = synthetic(0.0, 0.0, seed=1, n_windows=6)
    bad = [dict(period=0.0), dict(period=-18.5), dict(period=np.nan),
           dict(t14_h=0.0), dict(t14_h=np.inf), dict(half_days=0.0),
           dict(half_days=-1.0), dict(epoch_mjd=np.nan)]
    for b in bad:
        kw = dict(period=P0, epoch_mjd=EP0, t14_h=1.5, half_days=1.5)
        kw.update(b)
        try:
            cs.fit_shift(data, kw["period"], kw["epoch_mjd"], kw["t14_h"],
                         half_days=kw["half_days"])
        except cs.Indeterminate:
            raise AssertionError("%r: Indeterminate, want ValueError" % b)
        except ValueError:
            pass
        else:
            raise AssertionError("%r accepted" % b)
    for spec in ("0,55025.5,5.8", "-34.4,55025.5,5.8", "34.4,55025.5,0",
                 "34.4,55025.5,5.8,-2", "nan,55025.5,5.8", "34.4,inf,5.8"):
        try:
            cs.parse_mask(spec)
        except ValueError:
            pass
        else:
            raise AssertionError("mask %r accepted" % spec)
    try:
        cs.null_shifts(data, P0, EP0, 1.5, n_null=-1)
    except ValueError:
        pass
    else:
        raise AssertionError("n_null=-1 accepted")
    # analyse validates before touching any file
    try:
        cs.analyse(1, 0.0, EP0, 1.5, None, files=["/nonexistent.fits"])
    except ValueError:
        pass
    else:
        raise AssertionError("period 0 reached the file reader")



# ---------------------------------------------------------------------------
# Second MAI-2 review (kitty-t19-fix)
# ---------------------------------------------------------------------------

def test_neighbour_one_pixel_away_injected_shift():
    """A source 3.98" (one Kepler pixel) away: inject its predicted shift,
    recover it, and tell it apart from an on-target dip."""
    nb = 3.98 * np.array([0.6, -0.8])                  # east, north arcsec
    depth = 300.0                                      # ppm
    pred = cs.predicted_shift(depth, nb)               # arcsec
    assert abs(np.linalg.norm(pred) * 1e3 - 1.194) < 1e-3
    u = -nb
    un = u / np.linalg.norm(u)
    p_pred = float(pred @ un)
    blend = synthetic(pred[0] * 1e3, pred[1] * 1e3, seed=21)
    r = cs.fit_shift(blend, P0, EP0, 1.5)
    s = np.array(r["shift_arcsec"])
    C = np.array(r["cov_jackknife_arcsec2"])
    p, sig, z0 = cs.projection_z(s, C, u)
    assert abs(p - p_pred) < 3 * sig, (p, p_pred, sig)
    assert z0 > 10, z0                   # clearly not on target
    assert cs.chi2_2d(s - pred, C) < 13.8   # consistent at 99.9%
    on = synthetic(0.0, 0.0, seed=22)
    r0 = cs.fit_shift(on, P0, EP0, 1.5)
    s0 = np.array(r0["shift_arcsec"])
    C0 = np.array(r0["cov_jackknife_arcsec2"])
    p0, sig0, _ = cs.projection_z(s0, C0, u)
    assert (p0 - p_pred) / sig0 < -10, (p0, p_pred, sig0)
    # And the report says the same, with no nulls requested.
    res = cs.analyse(1, P0, EP0, 1.5, None, data=blend, n_null=0)
    txt = cs.report(res, depth_ppm=depth, neighbour=tuple(nb))
    assert "predicted %+.3f mas" % (p_pred * 1e3) in txt, txt
    assert "nan" not in txt.lower(), txt


def test_wcs_matrix_matches_astropy_pix2world():
    """wcs_matrix columns are d(east, north)/d(col, row) of the APERTURE
    TAN WCS, east = dRA cos(dec), checked against astropy at several
    pixels (CRVAL of Kepler-512)."""
    from astropy.wcs import WCS
    hdr = {"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN",
           "CRVAL1": 291.36066, "CRVAL2": 48.91674,
           "CRPIX1": 4.5, "CRPIX2": 5.5,
           "CUNIT1": "deg", "CUNIT2": "deg"}
    hdr.update(Q4_APERTURE)
    w = WCS(hdr)
    m = cs.wcs_matrix(Q4_APERTURE)
    h = 1e-3
    for px in ((4.5, 5.5), (0.0, 0.0), (9.0, 2.0)):
        base = np.array(px)
        ra0, de0 = w.all_pix2world([base], 0)[0]
        for j in range(2):
            step = base.copy()
            step[j] += h
            ra1, de1 = w.all_pix2world([step], 0)[0]
            dra = ((ra1 - ra0 + 180.0) % 360.0) - 180.0
            east = dra * np.cos(np.radians(0.5 * (de0 + de1))) * 3600 / h
            north = (de1 - de0) * 3600 / h
            assert np.allclose([east, north], m[:, j], rtol=2e-3, atol=0), \
                (px, j, (east, north), m[:, j])


def test_nan_and_quality_cadences_dropped_both_readers():
    import tempfile
    n = 400
    t = 1000.0 + np.arange(n) * cs.CAD_D
    rng = np.random.default_rng(31)
    c1 = 500 + rng.normal(0, 1e-3, n)
    c2 = 700 + rng.normal(0, 1e-3, n)
    p1 = rng.normal(0, 1e-3, n)
    p2 = rng.normal(0, 1e-3, n)
    qual = np.zeros(n, np.int32)
    qual[[3, 50, 51]] = [1, 128, 1 << 17]      # any non-zero bit drops it
    t[10] = np.nan
    c1[20] = np.nan
    c2[30] = np.nan
    p1[40] = np.nan
    p2[60] = np.nan
    c1[3] = np.nan                               # flagged and NaN: once
    dropped = {3, 10, 20, 30, 40, 50, 51, 60}
    want_t = np.array([t[i] for i in range(n) if i not in dropped])
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "q4_llc.fits")
        _write_llc(path, 4, Q4_APERTURE, t, c1, c2, p1, p2, quality=qual)
        a = cs.load_centroids([path])
        real = cs._read_llc
        try:
            cs._read_llc = cs._read_llc_stdlib
            b = cs.load_centroids([path])
        finally:
            cs._read_llc = real
    for r in (a, b):
        assert r["n_total"] == n
        assert len(r["t"]) == n - len(dropped), len(r["t"])
        assert np.allclose(r["t"], want_t + cs.BKJD_TO_MJD, rtol=0,
                           atol=1e-9)
        for key in ("east", "north", "pos_east", "pos_north"):
            assert np.all(np.isfinite(r[key])), key
    for key in ("t", "east", "north", "pos_east", "pos_north"):
        assert np.allclose(a[key], b[key], rtol=0, atol=1e-9), key


def _gappy_windows():
    data = synthetic(0.0, 0.0, seed=33)
    k = np.round((data["t"] - EP0) / P0).astype(int)
    tc = EP0 + k * P0
    dt = data["t"] - tc
    tmpl = cs.box_template(data["t"], tc, 1.5)
    keep = np.ones(len(dt), bool)
    # Window 0: transit + exactly 10 baseline cadences each side
    # (about 25 cadences in all) -> kept.
    w0 = k == 0
    oot = w0 & (tmpl == 0)
    pre = np.where(oot & (dt < 0))[0]
    post = np.where(oot & (dt > 0))[0]
    keep[pre[:-10]] = False
    keep[post[10:]] = False
    # Window 1: only 9 baseline cadences after the transit -> one-sided.
    w1 = k == 1
    post1 = np.where(w1 & (tmpl == 0) & (dt > 0))[0]
    keep[post1[9:]] = False
    # Window 2: only one cadence with template > 0.5 -> few_in.
    full2 = np.where((k == 2) & (tmpl > 0.5))[0]
    keep[full2[1:]] = False
    # Window 3: a 12 h gap in the pre-transit baseline -> still kept.
    keep[(k == 3) & (dt > -1.0) & (dt < -0.5)] = False
    return _subset(data, keep), k[keep]


def test_gap_retention_counts():
    data, k = _gappy_windows()
    assert int((k == 0).sum()) < 30           # would fail a 30-cadence rule
    r = cs.fit_shift(data, P0, EP0, 1.5, clip_sigma=None, return_index=True)
    assert r["n_windows"] == 50, r["n_windows"]
    assert r["n_windows_with_data"] == 52
    assert r["windows_rejected"] == {"few_in": 1, "one_sided": 1,
                                     "few_cadences": 0}, r["windows_rejected"]
    want = int((~np.isin(k, [1, 2])).sum())
    assert r["n_cadences"] == want, (r["n_cadences"], want)
    assert set(np.unique(k[r["use_index"]])) == set(range(52)) - {1, 2}
    # The old total minimum is still available on request.
    r30 = cs.fit_shift(data, P0, EP0, 1.5, clip_sigma=None, min_cadences=30)
    assert r30["n_windows"] == 49
    assert r30["windows_rejected"]["few_cadences"] == 1


def test_short_period_floor_without_total_minimum():
    # T14 = 1 h, min_oot_side 10: half_days 0.25 d is enough, so P = 0.55 d
    # is measurable (it was not with the 30-cadence total rule).
    data = continuous(3.0, -2.0, 0.55, days=40, seed=34, t14_h=1.0)
    r = cs.fit_shift(data, 0.55, EP0, 1.0, half_days=0.25)
    assert r["n_windows"] > 60
    assert abs(r["east"]["shift_arcsec"] * 1e3 - 3.0) < 0.5
    assert abs(r["north"]["shift_arcsec"] * 1e3 + 2.0) < 0.5


def test_null_real_transit_modelled_keeps_gap_geometry():
    """Short-period nulls keep every real cadence (the real transit is a
    fitted column, not cut out), so a null window holds every cadence
    within +-half_days of its centre, as a real window does, and a large
    real shift does not leak into the nulls."""
    data = continuous(20.0, -20.0, 3.0, days=150, seed=35)
    nulls, info = cs.null_shifts(data, 3.0, EP0, 1.5, n_null=6,
                                 clip_sigma=None)
    assert info["mode"] == "real-transit-modelled"
    assert info["obtained"] == 6 and info["failed"] == 0, info
    assert np.all(np.abs(nulls * 1e3) < 0.5), nulls * 1e3
    lo, hi = info["phase_range"]
    real_tmpl = cs.box_template(
        data["t"], EP0 + np.round((data["t"] - EP0) / 3.0) * 3.0, 1.5)
    for phase in (lo, 0.5 * (lo + hi), hi):
        ep = EP0 + phase * 3.0
        good = cs.fit_shift(data, 3.0, ep, 1.5, clip_sigma=None,
                            jackknife=False, nuisance=real_tmpl,
                            return_index=True)
        k = np.round((data["t"] - ep) / 3.0)
        inwin = np.abs(data["t"] - (ep + k * 3.0)) <= 1.5
        used = np.unique(k[good["use_index"]])
        want = np.where(inwin & np.isin(k, used))[0]
        assert np.array_equal(np.sort(good["use_index"]), want), phase
        assert real_tmpl[want].sum() > 1.0     # real transits were in there
        assert np.max(np.abs(good["shift_arcsec"])) * 1e3 < 0.5, phase
    # Without the real-transit column the 20 mas transit biases the null.
    bad = cs.fit_shift(data, 3.0, EP0 + lo * 3.0, 1.5, clip_sigma=None,
                       jackknife=False)
    assert np.max(np.abs(bad["shift_arcsec"])) * 1e3 > 1.0


def test_singular_covariance_no_crash():
    assert np.isnan(cs.chi2_2d([1.0, 1.0], [[1.0, 1.0], [1.0, 1.0]]))
    assert np.isnan(cs.chi2_2d([1.0, 1.0], np.zeros((2, 2))))
    assert np.isnan(cs.chi2_2d([1.0, 1.0], np.full((2, 2), np.nan)))
    assert np.isnan(cs.chi2_2d([1.0, 1.0], [[1.0, 0.0], [0.0, -1.0]]))
    assert abs(cs.chi2_2d([3.0, 4.0], [[1.0, 0.0], [0.0, 4.0]]) - 13.0) \
        < 1e-12
    data = synthetic(0.1, 0.1, seed=36)
    res = cs.analyse(1, P0, EP0, 1.5, None, data=data, n_null=0)
    a = 1e-9
    res["fit"]["cov_jackknife_arcsec2"] = [[a, a], [a, a]]
    txt = cs.report(res, depth_ppm=88.0, neighbour=(-1.5, -0.59))
    assert "singular" in txt and "chi2 vs neighbour prediction n/a" in txt
    res["fit"]["cov_jackknife_arcsec2"] = [[0.0, 0.0], [0.0, 0.0]]
    res["fit"]["east"]["jackknife_err_arcsec"] = 0.0
    txt = cs.report(res, depth_ppm=88.0, neighbour=(-1.5, -0.59))
    assert "n/a" in txt


def test_one_null_and_no_nulls_reported():
    import warnings
    # No nulls: synthetic() has data only around the real transits, so
    # every null epoch falls in a gap.
    data = synthetic(0.0, 0.0, seed=37, n_windows=10)
    res = cs.analyse(1, P0, EP0, 1.5, None, data=data, n_null=4)
    assert res["status"] == "ok"
    assert res["null_status"] == "none", res["null_status"]
    assert res["null_info"]["obtained"] == 0
    assert res["null_info"]["tries"] == 3 * 4 + 10
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        txt = cs.report(res, depth_ppm=88.0, neighbour=(-1.5, -0.59))
    assert "WARNING: 0 null epochs obtained of 4" in txt, txt
    assert "nan" not in txt.lower(), txt
    # One null: no ddof=1 NaN, no null-std z.
    data = continuous(0.0, 0.0, 6.0, days=100, seed=38)
    res = cs.analyse(1, 6.0, EP0, 1.5, None, data=data, n_null=1)
    assert res["null_status"] == "ok" and len(res["null_shifts_mas"]) == 1
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        txt = cs.report(res, depth_ppm=88.0, neighbour=(-1.5, -0.59))
    assert "std n/a" in txt and "(n=1)" in txt, txt
    assert "nan" not in txt.lower(), txt
    assert "with null std" not in txt
    # Fewer than asked: flagged "short".
    nulls, info = cs.null_shifts(data, 6.0, EP0, 1.5, n_null=5, max_tries=2)
    assert info["obtained"] == 2 and info["requested"] == 5


def test_cli_rejects_bad_neighbour_and_depth():
    import contextlib
    import io
    base = ["1", "--period", str(P0), "--epoch-mjd", str(EP0),
            "--t14-h", "1.5", "--cache", "/nonexistent-cache"]
    for extra in (["--neighbour", "0,0", "--depth-ppm", "88"],
                  ["--neighbour", "-1.5,-0.59", "--depth-ppm", "nan"],
                  ["--neighbour", "-1.5,-0.59", "--depth-ppm", "0"],
                  ["--neighbour", "-1.5,-0.59", "--depth-ppm", "-5"],
                  ["--neighbour", "nan,1", "--depth-ppm", "88"],
                  ["--neighbour", "1", "--depth-ppm", "88"],
                  ["--neighbour", "a,b", "--depth-ppm", "88"],
                  ["--neighbour", "1,2,3", "--depth-ppm", "88"],
                  ["--neighbour", "-1.5,-0.59"],
                  ["--depth-ppm", "88"]):
        err = io.StringIO()
        try:
            with contextlib.redirect_stderr(err):
                cs.main(base + extra)
        except SystemExit as e:
            assert e.code == 2, (extra, e.code)
        else:
            raise AssertionError("%r accepted" % (extra,))
    for bad in ((0.0, (1.0, 1.0)), (float("nan"), (1.0, 1.0)),
                (88.0, (0.0, 0.0)), (88.0, (float("inf"), 0.0))):
        try:
            cs.validate_neighbour(*bad)
        except ValueError:
            pass
        else:
            raise AssertionError("%r accepted" % (bad,))


if __name__ == "__main__":
    for name, fn in sorted(dict(globals()).items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
    print("all centroid_stack tests passed")

