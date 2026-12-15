#!/usr/bin/env python3
"""Tests for stellar_density.py.  No network: the fetch test stubs urlopen.

Run as a plain script:   python3 tests/py/test_stellar_density.py
Or under pytest:         pytest tests/py/test_stellar_density.py
"""
import math
import os
import sys
import tempfile
import urllib.parse

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "analysis"))
import stellar_density as sd


def _close(a, b, tol):
    return abs(a - b) <= tol


# ---------------------------------------------------------------------------
# 1. Kepler-7 b (KIC 5780885)
#
# DR25 row (teff 6036, logg 3.968, radius 1.909 +0.120/-0.080,
# mass 1.2360 +0.1540/-0.0660, dens 0.2501 +0.02098/-0.01936 g/cm3,
# kepmag 12.885), verified live 2026-12-14:
#   https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+kepid%2Cteff%2Clogg%2Cradius%2Cmass%2Cdens%2Ckepmag%2Cst_delivname+from+keplerstellar+where+kepid%3D5780885+and+st_delivname%3D%27q1_q17_dr25_stellar%27&format=csv
# KOI cumulative (select kepid,kepoi_name,koi_period,koi_duration,koi_depth,
# koi_ror,koi_impact,koi_dor from cumulative where kepid=5780885):
#   period 4.885488596 d, duration 5.16165 h, depth 7458.4 ppm,
#   ror 0.079898, impact 0.361.
#
# Honest expectation: the b=0 duration (5.98 h with depth) is an upper
# envelope, NOT the observed 5.16 h; the observed transit is shorter
# because b > 0.  Ratio 0.863, comfortably inside the 'ok' band.
# ---------------------------------------------------------------------------

KEP7_RHO = 0.2501
KEP7_P = 4.885488596
KEP7_T14_OBS = 5.16165
KEP7_DEPTH = 0.0074584


def test_kepler7_central_duration_is_upper_envelope():
    t_b0 = sd.t14_expected(KEP7_P, KEP7_RHO, b=0.0, depth=KEP7_DEPTH)
    assert _close(t_b0, 5.98, 0.02), t_b0
    # Without the (1+k) chord term it would be ~5.50 h.
    t_nok = sd.t14_expected(KEP7_P, KEP7_RHO, b=0.0, depth=None)
    assert _close(t_nok, 5.50, 0.02), t_nok
    # Observed is shorter than central, as it must be for b > 0.
    assert KEP7_T14_OBS < t_b0
    # At the KOI impact parameter the expectation is ~5.65 h (still above
    # the observed 5.16 h; the KOI b and the DR25 rho are not perfectly
    # consistent, which is normal -- implied b from the ratio is ~0.54).
    t_koi_b = sd.t14_expected(KEP7_P, KEP7_RHO, b=0.361, depth=KEP7_DEPTH)
    assert _close(t_koi_b, 5.65, 0.02), t_koi_b


def test_kepler7_duration_flag_ok():
    ratio, flag = sd.duration_flag(KEP7_P, KEP7_T14_OBS, KEP7_RHO,
                                   depth=KEP7_DEPTH)
    assert _close(ratio, 0.863, 0.005), ratio
    assert flag == "ok", flag


def test_kepler7_rho_from_row_dens_path():
    row = {"kepid": "5780885", "teff": "6036", "logg": "3.968",
           "radius": "1.909", "radius_err1": "0.120", "radius_err2": "-0.080",
           "mass": "1.2360", "mass_err1": "0.1540", "mass_err2": "-0.0660",
           "dens": "0.2501", "dens_err1": "0.02098", "dens_err2": "-0.01936",
           "kepmag": "12.885"}
    rho, err_plus, err_minus, source = sd.rho_from_row(row)
    assert source == "dens"
    assert _close(rho, 0.2501, 1e-12)
    assert _close(err_plus, 0.02098, 1e-12)
    assert _close(err_minus, 0.01936, 1e-12)  # positive magnitude


# ---------------------------------------------------------------------------
# 2. KIC 10284655 (task 7): dens 1.665 (+0.348/-0.887) g/cm3, T14 ~15 h,
# depth ~1170 ppm, event MJD 55990.74.
#
# Task 7 quoted Pmin ~667 d, but that neglected the (1+k) term.  With
# depth included (as the spec for t14_expected requires) the consistent
# inversion is ~602 d; depth=None reproduces ~666 d.  Both are asserted
# here so the difference is explicit, not fudged.  Either way it is well
# inside the density-error range (P is proportional to rho at fixed T14,
# so rho = 0.778..2.013 g/cm3 maps 667 d to roughly 310..810 d).
# ---------------------------------------------------------------------------

KIC_RHO = 1.665
KIC_T14 = 15.0
KIC_DEPTH = 0.00117


def test_kic10284655_pmin_with_and_without_depth():
    p_no_depth = sd.period_from_duration(KIC_T14, KIC_RHO, b=0.0, depth=None)
    assert 640.0 < p_no_depth < 695.0, p_no_depth  # ~666 d, task-7 value
    p_depth = sd.period_from_duration(KIC_T14, KIC_RHO, b=0.0, depth=KIC_DEPTH)
    assert 580.0 < p_depth < 625.0, p_depth        # ~602 d, with (1+k)
    assert p_depth < p_no_depth


def test_kic10284655_period_range_ordering():
    rng = sd.single_transit_period_range(KIC_T14, KIC_RHO, depth=KIC_DEPTH)
    assert rng["p_gap_min"] is None  # no cadence array given
    assert _close(rng["p_b0"], 602.0, 25.0), rng
    # Higher b -> shorter chord -> longer period for the same duration,
    # roughly (1-b^2)^(-3/2) modified by the (1+k) chord.
    assert rng["p_b0"] < rng["p_b05"] < rng["p_b09"], rng
    # Round-trip each one back through t14_expected.
    for key, b in (("p_b0", 0.0), ("p_b05", 0.5), ("p_b09", 0.9)):
        t = sd.t14_expected(rng[key], KIC_RHO, b=b, depth=KIC_DEPTH)
        assert _close(t, KIC_T14, 1e-6), (key, t)


# ---------------------------------------------------------------------------
# 3. Round-trip period_from_duration(t14_expected(P)) == P
# ---------------------------------------------------------------------------

def test_round_trip():
    cases = [
        (4.8855, 0.2501, 0.0, 0.0074584),
        (4.8855, 0.2501, 0.361, 0.0074584),
        (602.0, 1.665, 0.0, 0.00117),
        (100.0, 1.408, 0.5, 0.01),
        (100.0, 1.408, 0.9, 0.01),
        (0.5, 5.0, 0.2, None),
        (1000.0, 0.1, 0.9, 0.0001),
    ]
    for P, rho, b, depth in cases:
        t = sd.t14_expected(P, rho, b=b, depth=depth)
        P_back = sd.period_from_duration(t, rho, b=b, depth=depth)
        assert abs(P_back / P - 1.0) < 1e-6, (P, rho, b, depth, P_back)


# ---------------------------------------------------------------------------
# 4. rho_from_row paths and rho_star CSV handling
# ---------------------------------------------------------------------------

def test_rho_from_row_mass_radius():
    # Solar mass and radius -> RHO_SUN exactly.
    row = {"mass": "1.0", "mass_err1": "0.1", "mass_err2": "-0.05",
           "radius": "1.0", "radius_err1": "0.02", "radius_err2": "-0.03",
           "dens": "", "logg": "4.438"}
    rho, err_plus, err_minus, source = sd.rho_from_row(row)
    assert source == "mass_radius"
    assert _close(rho, 1.408, 1e-12), rho
    # frac_plus = sqrt(0.1^2 + (3*0.03)^2); frac_minus = sqrt(0.05^2 + (3*0.02)^2)
    assert _close(err_plus, 1.408 * math.sqrt(0.1 ** 2 + 0.09 ** 2), 1e-9)
    assert _close(err_minus, 1.408 * math.sqrt(0.05 ** 2 + 0.06 ** 2), 1e-9)


def test_rho_from_row_logg_radius():
    # Solar logg = 4.438, R = 1: 3*10^4.438/(4*pi*G*6.957e10) ~ 1.41 g/cm3.
    row = {"logg": "4.438", "logg_err1": "0.05", "logg_err2": "-0.04",
           "radius": "1.0", "radius_err1": "0.02", "radius_err2": "-0.03",
           "dens": "", "mass": ""}
    rho, err_plus, err_minus, source = sd.rho_from_row(row)
    assert source == "logg_radius"
    assert abs(rho / 1.408 - 1.0) < 0.03, rho
    ln10 = math.log(10.0)
    assert _close(err_plus,
                  rho * math.sqrt((ln10 * 0.05) ** 2 + 0.03 ** 2), 1e-9)
    assert _close(err_minus,
                  rho * math.sqrt((ln10 * 0.04) ** 2 + 0.02 ** 2), 1e-9)


def test_rho_from_row_blank_dens_falls_through_and_errors():
    # Blank dens, no mass -> logg path; missing errors -> nan errors.
    row = {"dens": "", "mass": "", "logg": 4.438, "radius": 1.0}
    rho, err_plus, err_minus, source = sd.rho_from_row(row)
    assert source == "logg_radius" and rho > 0
    assert math.isnan(err_plus) and math.isnan(err_minus)
    # Nothing usable -> ValueError.
    try:
        sd.rho_from_row({"dens": "", "mass": "", "logg": "", "radius": ""})
    except ValueError:
        pass
    else:
        raise AssertionError("expected ValueError for empty row")


def test_rho_star_csv_and_unknown_kepid():
    csv_text = (
        "kepid,teff,logg,logg_err1,logg_err2,radius,radius_err1,"
        "radius_err2,mass,mass_err1,mass_err2,dens,dens_err1,dens_err2,kepmag\n"
        "5780885,6036,3.968,,,1.909,0.120,-0.080,1.2360,0.1540,-0.0660,"
        "0.2501,0.02098,-0.01936,12.885\n"
        "10284655,,,,,1.0,,,,,,,,,,\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "dr25_stellar.csv")
        with open(path, "w") as f:
            f.write(csv_text)
        rho, err_plus, err_minus = sd.rho_star(5780885, csv_path=path)
        assert _close(rho, 0.2501, 1e-12)
        assert _close(err_plus, 0.02098, 1e-12)
        assert _close(err_minus, 0.01936, 1e-12)
        try:
            sd.rho_star(999999999, csv_path=path)
        except KeyError:
            pass
        else:
            raise AssertionError("expected KeyError for unknown kepid")


# ---------------------------------------------------------------------------
# 5. duration_flag thresholds
# ---------------------------------------------------------------------------

def test_duration_flag_thresholds():
    P, rho, depth = 10.0, 1.408, 0.01
    t_central = sd.t14_expected(P, rho, b=0.0, depth=depth)
    ratio, flag = sd.duration_flag(P, 1.6 * t_central, rho, depth=depth)
    assert _close(ratio, 1.6, 1e-12) and flag == "too_long", (ratio, flag)
    ratio, flag = sd.duration_flag(P, 1.0 * t_central, rho, depth=depth)
    assert _close(ratio, 1.0, 1e-12) and flag == "ok", (ratio, flag)
    ratio, flag = sd.duration_flag(P, 0.1 * t_central, rho, depth=depth)
    assert _close(ratio, 0.1, 1e-12) and flag == "very_grazing", (ratio, flag)
    # Invalid inputs -> (nan, 'invalid'), never raise.
    for bad in [(-1.0, 5.0, rho, depth), (P, 0.0, rho, depth),
                (P, 5.0, -rho, depth), (P, float("nan"), rho, depth),
                (P, 5.0, rho, 1170.0)]:  # depth in ppm by mistake
        ratio, flag = sd.duration_flag(*bad)
        assert math.isnan(ratio) and flag == "invalid", bad


def test_depth_validation_catches_ppm():
    for fn in (lambda: sd.t14_expected(10.0, 1.408, depth=1170.0),
               lambda: sd.period_from_duration(5.0, 1.408, depth=1.0),
               lambda: sd.t14_expected(-10.0, 1.408),
               lambda: sd.t14_expected(10.0, 0.0),
               lambda: sd.period_from_duration(5.0, 1.408, b=1.5)):
        try:
            fn()
        except ValueError:
            pass
        else:
            raise AssertionError("expected ValueError")
    # b >= 1+k is a clean 0.0 from t14_expected, not an error.
    assert sd.t14_expected(10.0, 1.408, b=1.5, depth=0.01) == 0.0


# ---------------------------------------------------------------------------
# 6. Gap logic
# ---------------------------------------------------------------------------

def _hides(t_obs, t0, T14_h, P):
    """Re-check the hiding condition directly, cadence by cadence."""
    half = T14_h / 48.0
    t_min, t_max = float(np.min(t_obs)), float(np.max(t_obs))
    n = 1
    while True:
        done = True
        for sgn in (1, -1):
            t_pred = t0 + sgn * n * P
            if t_min <= t_pred <= t_max:
                done = False
                if np.min(np.abs(t_obs - t_pred)) <= half:
                    return False
        if done:
            return True
        n += 1


def test_gap_continuous_coverage():
    # Continuous 0..100 d, t0=30: the +1 transit must leave the baseline,
    # so p_gap_min ~ max(30, 70) = 70 d.
    t_obs = np.arange(0.0, 100.0 + 0.01, 0.02)
    p = sd.gap_period_min(t_obs, 30.0, 15.0)
    assert _close(p, 70.0, 1.0), p
    assert p >= max(15.0 / 24.0, 0.5)
    assert _hides(t_obs, 30.0, 15.0, p)


def test_gap_with_wide_gaps():
    # t0=50 in 0..100 d with symmetric gaps 15..35 and 65..85 removed.
    # Continuous coverage would force p_gap_min ~ 50 d.  With the gaps,
    # e.g. P=17 d hides everything: 50+/-17 = 67/33 (in gaps),
    # 50+/-34 = 84/16 (in gaps), 50+/-51 outside the baseline.  So the
    # true minimum is <= 17 d, far below the continuous value.
    t_obs = np.arange(0.0, 100.0 + 0.01, 0.02)
    t_obs = t_obs[~(((t_obs > 15.0) & (t_obs < 35.0))
                    | ((t_obs > 65.0) & (t_obs < 85.0)))]
    assert _hides(t_obs, 50.0, 15.0, 17.0)  # sanity: 17 d really hides
    p = sd.gap_period_min(t_obs, 50.0, 15.0)
    assert p <= 17.0 + 1e-6, p
    assert p < 50.0
    assert _hides(t_obs, 50.0, 15.0, p)


def test_single_transit_range_with_gaps():
    t_obs = np.arange(0.0, 100.0 + 0.01, 0.02)
    rng = sd.single_transit_period_range(KIC_T14, KIC_RHO, depth=KIC_DEPTH,
                                         t_obs=t_obs, t0=30.0)
    assert _close(rng["p_gap_min"], 70.0, 1.0), rng
    assert _hides(t_obs, 30.0, KIC_T14, rng["p_gap_min"])


# ---------------------------------------------------------------------------
# 7. Fetch query helper + stubbed fetch (no network)
# ---------------------------------------------------------------------------

def test_tap_url_contents():
    url = sd.dr25_stellar_tap_url()
    query = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)["query"][0]
    assert "keplerstellar" in query
    assert "st_delivname='q1_q17_dr25_stellar'" in query
    for col in ("kepid", "teff", "logg", "radius", "radius_err1",
                "radius_err2", "mass", "mass_err1", "mass_err2", "dens",
                "dens_err1", "dens_err2", "kepmag",
                # added beyond Claude's list, for the logg+radius path:
                "logg_err1", "logg_err2"):
        assert col in query, col


class _FakeResponse:
    def __init__(self, text):
        self._data = text.encode("utf-8")

    def read(self):
        return self._data

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_fetch_stubbed_no_network():
    header = ",".join(sd.DR25_COLUMNS)
    rows = [header] + ["%d,5778,4.438,0.05,-0.05,1.0,0.02,-0.02,1.0,0.05,"
                       "-0.05,1.408,0.1,-0.1,12.0" % (1000000 + i)
                       for i in range(1005)]
    good_csv = "\n".join(rows) + "\n"
    real_urlopen = sd.urllib.request.urlopen
    try:
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "dr25_stellar.csv")
            sd.urllib.request.urlopen = lambda url, timeout=None: \
                _FakeResponse(good_csv)
            n = sd.fetch_dr25_stellar(out)
            assert n == 1005, n
            with open(out) as f:
                assert f.read() == good_csv
            # An error page / VOTable must raise, not write a bad CSV.
            sd.urllib.request.urlopen = lambda url, timeout=None: \
                _FakeResponse('<?xml version="1.0"?><VOTABLE>error</VOTABLE>')
            try:
                sd.fetch_dr25_stellar(out)
            except RuntimeError:
                pass
            else:
                raise AssertionError("expected RuntimeError on error page")
            with open(out) as f:  # good CSV untouched by the failed fetch
                assert f.read() == good_csv
    finally:
        sd.urllib.request.urlopen = real_urlopen


# ---------------------------------------------------------------------------
# 8. Array input
# ---------------------------------------------------------------------------

def test_t14_expected_array_input():
    P = np.array([1.0, 4.885488596, 100.0])
    t = sd.t14_expected(P, KEP7_RHO, b=0.0, depth=KEP7_DEPTH)
    assert isinstance(t, np.ndarray) and t.shape == (3,)
    assert _close(t[1], 5.98, 0.02), t
    # Broadcast P against b; b beyond 1+k gives 0.
    t2 = sd.t14_expected(10.0, 1.408, b=np.array([0.0, 0.5, 0.9, 1.5]),
                         depth=0.01)
    assert t2.shape == (4,) and t2[0] > t2[1] > t2[2] > 0.0 and t2[3] == 0.0
    # Scalar in, float out.
    assert isinstance(sd.t14_expected(10.0, 1.408), float)


if __name__ == "__main__":
    tests = [(name, fn) for name, fn in sorted(globals().items())
             if name.startswith("test_") and callable(fn)]
    failures = 0
    for name, fn in tests:
        try:
            fn()
        except Exception as exc:  # noqa: BLE001 - plain-script runner
            failures += 1
            print("FAIL %s: %r" % (name, exc))
        else:
            print("PASS %s" % name)
    print("%d/%d tests passed" % (len(tests) - failures, len(tests)))
    sys.exit(1 if failures else 0)

