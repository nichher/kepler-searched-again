#!/usr/bin/env python3
"""Tests for single_periods.py.  Synthetic time arrays only; no network.

Run as a plain script:   python3 tests/py/test_single_periods.py
Or under pytest:         pytest tests/py/test_single_periods.py

Imports single_periods.py and stellar_density.py from tools/analysis/.  The FITS-filter test additionally
needs astropy and is skipped (reported as SKIP, not PASS) without it.
"""
import math
import os
import sys
import tempfile

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HERE, "..", "..", "tools", "analysis"))
import single_periods as sp  # noqa: E402


def _close(a, b, tol):
    return abs(a - b) <= tol


def _continuous():
    return np.arange(0.0, 100.0 + 0.01, 0.02)


def _wide_gaps():
    # 0..100 d with symmetric gaps 15..35 and 65..85 removed (task 9 case).
    t = _continuous()
    return t[~(((t > 15.0) & (t < 35.0)) | ((t > 65.0) & (t < 85.0)))]


# ---------------------------------------------------------------------------
# 1. Hiding definition on synthetic coverage
# ---------------------------------------------------------------------------

def test_hides_continuous_coverage():
    t = _continuous()
    # t0=30, baseline 0..100: P=60 puts the next centre at 90, observed.
    assert not sp.hides_all_other_transits(t, 30.0, 15.0, 60.0)
    # P=71: centres at 101 and -41, both outside the baseline (vacuous).
    assert sp.hides_all_other_transits(t, 30.0, 15.0, 71.0)
    # P=70 exactly: centre at 100.0, the last cadence, so seen.
    assert not sp.hides_all_other_transits(t, 30.0, 15.0, 70.0)


def test_hides_wide_gaps():
    t = _wide_gaps()
    # P=17: 50+/-17 = 67/33 and 50+/-34 = 84/16, all in gaps; +/-51 outside.
    assert sp.hides_all_other_transits(t, 50.0, 15.0, 17.0)
    # P=20: 70/30 hide, but 50+40=90 is observed.
    assert not sp.hides_all_other_transits(t, 50.0, 15.0, 20.0)
    # P=51: vacuous, both neighbours outside 0..100.
    assert sp.hides_all_other_transits(t, 50.0, 15.0, 51.0)


def test_hides_gap_edge_boundary():
    # Blocks 0..10 and 20..30, t0=5, T14=24 h so half-duration = 0.5 d.
    t = np.concatenate([np.arange(0.0, 10.01, 0.02),
                        np.arange(20.0, 30.01, 0.02)])
    # P=14.5: next centre 19.5, exactly T14/2 from the cadence at 20.0.
    # Distance <= T14/2 counts as seen (gap_period_min convention).
    assert not sp.hides_all_other_transits(t, 5.0, 24.0, 14.5)
    # P=14.4: centre 19.4 is 0.6 d from the nearest cadence; 5+2*14.4 is
    # outside the baseline, so this hides.
    assert sp.hides_all_other_transits(t, 5.0, 24.0, 14.4)
    # P=13: centre 18 in the gap, 5+26=31 outside: hides.
    assert sp.hides_all_other_transits(t, 5.0, 24.0, 13.0)
    # P=10: centre 15 hides but 5+20=25 is observed.
    assert not sp.hides_all_other_transits(t, 5.0, 24.0, 10.0)


# ---------------------------------------------------------------------------
# 2. Hiding fraction: exact cases and a brute-force cross-check
# ---------------------------------------------------------------------------

def test_hiding_fraction_vacuous_interval():
    t = _continuous()
    p_gap = sp.gap_period_min(t, 30.0, 15.0)
    assert _close(p_gap, 70.0, 1.0), p_gap
    out = sp.hiding_fraction(t, 30.0, 15.0, p_gap, p_hi=3000.0,
                             n_grid=20001)
    # Every period above p_gap hides (all of it is the vacuous tail).
    assert out["fraction"] > 0.9999, out
    assert _close(out["p_vacuous"], 70.0, 1e-9), out
    assert out["fraction_below_vacuous"] is None, out
    assert _close(out["vacuous_share"], 1.0, 1e-9), out


def test_hiding_fraction_matches_brute_force():
    t = _wide_gaps()
    p_gap = sp.gap_period_min(t, 50.0, 15.0)
    assert p_gap <= 17.0 + 1e-6, p_gap
    n_grid, p_hi = 4001, 300.0
    out = sp.hiding_fraction(t, 50.0, 15.0, p_gap, p_hi=p_hi,
                             n_grid=n_grid)
    grid = np.logspace(math.log10(p_gap), math.log10(p_hi), n_grid)
    brute = np.mean([sp.hides_all_other_transits(t, 50.0, 15.0, float(p))
                     for p in grid])
    assert _close(out["fraction"], brute, 1e-12), (out, brute)
    # Non-trivial: some periods hide in the gaps, most do not, and the
    # vacuous tail (P > 50) inflates the headline fraction.
    assert 0.0 < out["fraction_below_vacuous"] < out["fraction"] < 1.0, out
    assert _close(out["p_vacuous"], 50.0, 1e-9), out
    assert 0.0 < out["vacuous_share"] < 1.0, out
    # Grid refinement stability at the default resolution.
    fine = sp.hiding_fraction(t, 50.0, 15.0, p_gap, p_hi=p_hi)
    assert _close(fine["fraction"], out["fraction"], 0.01), (fine, out)


def test_hiding_fraction_validation():
    t = _continuous()
    for args in [(t, 30.0, 15.0, 100.0, 50.0),    # p_lo > p_hi
                 (t, 30.0, 0.0, 10.0, 50.0),      # T14 = 0
                 (t, float("nan"), 15.0, 10.0, 50.0),
                 (np.array([]), 30.0, 15.0, 10.0, 50.0)]:
        try:
            sp.hiding_fraction(*args)
        except ValueError:
            pass
        else:
            raise AssertionError("expected ValueError for %r" % (args,))


# ---------------------------------------------------------------------------
# 3. analyse_period_limits: density cases, binding limit
# ---------------------------------------------------------------------------

def test_analyse_period_limits_density_cases():
    # KIC 10284655-like inputs on synthetic continuous coverage.
    t = np.arange(54900.0, 54900.0 + 1470.0, 0.02)
    out = sp.analyse_period_limits(
        t, 54900.0 + 1023.0, 15.0, 0.00117, 1.665,
        rho_err_plus=0.3475, rho_err_minus=0.8865, n_grid=20001)
    cases = out["density_cases"]
    assert set(cases) == {"central", "low", "high"}, cases
    assert _close(cases["low"]["rho"], 0.7785, 1e-12)
    assert _close(cases["high"]["rho"], 2.0125, 1e-12)
    # Task 9 sanity: central p_b0 ~602 d, low-density ~281 d.
    assert _close(cases["central"]["p_b0"], 602.0, 25.0), cases
    assert _close(cases["low"]["p_b0"], 281.0, 15.0), cases
    for name in ("low", "central", "high"):
        c = cases[name]
        assert c["p_b0"] < c["p_b05"] < c["p_b09"], c
        assert c["effective_min"] == max(c["p_gap_min"], c["p_b0"]), c
    # p_b0 grows with rho; continuous coverage makes gaps bind here
    # (p_gap ~1023 d), which is exactly the regime the real gaps relieve.
    assert (cases["low"]["p_b0"] < cases["central"]["p_b0"]
            < cases["high"]["p_b0"])
    assert cases["low"]["binding"] == "gaps", cases
    assert _close(out["p_gap_min"], 1023.0, 2.0), out["p_gap_min"]
    assert 0.0 <= out["hiding"]["fraction"] <= 1.0


def test_impact_parameter_for_period():
    # KIC 10284655-like: p_b0 ~602 d, p_b05 ~898 d at rho=1.665.
    assert sp.impact_parameter_for_period(15.0, 1.665, 0.00117, 500.0) == 0.0
    b = sp.impact_parameter_for_period(15.0, 1.665, 0.00117, 898.0)
    assert _close(b, 0.5, 0.01), b
    # Round-trip through stellar_density's inversion.
    import stellar_density as sd
    p_back = sd.period_from_duration(15.0, 1.665, b=b, depth=0.00117)
    assert _close(p_back, 898.0, 1.0), p_back


def test_analyse_period_limits_no_errors_central_only():
    out = sp.analyse_period_limits(_wide_gaps(), 50.0, 15.0, 0.001, 1.408,
                                   n_grid=2001)
    assert set(out["density_cases"]) == {"central"}
    assert out["p_gap_min"] <= 17.0 + 1e-6


# ---------------------------------------------------------------------------
# 4. Fetch helpers (no network): S3 listing parse, manifest cache, columns
# ---------------------------------------------------------------------------

def test_parse_s3_keys():
    kp = "010284655"
    xml = ("<ListBucketResult><IsTruncated>false</IsTruncated>"
           "<Contents><Key>kepler/public/lightcurves/0102/%s/"
           "kplr%s-2009166043257_llc.fits</Key></Contents>"
           "<Contents><Key>kepler/public/lightcurves/0102/%s/"
           "kplr%s-2009131105131_llc.fits</Key></Contents>"
           "<Contents><Key>kepler/public/lightcurves/0102/%s/"
           "kplr%s-2009166043257_slc.fits</Key></Contents>"
           "</ListBucketResult>") % (kp, kp, kp, kp, kp, kp)
    keys = sp._parse_s3_keys(xml, 10284655)
    assert len(keys) == 2 and keys == sorted(keys), keys  # slc excluded
    for bad in (xml.replace("false", "true"),  # truncated listing
                "<IsTruncated>false</IsTruncated>"):  # no keys
        try:
            sp._parse_s3_keys(bad, 10284655)
        except IOError:
            pass
        else:
            raise AssertionError("expected IOError")


def test_fetch_manifest_cache_hit_no_network():
    with tempfile.TemporaryDirectory() as cache:
        d = os.path.join(cache, "000000123")
        os.makedirs(d)
        name = "kplr000000123-2009166043257_llc.fits"
        with open(os.path.join(d, name), "wb") as f:
            f.write(b"not really fits; manifest hit must not open it")
        with open(os.path.join(d, "MANIFEST"), "w") as f:
            f.write(name + "\n")
        assert sp.fetch_kepler_lc(123, cache) == [os.path.join(d, name)]


def test_quality_column_names():
    assert sp._quality_column(["TIME", "SAP_QUALITY"]) == "SAP_QUALITY"
    assert sp._quality_column(["TIME", "QUALITY"]) == "QUALITY"
    # SAP_QUALITY wins if both are present (Kepler LLC convention).
    assert sp._quality_column(["QUALITY", "SAP_QUALITY"]) == "SAP_QUALITY"
    try:
        sp._quality_column(["TIME", "PDCSAP_FLUX"])
    except IOError:
        pass
    else:
        raise AssertionError("expected IOError")


def test_load_observed_times_filters():
    try:
        from astropy.io import fits
    except ImportError:
        print("SKIP test_load_observed_times_filters (no astropy)")
        return
    # BKJD times; row 2 flagged, row 3 NaN flux, row 4 NaN time.
    cols = [
        fits.Column(name="TIME", format="D",
                    array=[100.0, 100.02, 100.04, float("nan"), 100.08]),
        fits.Column(name="PDCSAP_FLUX", format="D",
                    array=[1000.0, 1001.0, float("nan"), 999.0, 1002.0]),
        fits.Column(name="SAP_QUALITY", format="J",
                    array=[0, 16, 0, 0, 0]),
    ]
    hdu = fits.BinTableHDU.from_columns(cols)
    primary = fits.PrimaryHDU()
    primary.header["QUARTER"] = 7
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "kplr000000123-2009166043257_llc.fits")
        fits.HDUList([primary, hdu]).writeto(path)
        t = sp.load_observed_times([path])
        expected = np.array([100.0, 100.08]) + sp.BKJD_TO_MJD
        assert np.allclose(t, expected), t
        cov = sp.load_coverage([path])
        assert cov["quarters"] == [7], cov
        assert cov["n_cadences_total"] == 5, cov
        assert cov["n_cadences_kept"] == 2, cov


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

