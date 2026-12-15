#!/usr/bin/env python3
"""Period limits for a Kepler single transit from real time coverage.

Intended repo location: tools/analysis/single_periods.py, next to
stellar_density.py (task 9).  Given a KIC number and the centre time of a
single observed transit, this module

  1. downloads every long-cadence light-curve FITS file for the star from
     STScI's AWS (S3) mirror of the Kepler archive -- the same pattern as
     vet_events.py fetch(): S3 list-type=2 listing, manifest-trusted cache,
     per-process temp download, FITS integrity check, atomic rename;
  2. keeps cadences with quality flag == 0 and finite PDCSAP_FLUX (the
     Kepler long-cadence column is SAP_QUALITY; a plain QUALITY column is
     accepted as a fallback), converting TIME from BKJD (BJD - 2454833) to
     MJD;
  3. calls stellar_density.gap_period_min() and
     stellar_density.single_transit_period_range() on that real cadence
     array, so the gap limit reflects the quarters this star actually has,
     its monthly downlink gaps, safe modes, rejected cadences, and so on;
  4. measures what fraction of log-uniform periods between p_gap_min and a
     ceiling (default 3000 d) would hide every other transit.

Hiding definition (identical to stellar_density.gap_period_min)
----------------------------------------------------------------
A trial period P "hides" if every other predicted transit centre
t0 + n*P (integer n != 0) either falls outside the observed baseline
[t_obs.min(), t_obs.max()] or has no kept cadence within T14/2 of it
(the whole transit would fall in a gap).  A centre with a cadence at
distance <= T14/2 counts as seen; this is conservative, because a partial
event at a gap edge might still be missed in practice.

Note the vacuous tail: for P > max(t0 - t_min, t_max - t0) every other
transit is outside the baseline, so hiding is automatic.  With a 3000 d
ceiling and the ~1470 d Kepler baseline that tail is a large share of the
log-uniform measure; hiding_fraction() therefore also reports the
fraction below the vacuous threshold, which is the non-trivial part.

Units: times in MJD days (t0_mjd), T14 in hours, periods in days,
rho in g/cm3, depth a dimensionless fraction (0.00117, not 1170 ppm).

Importing this module does no network or file I/O.  astropy is imported
lazily inside the FITS-reading functions only, so the pure time-array
functions (hides_all_other_transits, hiding_fraction,
analyse_period_limits) need only numpy + stellar_density.

Usage
-----
    python3 single_periods.py --kic 10284655 --t0-mjd 55990.74 \
        --t14-h 15 --depth 0.00117 \
        --rho 1.665 --rho-err-plus 0.3475 --rho-err-minus 0.8865 \
        --cache lc_cache
    # or take rho from a DR25 stellar CSV fetched by stellar_density:
    python3 single_periods.py --kic 10284655 --t0-mjd 55990.74 \
        --t14-h 15 --depth 0.00117 --dr25-csv dr25_stellar.csv
"""
import argparse
import json
import math
import os
import re
import sys
import urllib.request

import numpy as np

# ---------------------------------------------------------------------------
# stellar_density import, with fallbacks for the layouts this file may sit in:
#   1. package-relative (tools.analysis.single_periods next to
#      tools.analysis.stellar_density),
#   2. plain sibling import (script run from its own directory, or that
#      directory on sys.path),
#   3. load by path from the same directory as this file.
# ---------------------------------------------------------------------------
try:
    from .stellar_density import (  # type: ignore
        gap_period_min,
        period_from_duration,
        rho_star,
        single_transit_period_range,
    )
except Exception:  # not run as part of a package
    try:
        from stellar_density import (  # type: ignore
            gap_period_min,
            period_from_duration,
            rho_star,
            single_transit_period_range,
        )
    except ImportError:
        import importlib.util

        _sd_path = os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "stellar_density.py")
        if not os.path.isfile(_sd_path):
            raise ImportError(
                "stellar_density.py not found next to single_periods.py "
                "or on sys.path (put its directory on PYTHONPATH)")
        _spec = importlib.util.spec_from_file_location(
            "stellar_density", _sd_path)
        if _spec is None or _spec.loader is None:
            raise ImportError(
                "stellar_density.py not found next to single_periods.py "
                "or on sys.path")
        _sd = importlib.util.module_from_spec(_spec)
        _spec.loader.exec_module(_sd)
        gap_period_min = _sd.gap_period_min
        period_from_duration = _sd.period_from_duration
        rho_star = _sd.rho_star
        single_transit_period_range = _sd.single_transit_period_range

S3 = "https://stpubdata.s3.amazonaws.com"
BKJD_TO_MJD = 2454833.0 - 2400000.5  # 54832.5; TIME in the FITS is BKJD


# ---------------------------------------------------------------------------
# Fetching Kepler long-cadence light curves (vet_events.py pattern)
# ---------------------------------------------------------------------------

def _get(url, tries=6):
    """GET with bounded exponential backoff on transient errors."""
    import time
    import urllib.error

    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code < 500 or i == tries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError):
            if i == tries - 1:
                raise
        time.sleep(min(60, 2 ** i) + 0.1 * i)


def _quality_column(column_names):
    """Name of the quality-flag column: SAP_QUALITY in Kepler LLC FITS."""
    names = set(column_names)
    if "SAP_QUALITY" in names:
        return "SAP_QUALITY"
    if "QUALITY" in names:
        return "QUALITY"
    raise IOError("no SAP_QUALITY/QUALITY column in %r" % (sorted(names),))


def _parse_s3_keys(xml_text, kic):
    """Long-cadence FITS keys for kic from an S3 list-type=2 response."""
    kp = "%09d" % int(kic)
    pre = "kepler/public/lightcurves/%s/%s/" % (kp[:4], kp)
    if "<IsTruncated>false</IsTruncated>" not in xml_text:
        raise IOError("S3 listing for %d truncated or malformed" % int(kic))
    keys = sorted(set(re.findall(
        r"<Key>(%skplr%s-\d+_llc\.fits)</Key>" % (re.escape(pre), kp),
        xml_text)))
    if not keys:
        raise IOError("no light curves listed for %d" % int(kic))
    return keys


def fetch_kepler_lc(kic, cache):
    """All long-cadence FITS paths for a star, downloading into cache.

    The cache is trusted only when a MANIFEST written after a complete,
    untruncated S3 listing and full download says so; downloads go to a
    per-process temp name and are checked (opens as FITS, has TIME,
    PDCSAP_FLUX and a quality column) before the atomic rename.  One
    process per star at a time (lock file).  Same contract as
    vet_events.fetch().
    """
    import fcntl

    kic = int(kic)
    kp = "%09d" % kic
    d = os.path.join(cache, kp)
    os.makedirs(d, exist_ok=True)
    man = os.path.join(d, "MANIFEST")
    with open(os.path.join(d, ".lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        if os.path.exists(man):
            names = open(man).read().split()
            paths = [os.path.join(d, n) for n in names]
            if names and all(os.path.exists(x) for x in paths):
                return paths
        from astropy.io import fits  # only needed when downloading

        pre = "kepler/public/lightcurves/%s/%s/" % (kp[:4], kp)
        xml = _get("%s/?list-type=2&prefix=%s" % (S3, pre)).decode()
        keys = _parse_s3_keys(xml, kic)
        out = []
        for k in keys:
            p = os.path.join(d, os.path.basename(k))
            if not os.path.exists(p):
                tmp = "%s.%d.part" % (p, os.getpid())
                with open(tmp, "wb") as f:
                    f.write(_get("%s/%s" % (S3, k)))
                with fits.open(tmp) as h:  # integrity check before rename
                    cols = h[1].columns.names
                    if not {"TIME", "PDCSAP_FLUX"} <= set(cols):
                        raise IOError("%s: missing light-curve columns" % k)
                    _quality_column(cols)  # raises if absent
                os.replace(tmp, p)
            out.append(p)
        with open(man + ".tmp", "w") as f:
            f.write("\n".join(os.path.basename(x) for x in out) + "\n")
        os.replace(man + ".tmp", man)
        return out


def load_observed_times(files):
    """Sorted MJD cadence times kept from Kepler LLC FITS files.

    A cadence is kept iff TIME and PDCSAP_FLUX are finite and the quality
    flag (SAP_QUALITY, else QUALITY) is 0.  TIME is BKJD in the files and
    is converted to MJD.  Returns a 1-D float ndarray, sorted ascending.
    """
    from astropy.io import fits

    chunks = []
    for path in files:
        with fits.open(path) as h:
            data = h[1].data
            qcol = _quality_column(h[1].columns.names)
            t = np.asarray(data["TIME"], dtype=float)
            flux = np.asarray(data["PDCSAP_FLUX"], dtype=float)
            qual = np.asarray(data[qcol])
            keep = np.isfinite(t) & np.isfinite(flux) & (qual == 0)
            chunks.append(t[keep] + BKJD_TO_MJD)
    if not chunks:
        return np.empty(0, dtype=float)
    return np.sort(np.concatenate(chunks))


def load_coverage(files):
    """load_observed_times() plus provenance: quarters and cadence counts.

    Returns dict with t_obs (MJD ndarray), quarters (sorted list of the
    QUARTER header values present), n_files, n_cadences_total (rows in the
    files) and n_cadences_kept.
    """
    from astropy.io import fits

    quarters = []
    n_total = 0
    for path in files:
        with fits.open(path) as h:
            quarters.append(int(h[0].header.get("QUARTER", -1)))
            n_total += len(h[1].data)
    t_obs = load_observed_times(files)
    return {
        "t_obs": t_obs,
        "quarters": sorted(set(quarters)),
        "n_files": len(files),
        "n_cadences_total": int(n_total),
        "n_cadences_kept": int(t_obs.size),
    }


# ---------------------------------------------------------------------------
# Hiding test and log-uniform hiding fraction (pure time-array functions)
# ---------------------------------------------------------------------------

def _clean_times(t_obs):
    t = np.asarray(t_obs, dtype=float).ravel()
    t = np.sort(t[np.isfinite(t)])
    if t.size == 0:
        raise ValueError("t_obs is empty")
    return t


def hides_all_other_transits(t_obs, t0, T14_h, P):
    """True iff period P hides every other transit (see module docstring).

    t_obs, t0 in days (same epoch), T14_h in hours, P in days.
    """
    t = _clean_times(t_obs)
    t0 = float(t0)
    P = float(P)
    half = float(T14_h) / 48.0
    if not (math.isfinite(t0) and math.isfinite(P) and P > 0
            and math.isfinite(half) and half > 0):
        raise ValueError("need finite t0, P > 0, T14_h > 0")
    t_min, t_max = float(t[0]), float(t[-1])
    n = 1
    while True:
        in_baseline = False
        for sgn in (1, -1):
            t_pred = t0 + sgn * n * P
            if t_min <= t_pred <= t_max:
                in_baseline = True
                idx = np.searchsorted(t, t_pred)
                nearest = min(
                    abs(t_pred - t[j]) for j in (idx - 1, idx)
                    if 0 <= j < t.size)
                if nearest <= half:
                    return False
        if not in_baseline:
            return True
        n += 1


def hiding_fraction(t_obs, t0, T14_h, p_lo, p_hi=3000.0, n_grid=200001):
    """Fraction of log-uniform periods in [p_lo, p_hi] that hide.

    The fraction is estimated on a grid of n_grid points equally spaced in
    log10(P) between p_lo and p_hi inclusive: fraction = (grid points that
    hide) / n_grid.  This is a Riemann estimate of the log-uniform measure
    of the hiding set; with the default 200001 points the grid spacing is
    ~2e-5 in ln(P) for a decade-wide interval, far finer than the width
    of individual hiding intervals (gap width / distance, typically
    >= 1e-3 in ln(P)), so the estimate is stable to ~1e-3 or better.

    Returns a dict:
      fraction             hiding fraction over [p_lo, p_hi]
      p_lo, p_hi, n_grid   echo of the inputs
      p_vacuous            max(t0 - t_min, t_max - t0): above this, hiding
                           is automatic (other transits outside baseline)
      fraction_below_vacuous
                           hiding fraction over [p_lo, min(p_hi,
                           p_vacuous)] on the same grid, or None if
                           p_lo >= p_vacuous (whole interval is vacuous)
      vacuous_share        share of the log interval [p_lo, p_hi] lying
                           above p_vacuous, i.e. the part of `fraction`
                           that is automatic
    """
    t = _clean_times(t_obs)
    t0 = float(t0)
    half = float(T14_h) / 48.0
    p_lo = float(p_lo)
    p_hi = float(p_hi)
    if not (math.isfinite(t0) and half > 0 and 0 < p_lo < p_hi):
        raise ValueError("need finite t0, T14_h > 0, 0 < p_lo < p_hi")
    if int(n_grid) < 2:
        raise ValueError("n_grid must be >= 2")
    n_grid = int(n_grid)

    periods = np.logspace(math.log10(p_lo), math.log10(p_hi), n_grid)
    t_min, t_max = float(t[0]), float(t[-1])
    alive = np.ones(n_grid, dtype=bool)  # still hiding so far
    # n only matters while some surviving period puts t0 +/- n*P in the
    # baseline; the smallest period reaches furthest.
    n_max = int(max(t0 - t_min, t_max - t0) / p_lo) + 1
    for n in range(1, n_max + 1):
        if not alive.any():
            break
        idx_alive = np.nonzero(alive)[0]
        p_alive = periods[idx_alive]
        seen = np.zeros(idx_alive.size, dtype=bool)
        for sgn in (1, -1):
            t_pred = t0 + sgn * n * p_alive
            inside = (t_pred >= t_min) & (t_pred <= t_max)
            if not inside.any():
                continue
            tp = t_pred[inside]
            pos = np.searchsorted(t, tp)
            dist = np.full(tp.size, np.inf)
            right = pos < t.size
            dist[right] = np.minimum(dist[right], np.abs(t[pos[right]] - tp[right]))
            left = pos > 0
            dist[left] = np.minimum(dist[left], np.abs(tp[left] - t[pos[left] - 1]))
            seen_inside = dist <= half
            tmp = np.zeros(idx_alive.size, dtype=bool)
            tmp[np.nonzero(inside)[0][seen_inside]] = True
            seen |= tmp
        alive[idx_alive[seen]] = False

    p_vacuous = max(t0 - t_min, t_max - t0)
    below = periods <= min(p_hi, p_vacuous)
    fraction_below = (float(np.mean(alive[below]))
                      if below.any() and p_lo < p_vacuous else None)
    vacuous_share = 0.0
    if p_hi > p_vacuous:
        vacuous_share = (math.log(p_hi / max(p_lo, p_vacuous))
                         / math.log(p_hi / p_lo))
    return {
        "fraction": float(np.mean(alive)),
        "p_lo": p_lo,
        "p_hi": p_hi,
        "n_grid": n_grid,
        "p_vacuous": float(p_vacuous),
        "fraction_below_vacuous": fraction_below,
        "vacuous_share": float(vacuous_share),
    }


def impact_parameter_for_period(T14_h, rho, depth, P):
    """Impact parameter b whose duration-implied period equals P.

    Inverts period_from_duration() over b (monotonic: higher b, shorter
    chord, longer period for the same T14) by bisection.  Returns 0.0 if
    P <= p_b0, i.e. even a central transit at period P lasts at least
    T14_h, so no minimum b is implied.  Used as b_min_at_p_gap: a
    circular orbit that both matches the duration and hides in the gaps
    (P >= p_gap_min) needs b >= impact_parameter_for_period(..., p_gap).
    """
    p_b0 = period_from_duration(T14_h, rho, b=0.0, depth=depth)
    if P <= p_b0:
        return 0.0
    k = math.sqrt(depth) if depth else 0.0
    lo, hi = 0.0, (1.0 + k) * (1.0 - 1e-9)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if period_from_duration(T14_h, rho, b=mid, depth=depth) < P:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-10:
            break
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Full analysis for one single transit
# ---------------------------------------------------------------------------

def analyse_period_limits(t_obs, t0_mjd, T14_h, depth, rho,
                          rho_err_plus=None, rho_err_minus=None,
                          p_hi=3000.0, n_grid=200001):
    """Period limits from a cadence array (no network).

    Calls gap_period_min() once and single_transit_period_range() at the
    central density and, when errors are given, at rho - rho_err_minus
    ("low") and rho + rho_err_plus ("high").  The duration-implied period
    scales with rho, so the low-density end is where the gap limit can
    take over as the binding lower bound: effective_min = max(p_gap_min,
    p_b0) is reported for each density case.

    Returns a JSON-serialisable dict (see keys in the code).
    """
    t = _clean_times(t_obs)
    p_gap = gap_period_min(t, float(t0_mjd), float(T14_h))
    cases = {}
    densities = {"central": float(rho)}
    if rho_err_minus is not None:
        densities["low"] = float(rho) - float(rho_err_minus)
    if rho_err_plus is not None:
        densities["high"] = float(rho) + float(rho_err_plus)
    for name, rho_case in densities.items():
        if rho_case <= 0:
            raise ValueError("density case %r is not positive: %r"
                             % (name, rho_case))
        rng = single_transit_period_range(
            float(T14_h), rho_case, depth=depth, t_obs=t, t0=float(t0_mjd))
        cases[name] = {
            "rho": rho_case,
            "p_b0": rng["p_b0"],
            "p_b05": rng["p_b05"],
            "p_b09": rng["p_b09"],
            "p_gap_min": rng["p_gap_min"],
            "effective_min": max(rng["p_gap_min"], rng["p_b0"]),
            "binding": ("gaps" if rng["p_gap_min"] > rng["p_b0"]
                        else "duration"),
            "b_min_at_p_gap": impact_parameter_for_period(
                float(T14_h), rho_case, depth, rng["p_gap_min"]),
        }
    frac = hiding_fraction(t, float(t0_mjd), float(T14_h), p_gap,
                           p_hi=p_hi, n_grid=n_grid)
    return {
        "t0_mjd": float(t0_mjd),
        "t14_h": float(T14_h),
        "depth": depth,
        "rho": float(rho),
        "rho_err_plus": rho_err_plus,
        "rho_err_minus": rho_err_minus,
        "baseline_mjd": [float(t[0]), float(t[-1])],
        "n_cadences_kept": int(t.size),
        "p_gap_min": p_gap,
        "density_cases": cases,
        "hiding": frac,
    }


def analyse_kic(kic, t0_mjd, T14_h, depth, rho=None, rho_err_plus=None,
                rho_err_minus=None, dr25_csv=None, cache="lc_cache",
                p_hi=3000.0, n_grid=200001):
    """Fetch a star's Kepler coverage and analyse its single transit.

    Density: pass rho (with optional asymmetric errors) directly, or
    dr25_csv to read it via stellar_density.rho_star().  Returns the
    analyse_period_limits() dict plus kic, quarters and cadence counts.
    """
    if rho is None:
        if dr25_csv is None:
            raise ValueError("pass rho=... or dr25_csv=...")
        rho, rho_err_plus, rho_err_minus = rho_star(int(kic),
                                                    csv_path=dr25_csv)
    files = fetch_kepler_lc(kic, cache)
    cov = load_coverage(files)
    result = analyse_period_limits(
        cov["t_obs"], t0_mjd, T14_h, depth, rho,
        rho_err_plus=rho_err_plus, rho_err_minus=rho_err_minus,
        p_hi=p_hi, n_grid=n_grid)
    result.update({
        "kic": int(kic),
        "quarters": cov["quarters"],
        "n_files": cov["n_files"],
        "n_cadences_total": cov["n_cadences_total"],
    })
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Period limits for a Kepler single transit from the "
                    "star's real long-cadence time coverage.")
    ap.add_argument("--kic", type=int, required=True)
    ap.add_argument("--t0-mjd", type=float, required=True,
                    help="transit centre, MJD")
    ap.add_argument("--t14-h", type=float, required=True,
                    help="total duration T14, hours")
    ap.add_argument("--depth", type=float, default=None,
                    help="depth as a fraction, e.g. 0.00117 (not ppm)")
    ap.add_argument("--rho", type=float, default=None,
                    help="stellar density, g/cm3 (or use --dr25-csv)")
    ap.add_argument("--rho-err-plus", type=float, default=None)
    ap.add_argument("--rho-err-minus", type=float, default=None)
    ap.add_argument("--dr25-csv", default=None,
                    help="DR25 stellar CSV for rho_star()")
    ap.add_argument("--cache", default="lc_cache")
    ap.add_argument("--p-hi", type=float, default=3000.0)
    ap.add_argument("--n-grid", type=int, default=200001)
    args = ap.parse_args(argv)
    result = analyse_kic(
        args.kic, args.t0_mjd, args.t14_h, args.depth, rho=args.rho,
        rho_err_plus=args.rho_err_plus, rho_err_minus=args.rho_err_minus,
        dr25_csv=args.dr25_csv, cache=args.cache, p_hi=args.p_hi,
        n_grid=args.n_grid)
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())

