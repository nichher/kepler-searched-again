#!/usr/bin/env python3
"""Stellar density and transit-duration tools for Kepler single-transit work.

Purpose
-------
Given a Kepler target's mean stellar density rho (from the DR25 stellar
table in the NASA Exoplanet Archive), this module answers the duration
questions that come up when vetting single-transit candidates:

  * How long should a transit last at a given period?      t14_expected()
  * What period does an observed duration imply?           period_from_duration()
  * What is the shortest period a single transit can have,
    given its duration and the data gaps around it?        single_transit_period_range()
                                                             gap_period_min()
  * Is an observed duration plausible for its period?      duration_flag()

Physics
-------
For a circular orbit the total transit duration T14 (first to fourth
contact) is set by the period P, the mean stellar density rho, the impact
parameter b, and the radius ratio k = Rp/R*:

    a/R*  = (G * rho * P^2 / (3*pi))^(1/3)          (Kepler's third law,
                                                       planet mass neglected)
    T14   = (P/pi) * arcsin( sqrt((1+k)^2 - b^2)
                             / ((a/R*) * sin(i)) )
    sin(i) = sqrt(1 - (b/(a/R*))^2)

This is the exact geometric form (no small-angle approximation).  The
(1+k) term matters: T14 is first-to-fourth contact, so the chord is set
by (1+k), not 1.  Note that including (1+k) changes single-transit period
inversions at the ~10% level for k ~ 0.03: for KIC 10284655 (T14 ~ 15 h,
depth ~1170 ppm, rho = 1.665 g/cm3) the b=0 period is ~602 d with the
(1+k) term and ~666 d without it.  Earlier task-7 numbers quoted ~667 d
because they neglected (1+k); ~602 d is the consistent value.

Units (everywhere, no exceptions)
---------------------------------
  P, periods ......... days
  T14, durations ..... hours
  rho ................ g/cm3
  depth .............. dimensionless fraction (0.00117, NOT 1170 ppm;
                       values >= 1 raise ValueError to catch ppm mistakes)
  b .................. dimensionless impact parameter
  times (t_obs, t0) .. days, any consistent epoch (MJD, BKJD, ...)

Assumptions
-----------
  * Circular orbit.  An eccentric transit near apastron lasts longer than
    the circular value at the same period, so a "too long" duration or a
    true period below the b=0 minimum is possible for eccentric orbits.
  * rho is the mean stellar density; planet mass is neglected.
  * T14 is the geometric first-to-fourth-contact duration; limb darkening
    does not enter its definition (it does affect fitted durations at a
    small level, ignored here).

Stellar densities
-----------------
fetch_dr25_stellar() downloads the DR25 stellar table (keplerstellar rows
with st_delivname='q1_q17_dr25_stellar') from the NASA Exoplanet Archive
TAP service to a CSV.  It is the only function that touches the network,
and only when called; importing this module does no network or file I/O.
rho_star() / rho_from_row() then read rho from that CSV, preferring the
tabulated dens column, then mass+radius, then logg+radius.

Usage
-----
    python3 -c "import stellar_density as sd; print(sd.fetch_dr25_stellar('dr25_stellar.csv'))"
    rho, err_plus, err_minus = sd.rho_star(5780885)          # Kepler-7
    print(sd.t14_expected(4.8855, rho, b=0.0, depth=0.0074584))
    print(sd.single_transit_period_range(15.0, 1.665, depth=0.00117))
    print(sd.duration_flag(4.8855, 5.16165, rho, depth=0.0074584))

Pure numpy + standard library.
"""
import csv
import math
import os
import tempfile
import urllib.parse
import urllib.request

import numpy as np

# Physical constants (cgs where applicable).
G_CGS = 6.67430e-8          # gravitational constant, cm3 g-1 s-2
RHO_SUN = 1.408             # mean solar density, g/cm3
R_SUN_CM = 6.957e10         # solar radius, cm
SECONDS_PER_DAY = 86400.0

DEFAULT_CSV = "dr25_stellar.csv"

TAP_SYNC_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"

# Columns fetched from keplerstellar.  NOTE (flag for review): this is
# Claude's requested list plus logg_err1/logg_err2, added because the
# logg+radius fallback in rho_from_row() needs a logg uncertainty.
# Column names verified against the live TAP schema 2026-12-14 (unprefixed).
DR25_COLUMNS = [
    "kepid", "teff", "logg", "logg_err1", "logg_err2",
    "radius", "radius_err1", "radius_err2",
    "mass", "mass_err1", "mass_err2",
    "dens", "dens_err1", "dens_err2", "kepmag",
]


# ---------------------------------------------------------------------------
# Fetching the DR25 stellar table (the only network code in this module)
# ---------------------------------------------------------------------------

def dr25_stellar_tap_url():
    """Return the TAP sync URL for the DR25 stellar table (no network)."""
    query = (
        "select " + ",".join(DR25_COLUMNS)
        + " from keplerstellar"
        + " where st_delivname='q1_q17_dr25_stellar'"
        + " order by kepid"
    )
    return TAP_SYNC_URL + "?" + urllib.parse.urlencode(
        {"query": query, "format": "csv"})


def _validate_and_write_csv(text, out_csv, min_rows=1000):
    """Validate TAP CSV text and write it atomically to out_csv.

    Raises RuntimeError (with a snippet of the response) if the archive
    returned an error page / VOTable instead of CSV, or too few rows.
    Returns the number of data rows written.
    """
    lines = text.splitlines()
    header = lines[0] if lines else ""
    if "kepid" not in header.split(","):
        raise RuntimeError(
            "TAP response does not look like the expected CSV "
            "(no kepid column in header). First 500 chars:\n" + text[:500])
    n_rows = sum(1 for line in lines[1:] if line.strip())
    if n_rows < min_rows:
        raise RuntimeError(
            "TAP response has only %d data rows (expected >= %d); "
            "refusing to write %s. First 500 chars:\n%s"
            % (n_rows, min_rows, out_csv, text[:500]))
    out_dir = os.path.dirname(os.path.abspath(out_csv))
    fd, tmp_path = tempfile.mkstemp(dir=out_dir, prefix=".dr25_", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", newline="") as f:
            f.write(text)
        os.replace(tmp_path, out_csv)
    except BaseException:
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)
        raise
    return n_rows


def fetch_dr25_stellar(out_csv=DEFAULT_CSV, timeout=300):
    """Download the DR25 stellar table to out_csv; return the row count.

    TAP query to the NASA Exoplanet Archive for keplerstellar rows with
    st_delivname='q1_q17_dr25_stellar' (see DR25_COLUMNS), ordered by kepid.
    The response is validated (kepid header, >= 1000 rows) and written
    atomically, so a failed fetch never clobbers a good CSV.  Intended to
    run where the archive is reachable (e.g. GitHub Actions).
    """
    url = dr25_stellar_tap_url()
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    return _validate_and_write_csv(text, out_csv)


# ---------------------------------------------------------------------------
# Stellar density from a DR25 row / CSV
# ---------------------------------------------------------------------------

def _as_float(value):
    """float(value), or nan for blanks / None / unparseable cells.

    The archive CSV has blank cells for missing values; those must fall
    through to the next density path rather than crash.
    """
    if value is None:
        return float("nan")
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def _err_pair(rho, frac_plus_terms, frac_minus_terms):
    """Asymmetric errors from fractional-error terms added in quadrature.

    Each side is nan if any of its input errors is missing/non-finite.
    """
    def combine(terms):
        if any(not math.isfinite(t) for t in terms):
            return float("nan")
        return rho * math.sqrt(sum(t * t for t in terms))
    return combine(frac_plus_terms), combine(frac_minus_terms)


def rho_from_row(row):
    """Mean stellar density from one DR25 row dict.

    Returns (rho, err_plus, err_minus, source) with rho in g/cm3,
    err_plus/err_minus positive magnitudes in g/cm3 (nan if unknown), and
    source in {'dens', 'mass_radius', 'logg_radius'} recording which path
    was used.  Preference order:

      1. 'dens': tabulated dens, errors dens_err1 / |dens_err2|.
      2. 'mass_radius': rho = RHO_SUN * M / R^3 (M, R in solar units).
         Asymmetric quadrature on M and R.  Note DR25 mass and radius
         errors are correlated (same isochrone fit), so this overestimates
         the density error; it is a conservative fallback only.
      3. 'logg_radius': rho = 3 * 10^logg / (4*pi*G*R), R in cm
         (from g = G*M/R^2 and rho = 3*M/(4*pi*R^3)).  logg errors are in
         dex, converted to fractional via ln(10) * err.

    Archive convention: err1 is the + error, err2 the - error (negative).
    Raises ValueError if no path has usable inputs.
    """
    dens = _as_float(row.get("dens"))
    if math.isfinite(dens) and dens > 0:
        err_plus = _as_float(row.get("dens_err1"))
        err_minus = abs(_as_float(row.get("dens_err2")))
        return dens, err_plus, err_minus, "dens"

    mass = _as_float(row.get("mass"))
    radius = _as_float(row.get("radius"))
    if math.isfinite(mass) and mass > 0 and math.isfinite(radius) and radius > 0:
        rho = RHO_SUN * mass / radius ** 3
        # rho rises with M and falls with R^3, so the + side pairs
        # mass_err1 with |radius_err2| and vice versa.
        err_plus, err_minus = _err_pair(
            rho,
            [_as_float(row.get("mass_err1")) / mass,
             3.0 * abs(_as_float(row.get("radius_err2"))) / radius],
            [abs(_as_float(row.get("mass_err2"))) / mass,
             3.0 * _as_float(row.get("radius_err1")) / radius])
        return rho, err_plus, err_minus, "mass_radius"

    logg = _as_float(row.get("logg"))
    if math.isfinite(logg) and math.isfinite(radius) and radius > 0:
        rho = 3.0 * 10.0 ** logg / (4.0 * math.pi * G_CGS * radius * R_SUN_CM)
        ln10 = math.log(10.0)
        err_plus, err_minus = _err_pair(
            rho,
            [ln10 * _as_float(row.get("logg_err1")),
             abs(_as_float(row.get("radius_err2"))) / radius],
            [ln10 * abs(_as_float(row.get("logg_err2"))),
             _as_float(row.get("radius_err1")) / radius])
        return rho, err_plus, err_minus, "logg_radius"

    raise ValueError(
        "no usable density inputs in row (need dens, or mass+radius, "
        "or logg+radius): %r" % (row,))


# Parsed-CSV cache: {(abspath, mtime_ns, size): {kepid: row_dict}}.
_CSV_CACHE = {}


def _load_csv(csv_path):
    st = os.stat(csv_path)
    key = (os.path.abspath(csv_path), st.st_mtime_ns, st.st_size)
    if key not in _CSV_CACHE:
        rows = {}
        with open(csv_path, newline="") as f:
            for row in csv.DictReader(f):
                kepid = _as_float(row.get("kepid"))
                if math.isfinite(kepid):
                    rows[int(kepid)] = row
        _CSV_CACHE.clear()  # only ever keep the latest table
        _CSV_CACHE[key] = rows
    return _CSV_CACHE[key]


def rho_star(kepid, csv_path=DEFAULT_CSV):
    """(rho, err_plus, err_minus) in g/cm3 for kepid from a DR25 CSV.

    The CSV is parsed once and cached (keyed by path, mtime, size), so
    repeated calls are cheap.  Raises KeyError for an unknown kepid and
    ValueError if the row has no usable density inputs (see rho_from_row;
    use that directly if you need to know which path was taken).
    """
    rows = _load_csv(csv_path)
    kepid = int(kepid)
    if kepid not in rows:
        raise KeyError("kepid %d not in %s" % (kepid, csv_path))
    rho, err_plus, err_minus, _source = rho_from_row(rows[kepid])
    return rho, err_plus, err_minus


def rho_lower(row, nsig=2.0, floor_frac=0.1):
    """Lower density bound for a max-duration check: (rho_lo, rho, source), or None if unusable (v2.6.3).

    rho_lo is the density at the lowest plausible mass and the largest plausible radius,
        M_lo = max(M - nsig*|mass_err2|, floor_frac*M),  R_hi = R + nsig*radius_err1,
        rho_lo = RHO_SUN * M_lo / R_hi**3                    source 'mass_radius'
    The two bounds are taken independently although M and R are positively correlated in the isochrone fit, so this is
    wider than a joint nsig bound (the safe side for a veto).  Without usable mass/radius errors it falls back to the
    tabulated density, rho_lo = max(dens - nsig*|dens_err2|, floor_frac*dens)  (source 'dens').  None if neither works.
    rho is the central density from rho_from_row (the same row).
    """
    try:
        rho = rho_from_row(row)[0]
    except ValueError:
        rho = float("nan")
    M, R = _as_float(row.get("mass")), _as_float(row.get("radius"))
    Mm, Rp = abs(_as_float(row.get("mass_err2"))), _as_float(row.get("radius_err1"))
    if all(math.isfinite(x) for x in (M, R, Mm, Rp)) and M > 0 and R > 0 and Rp >= 0:
        M_lo = max(M - nsig * Mm, floor_frac * M)
        R_hi = R + nsig * Rp
        return RHO_SUN * M_lo / R_hi ** 3, (rho if math.isfinite(rho) else RHO_SUN * M / R ** 3), "mass_radius"
    dens, em = _as_float(row.get("dens")), abs(_as_float(row.get("dens_err2")))
    if math.isfinite(dens) and dens > 0 and math.isfinite(em):
        return max(dens - nsig * em, floor_frac * dens), dens, "dens"
    return None


def t14_max(P, row, depth=None, nsig=2.0, ecc=0.2):
    """Longest plausible total duration (hours) of a transit at period P (days) of the star in `row` (v2.6.3).

    Central transit (b = 0) of the (1+k) chord around a star of density rho_lo (rho_lower, ~nsig sigma low), times the
    eccentric-orbit allowance sqrt((1+e)/(1-e)) (transit at apastron, omega = 90 deg; 1.22 for e = 0.2).
    Returns (t14_max_h, rho_lo, rho, source) or None when the row has no usable mass/radius or density.
    """
    if not 0.0 <= ecc < 1.0:
        raise ValueError("ecc must be in [0, 1), got %r" % (ecc,))
    lo = rho_lower(row, nsig)
    if lo is None or not lo[0] > 0:
        return None
    t = t14_expected(P, lo[0], 0.0, depth) * math.sqrt((1.0 + ecc) / (1.0 - ecc))
    return t, lo[0], lo[1], lo[2]


# ---------------------------------------------------------------------------
# Transit duration <-> period
# ---------------------------------------------------------------------------

def _validate_depth(depth):
    """Return k = sqrt(depth), or 0.0 if depth is None.  Raises ValueError."""
    if depth is None:
        return 0.0
    depth = float(depth)
    if not math.isfinite(depth) or depth < 0.0 or depth >= 1.0:
        raise ValueError(
            "depth must be a dimensionless fraction in [0, 1), got %r "
            "(did you pass ppm? divide by 1e6)" % (depth,))
    return math.sqrt(depth)


def t14_expected(P, rho, b=0.0, depth=None):
    """Expected total transit duration T14 in hours (circular orbit).

    P in days, rho in g/cm3, b dimensionless, depth a dimensionless
    fraction (None -> k=0, i.e. neglect the planet radius in the chord).
    P and b may be scalars or numpy arrays (broadcast against each other;
    rho may also be an array).  Returns a float for scalar input, an
    ndarray otherwise.  Returns 0.0 where b >= 1+k (no transit).

    Raises ValueError for P <= 0, rho <= 0, b < 0, non-finite inputs, or
    depth outside [0, 1).
    """
    k = _validate_depth(depth)
    P_arr = np.asarray(P, dtype=float)
    rho_arr = np.asarray(rho, dtype=float)
    b_arr = np.asarray(b, dtype=float)
    if not (np.all(np.isfinite(P_arr)) and np.all(P_arr > 0)):
        raise ValueError("P must be positive and finite (days), got %r" % (P,))
    if not (np.all(np.isfinite(rho_arr)) and np.all(rho_arr > 0)):
        raise ValueError("rho must be positive and finite (g/cm3), got %r" % (rho,))
    if not (np.all(np.isfinite(b_arr)) and np.all(b_arr >= 0)):
        raise ValueError("b must be >= 0 and finite, got %r" % (b,))

    P_b, rho_b, b_b = np.broadcast_arrays(P_arr, rho_arr, b_arr)
    a_over_r = (G_CGS * rho_b * (P_b * SECONDS_PER_DAY) ** 2
                / (3.0 * math.pi)) ** (1.0 / 3.0)
    chord = np.sqrt(np.maximum((1.0 + k) ** 2 - b_b ** 2, 0.0))
    sin_i = np.sqrt(np.maximum(1.0 - (b_b / a_over_r) ** 2, 0.0))
    # Guard sin_i = 0 (b >= a/R*, geometrically impossible for a real
    # transit); the clip then caps the arcsin argument at 1.
    arg = chord / np.maximum(a_over_r * sin_i, 1e-300)
    t14_h = (P_b / math.pi) * np.arcsin(np.clip(arg, 0.0, 1.0)) * 24.0
    t14_h = np.where(b_b >= 1.0 + k, 0.0, t14_h)
    if t14_h.ndim == 0:
        return float(t14_h)
    return t14_h


def period_from_duration(T14_h, rho, b=0.0, depth=None):
    """Period in days whose circular-orbit T14 equals T14_h (hours).

    Numerical inversion of t14_expected() by bisection on log10(P) over
    1e-3..1e7 d, so it is exactly consistent with t14_expected() including
    the arcsin, sin(i), and (1+k) terms.  Raises ValueError if T14_h <= 0,
    rho <= 0, b >= 1+k (no transit at any period), or depth is invalid.
    """
    k = _validate_depth(depth)
    T14_h = float(T14_h)
    rho = float(rho)
    b = float(b)
    if not math.isfinite(T14_h) or T14_h <= 0:
        raise ValueError("T14_h must be positive and finite, got %r" % (T14_h,))
    if not math.isfinite(rho) or rho <= 0:
        raise ValueError("rho must be positive and finite, got %r" % (rho,))
    if not math.isfinite(b) or b < 0:
        raise ValueError("b must be >= 0 and finite, got %r" % (b,))
    if b >= 1.0 + k:
        raise ValueError(
            "b=%r >= 1+k=%r: no transit, duration is zero at every period"
            % (b, 1.0 + k))
    lo, hi = -3.0, 7.0  # log10(P/days) bracket
    if t14_expected(10.0 ** lo, rho, b=b, depth=depth) >= T14_h:
        raise ValueError("T14_h=%r is shorter than any period in bracket" % (T14_h,))
    if t14_expected(10.0 ** hi, rho, b=b, depth=depth) <= T14_h:
        raise ValueError("T14_h=%r is longer than any period in bracket" % (T14_h,))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if t14_expected(10.0 ** mid, rho, b=b, depth=depth) < T14_h:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-12:
            break
    return 10.0 ** (0.5 * (lo + hi))


def gap_period_min(t_obs, t0, T14_h, p_search_min=None):
    """Smallest period the data gaps allow for a single transit, in days.

    t_obs is the array of observed cadence times (days, any epoch), t0 the
    observed transit centre (same epoch), T14_h the duration in hours.
    Returns the smallest P >= p_search_min such that every other predicted
    transit t0 + n*P (integer n != 0) either falls outside the observed
    baseline [t_obs.min(), t_obs.max()] or hides in a data gap, where
    "hides" means no observed cadence lies within T14/2 of the predicted
    centre (the whole transit would be unobserved).

    p_search_min defaults to max(T14_h/24, 0.5) days.  The answer is at
    most max(t0 - t_min, t_max - t0) + epsilon (at that period every other
    transit is outside the baseline).

    Method: the set of "seen" centres is the union of [t_i - T14/2,
    t_i + T14/2] over cadences, merged into coverage blocks and clipped to
    the baseline.  Each block forbids an interval of P for each harmonic n;
    the answer is the first gap in the union of forbidden intervals at or
    above p_search_min.  For Kepler-like cadences and hour-scale T14 the
    blocks number in the dozens, so this is fast even for ~70k cadences
    (cost scales as n_blocks * baseline / p_search_min).

    Approximation: a predicted centre within T14/2 of any cadence counts
    as seen.  In practice a partial/grazing event at a gap edge might
    still be missed, so this is conservative: the true gap-allowed
    minimum could be slightly smaller than the value returned.
    """
    t_obs = np.asarray(t_obs, dtype=float).ravel()
    t_obs = np.sort(t_obs[np.isfinite(t_obs)])
    if t_obs.size == 0:
        raise ValueError("t_obs is empty")
    t0 = float(t0)
    T14_h = float(T14_h)
    if not math.isfinite(t0):
        raise ValueError("t0 must be finite, got %r" % (t0,))
    if not math.isfinite(T14_h) or T14_h <= 0:
        raise ValueError("T14_h must be positive and finite, got %r" % (T14_h,))
    if p_search_min is None:
        p_search_min = max(T14_h / 24.0, 0.5)
    p_search_min = float(p_search_min)
    if not math.isfinite(p_search_min) or p_search_min <= 0:
        raise ValueError("p_search_min must be positive, got %r" % (p_search_min,))

    half = T14_h / 48.0  # half duration, days
    t_min, t_max = float(t_obs[0]), float(t_obs[-1])
    p_upper = max(t0 - t_min, t_max - t0)
    if p_search_min > p_upper:
        return p_search_min

    # Merge [t_i - half, t_i + half] into coverage blocks, clip to baseline.
    starts = t_obs - half
    ends = t_obs + half
    block_a = [starts[0]]
    block_b = [ends[0]]
    for s, e in zip(starts[1:], ends[1:]):
        if s <= block_b[-1]:
            if e > block_b[-1]:
                block_b[-1] = e
        else:
            block_a.append(s)
            block_b.append(e)
    blocks = [(max(a, t_min), min(b, t_max))
              for a, b in zip(block_a, block_b) if min(b, t_max) > max(a, t_min)]

    # Forbidden P intervals: t0 + n*P in a block (n >= 1) or t0 - n*P in a
    # block.  n only matters while the interval can reach p_search_min.
    n_max = int((t_max - t_min) / p_search_min) + 1
    n = np.arange(1, n_max + 1, dtype=float)
    lo_list, hi_list = [], []
    for a, b in blocks:
        if b > t0:
            lo_list.append((a - t0) / n)
            hi_list.append((b - t0) / n)
        if a < t0:
            lo_list.append((t0 - b) / n)
            hi_list.append((t0 - a) / n)
    if not lo_list:
        return p_search_min
    lo = np.concatenate(lo_list)
    hi = np.concatenate(hi_list)
    keep = (hi >= p_search_min) & (lo <= p_upper) & (hi > 0)
    lo = np.maximum(lo[keep], p_search_min)
    hi = np.minimum(hi[keep], p_upper)
    order = np.argsort(lo)
    lo, hi = lo[order], hi[order]

    # Sweep the merged forbidden union for the first allowed P.
    eps = 1e-9
    covered_end = p_search_min
    started = False
    for l, h in zip(lo, hi):
        if not started:
            if l > p_search_min:
                return p_search_min
            started = True
            covered_end = h
        elif l > covered_end:
            # First gap: just past the end of the forbidden union so far.
            return covered_end * (1.0 + eps) + eps
        elif h > covered_end:
            covered_end = h
    if not started:
        return p_search_min
    # Forbidden all the way to p_upper; just past it everything is outside
    # the baseline.
    return p_upper * (1.0 + eps) + eps


def single_transit_period_range(T14_h, rho, depth=None, t_obs=None, t0=None):
    """Period constraints for a single observed transit.

    T14_h in hours, rho in g/cm3, depth a dimensionless fraction.
    Returns a dict:
      p_b0, p_b05, p_b09 : period in days implied by the duration at
                           b = 0, 0.5, 0.9 (circular orbit, inverting
                           t14_expected).  p_b0 is the minimum period for
                           a circular orbit: higher b means a shorter
                           chord, so a longer period is needed to stretch
                           the duration back to T14_h.
      p_gap_min          : smallest period the data gaps allow (see
                           gap_period_min), or None if t_obs/t0 not given.
                           t_obs (cadence times, days) and t0 (transit
                           centre, same epoch) must be given together.

    Caveat: eccentricity breaks the p_b0 floor.  A transit near apastron
    is slower and longer than circular, so the true period can be below
    p_b0.  The duration-implied periods also inherit the rho uncertainty
    directly: T14 ~ P^(1/3) * rho^(-1/3) at fixed b, so at fixed T14 the
    implied P is proportional to rho (a 2x denser star means a 2x longer
    period for the same duration).
    """
    if (t_obs is None) != (t0 is None):
        raise ValueError("t_obs and t0 must be given together (or neither)")
    result = {
        "p_b0": period_from_duration(T14_h, rho, b=0.0, depth=depth),
        "p_b05": period_from_duration(T14_h, rho, b=0.5, depth=depth),
        "p_b09": period_from_duration(T14_h, rho, b=0.9, depth=depth),
        "p_gap_min": None,
    }
    if t_obs is not None:
        result["p_gap_min"] = gap_period_min(t_obs, t0, T14_h)
    return result


def duration_flag(P, T14_obs_h, rho, depth=None):
    """Sanity-check an observed duration against its period and rho.

    Returns (ratio, flag) where ratio = T14_obs_h / t14_expected(P, rho,
    b=0, depth) and flag is one of:
      'ok'            0.15 <= ratio <= 1.5
      'too_long'      ratio > 1.5: longer than even a central transit
                      allows.  Likely an eclipsing binary on a giant or a
                      background blend; can also be an eccentric transit
                      near apastron, or a wrong rho.
      'very_grazing'  ratio < 0.15: chord much shorter than central, so
                      b is very close to 1+k (ratio is roughly
                      sqrt((1+k)^2 - b^2) / (1+k)).
      'invalid'       non-finite or non-positive P / T14_obs_h / rho, or
                      depth outside [0, 1).  Returns (nan, 'invalid')
                      instead of raising, for pipeline use.
    """
    try:
        P = float(P)
        T14_obs_h = float(T14_obs_h)
        rho = float(rho)
        _validate_depth(depth)
    except (TypeError, ValueError):
        return float("nan"), "invalid"
    if not (math.isfinite(P) and P > 0
            and math.isfinite(T14_obs_h) and T14_obs_h > 0
            and math.isfinite(rho) and rho > 0):
        return float("nan"), "invalid"
    ratio = T14_obs_h / t14_expected(P, rho, b=0.0, depth=depth)
    if ratio > 1.5:
        return ratio, "too_long"
    if ratio < 0.15:
        return ratio, "very_grazing"
    return ratio, "ok"

