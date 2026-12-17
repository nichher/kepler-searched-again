#!/usr/bin/env python3
"""Spot-aware transit depth from Kepler long-cadence PDCSAP light curves.

Intended repo location: tools/analysis/gp_depth.py, next to vet_events.py
(task 13).  Given a KIC number and an ephemeris (period, epoch MJD, T14),
this module

  1. downloads every long-cadence light-curve FITS file for the star,
     reusing vet_events.fetch(kic, cache) when that module is importable
     (in the repo it is; it needs astropy + matplotlib at import time).
     If vet_events cannot be imported (e.g. a bare numpy/scipy box), a
     local fallback with the same contract is used instead: same STScI
     S3 listing, manifest-trusted cache, per-process temp download,
     integrity check, atomic rename -- only the FITS integrity check /
     reader is a small stdlib binary-table parser instead of astropy.
     The fallback is noted in the run output ("fetch_source").
  2. keeps cadences with SAP_QUALITY == 0 and finite PDCSAP_FLUX /
     PDCSAP_FLUX_ERR, normalising flux and error by the per-quarter
     median (as vet_events.load does), TIME converted BKJD -> MJD;
  3. cuts a +-1.5 d window around every predicted transit centre and
     fits, jointly over all windows, a Gaussian process with a stellar
     rotation kernel plus a common-depth box transit.  The kernel is
     the celerite2 RotationTerm covariance evaluated directly with
     numpy (a mixture of two stochastically driven damped harmonic
     oscillators, at the rotation period and at half of it; see
     https://celerite2.readthedocs.io/en/latest/api/python/#celerite2.terms.RotationTerm),
     so no celerite2 / batman / lightkurve install is needed.  Windows
     are treated as independent GP realisations (they are ~one orbital
     period apart; cross-window phase coherence is not used).
  4. reports the depth and its error, the same estimator with the
     transit centres shifted to 40 random epochs (null test), and the
     depth per Kepler year (quarters 1-4, 5-8, 9-12, 13-17).

Model details
-------------
Mean model per window: a constant offset (one per quarter segment if a
window straddles a quarter boundary) minus depth * template, where the
template is a box of width T14 convolved with the 29.424 min long
cadence (template value = fraction of the cadence inside the box).
Depth is common to all transits; offsets and depth are linear and are
marginalised analytically (flat priors) given the GP hyperparameters.

Hyperparameters, fitted by maximising the marginal likelihood (plus
priors) with L-BFGS-B from several starts:
  sigma   GP standard deviation, free (log-uniform 10..50000 ppm)
  period  rotation period, log-normal prior centred on --rot-period
          (default 23.2 d) with sigma_log = 0.05 (~+-1.2 d)
  Q0, dQ  RotationTerm quality factors, log-normal priors centred on
          2 with sigma_log = 1.0 (weak; the +-1.5 d windows only weakly
          identify them, and the prior stops the GP collapsing to a
          short-timescale kernel that could absorb the transit)
  f       secondary-mode fraction, fixed at 0.5
  jitter  extra white noise added in quadrature to PDCSAP_FLUX_ERR,
          free (log-uniform 0.1..5000 ppm)

The reported depth error is the GLS error at the MAP hyperparameters,
i.e. conditional on them; hyperparameter uncertainty is not propagated.
The null test and the per-year depths likewise hold the hyperparameters
at the global MAP values and re-solve only the linear depth, so all
three numbers are the same estimator applied to different centre sets /
window subsets.  Null shifts are drawn uniformly in [2, P-2] d (seeded),
so a shifted template never sits within 2 d of a real transit.

Units: times MJD days, T14 hours, depths/errors ppm (positive = dip).

Importing this module does no network or file I/O.  Only numpy and
scipy are required; astropy is used for FITS reading if importable.

Masking another planet (task 18)
--------------------------------
--mask P,EPOCH_MJD,T14_H[,FACTOR] (repeatable) drops every cadence
whose centre lies within FACTOR*T14/2 of a transit centre of that
ephemeris (FACTOR defaults to 2), before windows are cut, so the
masked planet contributes to neither the depth nor the
hyperparameters.  The null shifts and per-year depths use the same
masked light curve.  The run reports cadences dropped and candidate
windows removed (windows that passed the cuts before masking and no
longer do), and the mask is written to the out-json so gp_vet.py and
gp_random_trials.py apply the same mask.  Without --mask the
behaviour is unchanged.

Usage
-----
    python3 gp_depth.py --kic 12166755 --period 22.91204228 \
        --epoch-mjd 54970.907567 --t14-h 2.5 --cache lc_cache \
        --out-json gp_depth_12166755.json
"""
import argparse
import fcntl
import json
import math
import os
import re
import struct
import sys
import urllib.request

import numpy as np
from scipy.optimize import minimize

S3 = "https://stpubdata.s3.amazonaws.com"
BKJD_TO_MJD = 2454833.0 - 2400000.5  # 54832.5; TIME in the FITS is BKJD
CAD_D = 29.4243814 / 1440.0          # Kepler long cadence, days
YEAR_QUARTERS = ((1, 4), (5, 8), (9, 12), (13, 17))


# ---------------------------------------------------------------------------
# Fetching: reuse vet_events.fetch() if importable, else a local equivalent
# ---------------------------------------------------------------------------

def _import_vet_fetch():
    """vet_events.fetch, or None if vet_events is not importable here."""
    try:
        from .vet_events import fetch  # package layout: tools.analysis.*
        return fetch
    except Exception:
        pass
    try:
        from vet_events import fetch  # sibling on sys.path / same directory
        return fetch
    except Exception:
        return None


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


def _fetch_fallback(kic, cache):
    """vet_events.fetch() contract without astropy (see module docstring)."""
    kp = "%09d" % int(kic)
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
        pre = "kepler/public/lightcurves/%s/%s/" % (kp[:4], kp)
        xml = _get("%s/?list-type=2&prefix=%s" % (S3, pre)).decode()
        if "<IsTruncated>false</IsTruncated>" not in xml:
            raise IOError("S3 listing for %s truncated or malformed" % kic)
        keys = sorted(set(re.findall(
            r"<Key>(%skplr%s-\d+_llc\.fits)</Key>" % (re.escape(pre), kp),
            xml)))
        if not keys:
            raise IOError("no light curves listed for %s" % kic)
        out = []
        for k in keys:
            p = os.path.join(d, os.path.basename(k))
            if not os.path.exists(p):
                tmp = "%s.%d.part" % (p, os.getpid())
                with open(tmp, "wb") as f:
                    f.write(_get("%s/%s" % (S3, k)))
                cols = _fits_bintable_columns(tmp)  # integrity check
                if not {"TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR",
                        "SAP_QUALITY"} <= set(cols):
                    raise IOError("%s: missing light-curve columns" % k)
                os.replace(tmp, p)
            out.append(p)
        with open(man + ".tmp", "w") as f:
            f.write("\n".join(os.path.basename(x) for x in out) + "\n")
        os.replace(man + ".tmp", man)
        return out


def fetch(kic, cache):
    """(files, source): all LLC FITS paths for a star, via vet_events if
    importable else the local fallback.  source says which was used."""
    vet_fetch = _import_vet_fetch()
    if vet_fetch is not None:
        return vet_fetch(kic, cache), "vet_events.fetch"
    return _fetch_fallback(kic, cache), "local fallback (vet_events unimportable)"


# ---------------------------------------------------------------------------
# Reading PDCSAP light curves (astropy if present, else stdlib FITS parser)
# ---------------------------------------------------------------------------

_FITS_FMT = {"B": ("B", 1), "I": ("h", 2), "J": ("i", 4), "K": ("q", 8),
             "E": ("f", 4), "D": ("d", 8), "A": ("s", 1), "L": ("B", 1)}


def _fits_header(f):
    """One FITS header unit from open binary file f -> dict of cards."""
    cards = {}
    while True:
        block = f.read(2880)
        if len(block) < 2880:
            raise IOError("truncated FITS header")
        done = False
        for i in range(0, 2880, 80):
            card = block[i:i + 80].decode("ascii", "replace")
            key = card[:8].strip()
            if key == "END":
                done = True
                break
            if card[8:10] == "= ":
                val = card[10:].split("/")[0].strip()
                if val.startswith("'"):
                    val = val.strip("'").strip()
                else:
                    try:
                        val = int(val)
                    except ValueError:
                        try:
                            val = float(val.replace("D", "E"))
                        except ValueError:
                            pass
                cards[key] = val
        if done:
            return cards


def _fits_skip_data(f, header):
    if int(header.get("NAXIS", 0)) == 0:
        return
    n = abs(int(header.get("BITPIX", 8))) // 8
    for i in range(1, int(header["NAXIS"]) + 1):
        n *= int(header.get("NAXIS%d" % i, 0))
    if str(header.get("XTENSION", "")).strip() in ("BINTABLE", "A3DTABLE"):
        # BITPIX=8, NAXIS1*NAXIS2 table bytes plus PCOUNT heap bytes
        n = (int(header["NAXIS1"]) * int(header["NAXIS2"])
             + int(header.get("PCOUNT", 0))) * int(header.get("GCOUNT", 1))
    f.seek(((n + 2879) // 2880) * 2880, os.SEEK_CUR)


def _fits_bintable_columns(path):
    """Column names of the first BINTABLE extension (integrity check)."""
    with open(path, "rb") as f:
        primary = _fits_header(f)
        _fits_skip_data(f, primary)
        ext = _fits_header(f)
    return [str(ext["TTYPE%d" % i]).strip()
            for i in range(1, int(ext["TFIELDS"]) + 1)]


def _read_llc_stdlib(path):
    """(quarter, {column: ndarray}) for a Kepler LLC FITS file, stdlib only.

    Handles the scalar numeric columns Kepler LLC files carry, with
    TSCALn/TZEROn applied.  Not a general FITS reader.
    """
    with open(path, "rb") as f:
        primary = _fits_header(f)
        _fits_skip_data(f, primary)
        ext = _fits_header(f)
        nrow, rowlen = int(ext["NAXIS2"]), int(ext["NAXIS1"])
        raw = f.read(nrow * rowlen)
    if len(raw) < nrow * rowlen:
        raise IOError("%s: truncated table" % path)
    cols, offset = {}, 0
    for i in range(1, int(ext["TFIELDS"]) + 1):
        name = str(ext["TTYPE%d" % i]).strip()
        form = str(ext["TFORM%d" % i]).strip().upper()
        m = re.match(r"(\d*)([BIJKEDA L])", form.replace(" ", ""))
        if not m or m.group(2) not in _FITS_FMT:
            raise IOError("%s: unsupported TFORM %r" % (path, form))
        repeat = int(m.group(1) or 1)
        code, size = _FITS_FMT[m.group(2)]
        nbytes = repeat * size
        if repeat == 1 and code != "s":
            # strided column read via a void view over the packed rows
            void = np.frombuffer(raw, dtype=np.dtype(
                {"names": ["x"], "formats": [np.dtype(">" + code)],
                 "offsets": [offset], "itemsize": rowlen}))
            arr = void["x"].astype(np.float64 if code in "fd" else np.int64)
            tscal = float(ext.get("TSCAL%d" % i, 1.0))
            tzero = float(ext.get("TZERO%d" % i, 0.0))
            if tscal != 1.0 or tzero != 0.0:
                arr = arr.astype(np.float64) * tscal + tzero
            cols[name] = arr
        offset += nbytes
    return int(primary.get("QUARTER", -1)), cols


def load_pdcsap(files):
    """Kept cadences from LLC FITS files.

    Returns dict with t (MJD), y (ppm relative to per-quarter median),
    err (ppm), quarter, n_total, quarters.  A cadence is kept iff
    SAP_QUALITY == 0 (QUALITY accepted as fallback) and TIME,
    PDCSAP_FLUX, PDCSAP_FLUX_ERR are finite with err > 0.
    """
    try:
        from astropy.io import fits
    except Exception:
        fits = None
    T, Y, E, Q = [], [], [], []
    n_total = 0
    for path in files:
        if fits is not None:
            with fits.open(path) as h:
                quarter = int(h[0].header.get("QUARTER", -1))
                data = h[1].data
                names = h[1].columns.names
                qcol = "SAP_QUALITY" if "SAP_QUALITY" in names else "QUALITY"
                t = np.asarray(data["TIME"], float)
                flux = np.asarray(data["PDCSAP_FLUX"], float)
                err = np.asarray(data["PDCSAP_FLUX_ERR"], float)
                qual = np.asarray(data[qcol])
        else:
            quarter, cols = _read_llc_stdlib(path)
            qcol = "SAP_QUALITY" if "SAP_QUALITY" in cols else "QUALITY"
            t, flux = cols["TIME"], cols["PDCSAP_FLUX"]
            err, qual = cols["PDCSAP_FLUX_ERR"], cols[qcol]
        n_total += t.size
        med = np.nanmedian(flux)
        if not np.isfinite(med) or med == 0:
            continue
        keep = (np.isfinite(t) & np.isfinite(flux) & np.isfinite(err)
                & (err > 0) & (qual == 0))
        T.append(t[keep] + BKJD_TO_MJD)
        Y.append((flux[keep] / med - 1.0) * 1e6)
        E.append(err[keep] / abs(med) * 1e6)
        Q.append(np.full(int(keep.sum()), quarter, dtype=int))
    t = np.concatenate(T)
    order = np.argsort(t)
    return {"t": t[order], "y": np.concatenate(Y)[order],
            "err": np.concatenate(E)[order],
            "quarter": np.concatenate(Q)[order],
            "n_total": int(n_total),
            "quarters": sorted({int(q) for q in np.concatenate(Q)})}


# ---------------------------------------------------------------------------
# Windows and transit template
# ---------------------------------------------------------------------------

def box_template(t, tc, t14_h):
    """Box transit of width T14 convolved with the long cadence.

    Value at cadence centre t is the fraction of [t-CAD/2, t+CAD/2]
    inside [tc-T14/2, tc+T14/2], in [0, 1].
    """
    half = 0.5 * t14_h / 24.0
    lo = np.maximum(t - 0.5 * CAD_D, tc - half)
    hi = np.minimum(t + 0.5 * CAD_D, tc + half)
    return np.clip(hi - lo, 0.0, None) / CAD_D


class Window:
    """One +-half_d window: cadences, template, quarter segments."""
    __slots__ = ("tc", "t", "y", "err", "template", "quarter", "tau",
                 "seg", "n_in")

    def __init__(self, tc, t, y, err, template, quarter):
        self.tc, self.t, self.y, self.err = tc, t, y, err
        self.template, self.quarter = template, quarter
        self.tau = np.abs(t[:, None] - t[None, :])
        # offset segment id per cadence (new segment at quarter change)
        self.seg = np.zeros(t.size, dtype=int)
        self.seg[1:] = np.cumsum(quarter[1:] != quarter[:-1])
        self.n_in = int((template > 0.1).sum())


def extract_windows(lc, centres, t14_h, half_d=1.5, min_in=2, min_n=30):
    """Windows around centres with enough in-transit and total cadences.

    Windows failing the cuts (transit in a gap, window mostly missing)
    are dropped entirely, so they contribute neither depth nor
    hyperparameter information.
    """
    t, y, err, quarter = lc["t"], lc["y"], lc["err"], lc["quarter"]
    out = []
    for tc in centres:
        m = np.abs(t - tc) <= half_d
        if m.sum() < min_n:
            continue
        template = box_template(t[m], tc, t14_h)
        if (template > 0.1).sum() < min_in:
            continue
        out.append(Window(tc, t[m], y[m], err[m], template, quarter[m]))
    return out


def transit_centres(t_min, t_max, period, epoch_mjd):
    """epoch + n*period for integer n, inside [t_min, t_max]."""
    n0 = math.ceil((t_min - epoch_mjd) / period)
    n1 = math.floor((t_max - epoch_mjd) / period)
    return epoch_mjd + period * np.arange(n0, n1 + 1)


# ---------------------------------------------------------------------------
# Masking another ephemeris (--mask, task 18)
# ---------------------------------------------------------------------------

def parse_mask(spec):
    """'P,EPOCH_MJD,T14_H[,FACTOR]' (or an equivalent dict) -> mask dict.

    FACTOR defaults to 2.  Raises ValueError on a malformed spec.
    """
    if isinstance(spec, dict):
        try:
            mask = {"period_d": float(spec["period_d"]),
                    "epoch_mjd": float(spec["epoch_mjd"]),
                    "t14_h": float(spec["t14_h"]),
                    "factor": float(spec.get("factor", 2.0))}
        except (KeyError, TypeError, ValueError) as e:
            raise ValueError("bad mask dict %r: %s" % (spec, e))
    else:
        parts = str(spec).split(",")
        if len(parts) not in (3, 4):
            raise ValueError(
                "--mask wants P,EPOCH_MJD,T14_H[,FACTOR], got %r" % (spec,))
        try:
            vals = [float(x) for x in parts]
        except ValueError:
            raise ValueError("--mask values must be numbers, got %r" % (spec,))
        mask = {"period_d": vals[0], "epoch_mjd": vals[1],
                "t14_h": vals[2],
                "factor": vals[3] if len(vals) == 4 else 2.0}
    if not all(math.isfinite(v) for v in mask.values()):
        raise ValueError("--mask values must be finite, got %r" % (spec,))
    if mask["period_d"] <= 0 or mask["t14_h"] <= 0 or mask["factor"] <= 0:
        raise ValueError(
            "--mask period, T14 and FACTOR must be positive, got %r" % (spec,))
    return mask


def mask_drop(t, masks):
    """Boolean array over cadence centres t: True where a mask drops it.

    A cadence is dropped iff its centre is within FACTOR*T14/2 of a
    transit centre epoch + n*period of any mask (phase distance).
    """
    t = np.asarray(t, dtype=float)
    drop = np.zeros(t.size, dtype=bool)
    for spec in masks or []:
        m = parse_mask(spec)
        half_d = 0.5 * m["factor"] * m["t14_h"] / 24.0
        dt = (t - m["epoch_mjd"] + 0.5 * m["period_d"]) % m["period_d"] \
            - 0.5 * m["period_d"]
        drop |= np.abs(dt) <= half_d
    return drop


def apply_masks(lc, masks):
    """(masked_lc, stats): lc with masked cadences dropped.

    masks is a list of specs/dicts as parse_mask accepts; empty/None
    returns lc unchanged.  stats counts cadences dropped in total and
    per mask (a cadence hit by two masks counts once in the total).
    """
    masks = [parse_mask(m) for m in (masks or [])]
    if not masks:
        return lc, {"cadences_dropped": 0, "per_mask": []}
    drop = mask_drop(lc["t"], masks)
    keep = ~drop
    masked = dict(lc)
    for key in ("t", "y", "err", "quarter"):
        masked[key] = lc[key][keep]
    stats = {"cadences_dropped": int(drop.sum()),
             "per_mask": [dict(m, cadences_dropped=int(
                 mask_drop(lc["t"], [m]).sum())) for m in masks]}
    return masked, stats


# ---------------------------------------------------------------------------
# Rotation kernel (celerite2 RotationTerm covariance, evaluated densely)
# ---------------------------------------------------------------------------

def _sho_covariance(tau, var, q, omega):
    """Covariance of one underdamped SHO term with variance var (Q > 1/2)."""
    eta = math.sqrt(1.0 - 1.0 / (4.0 * q * q))
    return var * np.exp(-omega * tau / (2.0 * q)) * (
        np.cos(eta * omega * tau)
        + np.sin(eta * omega * tau) / (2.0 * eta * q))


def rotation_kernel(tau, sigma, period, q0, dq, f=0.5):
    """celerite2 RotationTerm covariance at lags tau (days).

    sigma: process std (ppm here); period: rotation period (d);
    q0, dq, f as in celerite2.terms.RotationTerm.  k(0) = sigma**2.
    """
    q1 = 0.5 + q0 + dq
    q2 = 0.5 + q0
    omega1 = 4.0 * math.pi * q1 / (period * math.sqrt(4.0 * q1 * q1 - 1.0))
    omega2 = 2.0 * omega1
    var1 = sigma ** 2 / (1.0 + f)
    var2 = f * sigma ** 2 / (1.0 + f)
    return (_sho_covariance(tau, var1, q1, omega1)
            + _sho_covariance(tau, var2, q2, omega2))


# ---------------------------------------------------------------------------
# Joint fit: marginalise offsets + common depth, optimise hyperparameters
# ---------------------------------------------------------------------------

# theta = (log sigma_ppm, log period_d, log Q0, log dQ, log jitter_ppm)
_BOUNDS = [(math.log(10.0), math.log(50000.0)),
           (math.log(15.0), math.log(35.0)),
           (math.log(0.05), math.log(100.0)),
           (math.log(0.05), math.log(100.0)),
           (math.log(0.1), math.log(5000.0))]


def _unpack(theta):
    sigma, period, q0, dq, jitter = (math.exp(v) for v in theta)
    return sigma, period, q0, dq, jitter


def _profile(windows, theta):
    """Depth GLS + marginal log-likelihood at fixed hyperparameters.

    Returns (depth_ppm, depth_err_ppm, loglik) with per-segment offsets
    and the common depth marginalised under flat priors.
    """
    sigma, period, q0, dq, jitter = _unpack(theta)
    schur = rhs = quad = logdet = 0.0
    n_tot = p_tot = 0
    for w in windows:
        cov = rotation_kernel(w.tau, sigma, period, q0, dq)
        cov[np.diag_indices_from(cov)] += w.err ** 2 + jitter ** 2
        try:
            chol = np.linalg.cholesky(cov)
        except np.linalg.LinAlgError:
            return np.nan, np.nan, -np.inf
        g = -w.template                      # mean = offsets + depth * g
        nseg = int(w.seg.max()) + 1
        xo = np.zeros((w.t.size, nseg))
        xo[np.arange(w.t.size), w.seg] = 1.0
        # Solve C^-1 [y, g, Xo] via the Cholesky factor.
        rhs_mat = np.column_stack([w.y, g, xo])
        sol = np.linalg.solve(chol.T, np.linalg.solve(chol, rhs_mat))
        ci_y, ci_g, ci_xo = sol[:, 0], sol[:, 1], sol[:, 2:]
        m_mat = xo.T @ ci_xo                 # Xo^T C^-1 Xo
        m_mat = 0.5 * (m_mat + m_mat.T)
        try:
            m_chol = np.linalg.cholesky(m_mat)
        except np.linalg.LinAlgError:
            return np.nan, np.nan, -np.inf
        # Residualise y and g against the offsets in the C^-1 metric.
        b_g = xo.T @ ci_g
        b_y = xo.T @ ci_y
        sol_g = np.linalg.solve(m_chol.T, np.linalg.solve(m_chol, b_g))
        sol_y = np.linalg.solve(m_chol.T, np.linalg.solve(m_chol, b_y))
        schur += float(g @ ci_g - b_g @ sol_g)
        rhs += float(g @ ci_y - b_g @ sol_y)
        quad += float(w.y @ ci_y - b_y @ sol_y)
        logdet += float(2.0 * np.sum(np.log(np.diag(chol)))
                        + 2.0 * np.sum(np.log(np.diag(m_chol))))
        n_tot += w.t.size
        p_tot += nseg
    if schur <= 0:
        return np.nan, np.nan, -np.inf
    depth = rhs / schur
    loglik = -0.5 * (quad - rhs * rhs / schur + logdet + math.log(schur)
                     + (n_tot - p_tot - 1) * math.log(2.0 * math.pi))
    return depth, 1.0 / math.sqrt(schur), loglik


def _log_prior(theta, rot_period):
    _, log_period, log_q0, log_dq, _ = theta
    return (-0.5 * ((log_period - math.log(rot_period)) / 0.05) ** 2
            - 0.5 * ((log_q0 - math.log(2.0)) / 1.0) ** 2
            - 0.5 * ((log_dq - math.log(2.0)) / 1.0) ** 2)


def fit_gp_depth(windows, rot_period=23.2):
    """MAP hyperparameters + depth for a set of windows.

    Returns dict: depth_ppm, depth_err_ppm, hyper (sigma_ppm, period_d,
    q0, dq, f, jitter_ppm), log_posterior, theta, n_windows, n_cadences,
    n_in_transit.
    """
    if not windows:
        raise ValueError("no windows to fit")
    y_all = np.concatenate([w.y for w in windows])
    sigma0 = float(np.clip(1.4826 * np.median(
        np.abs(y_all - np.median(y_all))), 100.0, 20000.0))
    err0 = float(np.median(np.concatenate([w.err for w in windows])))

    def neg_log_post(theta):
        _, _, loglik = _profile(windows, theta)
        if not np.isfinite(loglik):
            return 1e30
        return -(loglik + _log_prior(theta, rot_period))

    best = None
    for q_start in (0.5, 2.0, 10.0):
        theta0 = np.array([math.log(sigma0), math.log(rot_period),
                           math.log(q_start), math.log(q_start),
                           math.log(max(err0, 1.0))])
        res = minimize(neg_log_post, theta0, method="L-BFGS-B",
                       bounds=_BOUNDS,
                       options={"maxiter": 200})
        if best is None or res.fun < best.fun:
            best = res
    depth, depth_err, loglik = _profile(windows, best.x)
    sigma, period, q0, dq, jitter = _unpack(best.x)
    return {"depth_ppm": float(depth), "depth_err_ppm": float(depth_err),
            "hyper": {"sigma_ppm": sigma, "period_d": period, "q0": q0,
                      "dq": dq, "f": 0.5, "jitter_ppm": jitter},
            "theta": [float(v) for v in best.x],
            "log_posterior": float(-best.fun),
            "log_likelihood": float(loglik),
            "n_windows": len(windows),
            "n_cadences": int(sum(w.t.size for w in windows)),
            "n_in_transit": int(sum(w.n_in for w in windows)),
            "optimizer_success": bool(best.success),
            "optimizer_message": str(best.message)}


def depth_at_hyper(windows, theta):
    """(depth, err) with hyperparameters held fixed (null / per-year)."""
    depth, err, _ = _profile(windows, np.asarray(theta, dtype=float))
    return float(depth), float(err)


def null_test(lc, centres, period, t14_h, theta, n_null=40, seed=12166755,
              half_d=1.5):
    """Depth at n_null random epoch shifts, hyperparameters fixed.

    Shifts uniform in [2, P-2] d so no shifted template is within 2 d
    of a real transit.  Returns shifts, depths, errs, window counts.
    """
    rng = np.random.default_rng(seed)
    shifts = rng.uniform(2.0, period - 2.0, size=n_null)
    depths, errs, n_win = [], [], []
    for shift in shifts:
        windows = extract_windows(lc, centres + shift, t14_h, half_d=half_d)
        depth, err = depth_at_hyper(windows, theta)
        depths.append(depth)
        errs.append(err)
        n_win.append(len(windows))
    return {"shifts_d": [float(s) for s in shifts],
            "depths_ppm": depths, "errs_ppm": errs, "n_windows": n_win,
            "seed": seed}


def depth_by_year(windows, theta):
    """Depth per Kepler year (quarters 1-4, 5-8, 9-12, 13-17).

    A window belongs to the year of the quarter holding most of its
    in-transit cadences.  Hyperparameters fixed at the global MAP.
    """
    out = []
    for q_lo, q_hi in YEAR_QUARTERS:
        subset = []
        for w in windows:
            in_q = w.quarter[w.template > 0.1]
            if in_q.size == 0:
                continue
            mode_q = int(np.bincount(in_q).argmax())
            if q_lo <= mode_q <= q_hi:
                subset.append(w)
        if subset:
            depth, err = depth_at_hyper(subset, theta)
        else:
            depth, err = float("nan"), float("nan")
        out.append({"quarters": [q_lo, q_hi], "depth_ppm": depth,
                    "depth_err_ppm": err, "n_windows": len(subset),
                    "n_cadences": int(sum(w.t.size for w in subset)),
                    "n_in_transit": int(sum(w.n_in for w in subset))})
    return out


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def analyse(kic, period, epoch_mjd, t14_h, cache, rot_period=23.2,
            n_null=40, seed=12166755, half_d=1.5, masks=None):
    masks = [parse_mask(m) for m in (masks or [])]
    files, source = fetch(kic, cache)
    lc_raw = load_pdcsap(files)
    centres = transit_centres(lc_raw["t"].min(), lc_raw["t"].max(),
                              period, epoch_mjd)
    lc, mask_stats = apply_masks(lc_raw, masks)
    windows = extract_windows(lc, centres, t14_h, half_d=half_d)
    if masks:
        windows_before = extract_windows(lc_raw, centres, t14_h,
                                         half_d=half_d)
        drop = mask_drop(lc_raw["t"], masks)
        kept_tc = {round(w.tc, 9) for w in windows}
        mask_stats.update({
            "candidate_windows_before": len(windows_before),
            "candidate_windows_after": len(windows),
            "candidate_windows_removed": int(sum(
                round(w.tc, 9) not in kept_tc for w in windows_before)),
            "candidate_windows_with_cadences_dropped": int(sum(
                bool(drop[np.abs(lc_raw["t"] - w.tc) <= half_d].any())
                for w in windows_before)),
            "candidate_in_transit_cadences_dropped": int(sum(
                int((drop[np.abs(lc_raw["t"] - w.tc) <= half_d]
                     & (w.template > 0.1)).sum())
                for w in windows_before)),
        })
    fit = fit_gp_depth(windows, rot_period=rot_period)
    null = null_test(lc, centres, period, t14_h, fit["theta"],
                     n_null=n_null, seed=seed, half_d=half_d)
    years = depth_by_year(windows, fit["theta"])
    null_depths = np.asarray(null["depths_ppm"])
    return {
        "kic": int(kic), "period_d": period, "epoch_mjd": epoch_mjd,
        "t14_h": t14_h, "rot_period_prior_d": rot_period,
        "fetch_source": source, "n_files": len(files),
        "quarters_present": lc_raw["quarters"],
        "n_cadences_total": lc["n_total"],
        "n_cadences_kept": int(lc_raw["t"].size),
        "t_min_mjd": float(lc_raw["t"].min()),
        "t_max_mjd": float(lc_raw["t"].max()),
        "median_err_ppm": float(np.median(lc_raw["err"])),
        "mask": masks, "mask_stats": mask_stats,
        "n_transits_predicted": int(centres.size),
        "fit": fit, "null": null,
        "null_summary": {
            "mean_ppm": float(np.mean(null_depths)),
            "std_ppm": float(np.std(null_depths, ddof=1)),
            "median_ppm": float(np.median(null_depths)),
            "p16_ppm": float(np.percentile(null_depths, 16)),
            "p84_ppm": float(np.percentile(null_depths, 84)),
            "min_ppm": float(np.min(null_depths)),
            "max_ppm": float(np.max(null_depths)),
            "n_ge_real": int((null_depths >= fit["depth_ppm"]).sum()),
            "n_abs_ge_real": int(
                (np.abs(null_depths) >= abs(fit["depth_ppm"])).sum()),
            "median_err_ppm": float(np.median(null["errs_ppm"])),
            "n_windows_min": int(min(null["n_windows"])),
            "n_windows_max": int(max(null["n_windows"])),
        },
        "by_year": years,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--kic", type=int, required=True)
    ap.add_argument("--period", type=float, required=True, help="days")
    ap.add_argument("--epoch-mjd", type=float, required=True)
    ap.add_argument("--t14-h", type=float, required=True)
    ap.add_argument("--cache", default="lc_cache")
    ap.add_argument("--rot-period", type=float, default=23.2,
                    help="rotation-period prior centre, days")
    ap.add_argument("--n-null", type=int, default=40)
    ap.add_argument("--seed", type=int, default=12166755)
    ap.add_argument("--half-window-d", type=float, default=1.5)
    ap.add_argument("--mask", action="append", default=[],
                    metavar="P,EPOCH_MJD,T14_H[,FACTOR]",
                    help="drop cadences within FACTOR*T14/2 (default "
                         "FACTOR 2) of this ephemeris's transits; "
                         "repeatable")
    ap.add_argument("--out-json", default=None)
    a = ap.parse_args(argv)

    try:
        masks = [parse_mask(m) for m in a.mask]
    except ValueError as e:
        ap.error(str(e))
    r = analyse(a.kic, a.period, a.epoch_mjd, a.t14_h, a.cache,
                rot_period=a.rot_period, n_null=a.n_null, seed=a.seed,
                half_d=a.half_window_d, masks=masks)
    fit, ns = r["fit"], r["null_summary"]
    print("KIC %d  P=%.8f d  epoch MJD %.6f  T14=%.2f h"
          % (r["kic"], r["period_d"], r["epoch_mjd"], r["t14_h"]))
    print("fetch: %s; %d files, quarters %s, %d/%d cadences kept"
          % (r["fetch_source"], r["n_files"], r["quarters_present"],
             r["n_cadences_kept"], r["n_cadences_total"]))
    for m, ms in zip(r["mask"], r["mask_stats"]["per_mask"]):
        print("mask P=%.8f d epoch MJD %.6f T14=%.2f h FACTOR=%.3g: "
              "%d cadences dropped"
              % (m["period_d"], m["epoch_mjd"], m["t14_h"], m["factor"],
                 ms["cadences_dropped"]))
    if r["mask"]:
        ms = r["mask_stats"]
        print("mask total: %d cadences dropped; candidate windows "
              "%d -> %d (%d removed, %d with cadences dropped, "
              "%d in-transit cadences dropped)"
              % (ms["cadences_dropped"], ms["candidate_windows_before"],
                 ms["candidate_windows_after"],
                 ms["candidate_windows_removed"],
                 ms["candidate_windows_with_cadences_dropped"],
                 ms["candidate_in_transit_cadences_dropped"]))
    print("transits predicted %d, windows used %d (%d cadences, %d in-transit)"
          % (r["n_transits_predicted"], fit["n_windows"],
             fit["n_cadences"], fit["n_in_transit"]))
    print("GP hyper: sigma=%.0f ppm period=%.3f d Q0=%.3g dQ=%.3g f=0.5 "
          "jitter=%.0f ppm" % (fit["hyper"]["sigma_ppm"],
                               fit["hyper"]["period_d"], fit["hyper"]["q0"],
                               fit["hyper"]["dq"], fit["hyper"]["jitter_ppm"]))
    print("DEPTH = %.1f +- %.1f ppm" % (fit["depth_ppm"],
                                        fit["depth_err_ppm"]))
    print("null (%d shifts): mean %.1f std %.1f median %.1f "
          "[p16 %.1f, p84 %.1f] min %.1f max %.1f ppm; %d >= real, "
          "%d |.| >= |real|; median null err %.1f ppm"
          % (len(r["null"]["depths_ppm"]), ns["mean_ppm"], ns["std_ppm"],
             ns["median_ppm"], ns["p16_ppm"], ns["p84_ppm"], ns["min_ppm"],
             ns["max_ppm"], ns["n_ge_real"], ns["n_abs_ge_real"],
             ns["median_err_ppm"]))
    for yr in r["by_year"]:
        print("quarters %2d-%2d: %8.1f +- %6.1f ppm  (%d windows, "
              "%d in-transit cadences)"
              % (yr["quarters"][0], yr["quarters"][1], yr["depth_ppm"],
                 yr["depth_err_ppm"], yr["n_windows"], yr["n_in_transit"]))
    if a.out_json:
        with open(a.out_json, "w") as f:
            json.dump(r, f, indent=2)
        print("wrote %s" % a.out_json)
    return 0


if __name__ == "__main__":
    sys.exit(main())
