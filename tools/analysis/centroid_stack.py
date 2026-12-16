#!/usr/bin/env python3
"""Stack Kepler MOM_CENTR in/out of transit to locate a transit source.

Intended repo location: tools/analysis/centroid_stack.py, next to
gp_depth.py (tasks 13/18), whose fetch() and mask convention it reuses
when importable.

Question it answers: if a dip of observed depth delta (fraction of the
total aperture flux) comes from a source offset by vector s (arcsec)
from the target, the flux-weighted centroid moves during transit by

    shift ~= -delta * s          (away from the dimming source)

to first order in delta and in the source flux fraction.  If the dip
is on the target itself the shift is ~0 (more precisely
+delta * f_companion * s_companion, negligible for faint companions).
So a stacked centroid shift measured to ~0.05 mas can test blend
hypotheses for shallow signals: e.g. delta = 88 ppm from a source
1.6 arcsec away predicts a 0.14 mas shift away from that source.

Method (gp_vet-style windows):
  1. Load every long-cadence file for the star; keep SAP_QUALITY == 0
     cadences with finite TIME / MOM_CENTR1/2 / POS_CORR1/2.
  2. Convert MOM_CENTR (CCD column/row, pixels) and POS_CORR (pixels)
     to sky offsets (arcsec east/north) with each file's APERTURE
     extension WCS (PC matrix and CDELT; TAN intermediate
     coordinates are already sky degrees, no cos(dec) factor).
     Only the derivative of the WCS is needed for shifts, so the
     absolute reference pixel cancels.
  3. Optionally mask another planet's transits (--mask, same
     P,EPOCH_MJD,T14_H[,FACTOR] convention as gp_depth.py).
  4. Cut +-half_days windows around each predicted transit centre.  A
     window is used only with >= 2 cadences of template > 0.5 and
     >= min_oot_side (default 10, ~5 h) cadences with template == 0 on
     EACH side of the transit (no separate total-cadence minimum: two
     10-cadence baselines already fix the window's offset and slope),
     so the per-window
     offset/slope is interpolated across the transit rather than
     extrapolated from one side; half_days must leave room for that
     (half_days >= T14/2 + (min_oot_side + 1) cadences).  Fit, jointly
     over all windows, east and north with one shared design and one
     shared cadence set:

         centroid = window offset + window slope * dt
                    + per-quarter POS_CORR coefficients (2 per quarter)
                    + shift * template

     where template is the box of width T14 convolved with the
     29.424 min long cadence.  The per-window offset/slope absorbs
     slow drift (thermal, velocity aberration); POS_CORR absorbs
     pointing motion, which dominates the raw MOM_CENTR wander
     (~0.03-0.1 pix over a quarter, vs ~2e-4 pix cadence-to-cadence).
     The fit is by SVD of the column-normalised design; a rank-deficient
     design or condition number > 1e8 makes the result indeterminate.
  5. Errors three ways: formal OLS (2x2, from the residual covariance of
     the two axes), jackknife over windows (2x2: each deleted window
     gives an (east, north) vector), and empirical nulls (same fit at
     epochs offset by phase U[m, 1-m] of the period, m = (half_days +
     T14/2 + 1 cadence) / P, so no null window holds the real transit;
     for periods too short for that, m = (T14 + 2 cadences) / P and the
     real transit gets its own template column in the null fits, so the
     null windows keep the same cadences (and gaps) as the data instead
     of having holes cut where the real transits fall).  Draws that
     cannot be fitted are redrawn; the report says how many nulls were
     obtained of those asked for and warns when that is fewer.  The
     formal error alone is
     optimistic -- residual centroid noise is correlated and occasional
     cadence jumps survive quality flags -- so quote the jackknife/null
     scale.  For a neighbour direction u the report gives
     z = (shift . u) / sqrt(u^T C u) with the jackknife covariance C, and
     the same against the predicted blend shift.  An iterative sigma
     clip (default 6 x MAD of residuals per axis, up to 3 passes; a
     cadence clipped on either axis leaves both) removes jump cadences,
     and the reported shift always comes from one final fit on the final
     sample; the same clipping is applied to the null fits.

Limits: periods shorter than 2 * half_days (windows would overlap) are
reported as INDETERMINATE (exit code 3), as is any ephemeris with fewer
than 3 usable windows.  Since half_days >= T14/2 + (min_oot_side + 1)
cadences, periods below T14 + 2 * (min_oot_side + 1) cadences (~0.45 d
+ T14 with the default 10) can never be measured here; they need
multi-event blocks or a global phase model with drift terms, which is
not implemented.  For periods of ~0.5-3 d pass a smaller --half-days.

Units: times MJD, T14 hours, shifts milliarcsec (mas) in the report,
arcsec internally.  Only numpy is required; astropy is used for FITS
reading if importable, else a small stdlib binary-table parser (the
same approach as gp_depth.py) reads the columns and APERTURE WCS.
Importing this module does no network or file I/O.
"""

import argparse
import json
import os
import re
import sys

import numpy as np

BKJD_TO_MJD = 2454833.0 - 2400000.5
CAD_D = 29.424 / 60.0 / 24.0          # long cadence, days
KEPLER_PIX_ARCSEC = 3.98


# ---------------------------------------------------------------------------
# FITS reading (astropy if present, else stdlib)
# ---------------------------------------------------------------------------

_FITS_FMT = {"B": ("B", 1), "I": ("h", 2), "J": ("i", 4), "K": ("q", 8),
             "E": ("f", 4), "D": ("d", 8), "A": ("s", 1), "L": ("B", 1)}


def _fits_header(f):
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
        n = (int(header["NAXIS1"]) * int(header["NAXIS2"])
             + int(header.get("PCOUNT", 0))) * int(header.get("GCOUNT", 1))
    f.seek(((n + 2879) // 2880) * 2880, os.SEEK_CUR)


def _read_llc_stdlib(path):
    """(quarter, {column: ndarray}, aperture_header) for a Kepler LLC file."""
    with open(path, "rb") as f:
        primary = _fits_header(f)
        _fits_skip_data(f, primary)
        ext = _fits_header(f)
        nrow, rowlen = int(ext["NAXIS2"]), int(ext["NAXIS1"])
        data_start = f.tell()
        raw = f.read(nrow * rowlen)
        padded = ((nrow * rowlen + int(ext.get("PCOUNT", 0)) + 2879)
                  // 2880) * 2880
        f.seek(data_start + padded)
        aperture = _fits_header(f)
    if len(raw) < nrow * rowlen:
        raise IOError("%s: truncated table" % path)
    cols, offset = {}, 0
    for i in range(1, int(ext["TFIELDS"]) + 1):
        name = str(ext["TTYPE%d" % i]).strip()
        form = str(ext["TFORM%d" % i]).strip().upper()
        m = re.match(r"(\d*)([BIJKEDAL])", form.replace(" ", ""))
        if not m or m.group(2) not in _FITS_FMT:
            raise IOError("%s: unsupported TFORM %r" % (path, form))
        repeat = int(m.group(1) or 1)
        code, size = _FITS_FMT[m.group(2)]
        if repeat == 1 and code != "s":
            void = np.frombuffer(raw, dtype=np.dtype(
                {"names": ["x"], "formats": [np.dtype(">" + code)],
                 "offsets": [offset], "itemsize": rowlen}))
            arr = void["x"].astype(np.float64 if code in "fd" else np.int64)
            tscal = float(ext.get("TSCAL%d" % i, 1.0))
            tzero = float(ext.get("TZERO%d" % i, 0.0))
            if tscal != 1.0 or tzero != 0.0:
                arr = arr.astype(np.float64) * tscal + tzero
            cols[name] = arr
        offset += repeat * size
    return int(primary.get("QUARTER", -1)), cols, aperture


def _read_llc(path):
    try:
        from astropy.io import fits
    except Exception:
        return _read_llc_stdlib(path)
    with fits.open(path) as h:
        quarter = int(h[0].header.get("QUARTER", -1))
        data = h[1].data
        cols = {name: np.asarray(data[name]) for name in data.names}
        aperture = dict(h[2].header)
    return quarter, cols, aperture


def wcs_matrix(aperture):
    """2x2 matrix mapping (dcol, drow) pixels -> (east, north) arcsec."""
    pc = np.array([[float(aperture["PC1_1"]), float(aperture["PC1_2"])],
                   [float(aperture["PC2_1"]), float(aperture["PC2_2"])]])
    cd = np.diag([float(aperture["CDELT1"]), float(aperture["CDELT2"])])
    # TAN projection: the intermediate coordinates CDELT.PC.(p-CRPIX)
    # are already in degrees on the sky (east coordinate is
    # cos(dec)*dRA to first order), so no extra cos(dec) factor.
    return 3600.0 * cd @ pc


def parse_mask(spec):
    """'P,EPOCH_MJD,T14_H[,FACTOR]' -> tuple (gp_depth convention)."""
    parts = [float(x) for x in spec.split(",")]
    if len(parts) == 3:
        parts.append(2.0)
    if len(parts) != 4:
        raise ValueError("mask must be P,EPOCH_MJD,T14_H[,FACTOR]: %r" % spec)
    return _validate_mask(tuple(parts))


def _validate_mask(mask):
    """(P, epoch_mjd, t14_h, factor): finite, P/T14/factor > 0."""
    if len(mask) != 4:
        raise ValueError("mask must have 4 values (P, EPOCH_MJD, T14_H, "
                         "FACTOR): %r" % (mask,))
    mp, mepoch, mt14, mfactor = (float(x) for x in mask)
    if not all(np.isfinite([mp, mepoch, mt14, mfactor])):
        raise ValueError("mask values must be finite: %r" % (mask,))
    if mp <= 0 or mt14 <= 0 or mfactor <= 0:
        raise ValueError("mask period, T14 and factor must be > 0: %r"
                         % (mask,))
    return (mp, mepoch, mt14, mfactor)


def load_centroids(files, masks=()):
    """Kept cadences: dict t (MJD), quarter, east/north centroid (arcsec,
    arbitrary per-quarter zero point), pos_east/pos_north (arcsec)."""
    T, Q, E, N, PE, PN = [], [], [], [], [], []
    n_total = n_masked = 0
    masks = [_validate_mask(m) for m in masks]
    for path in files:
        quarter, cols, aperture = _read_llc(path)
        t = np.asarray(cols["TIME"], float) + BKJD_TO_MJD
        qcol = "SAP_QUALITY" if "SAP_QUALITY" in cols else "QUALITY"
        qual = np.asarray(cols[qcol])
        c1 = np.asarray(cols["MOM_CENTR1"], float)
        c2 = np.asarray(cols["MOM_CENTR2"], float)
        p1 = np.asarray(cols["POS_CORR1"], float)
        p2 = np.asarray(cols["POS_CORR2"], float)
        n_total += t.size
        keep = (qual == 0) & np.isfinite(t) & np.isfinite(c1) \
            & np.isfinite(c2) & np.isfinite(p1) & np.isfinite(p2)
        for (mp, mepoch, mt14, mfactor) in masks:
            phase = ((t - mepoch + 0.5 * mp) % mp) - 0.5 * mp
            drop = np.abs(phase) <= mfactor * mt14 / 48.0
            n_masked += int((keep & drop).sum())
            keep &= ~drop
        m = wcs_matrix(aperture)
        east = m[0, 0] * c1 + m[0, 1] * c2
        north = m[1, 0] * c1 + m[1, 1] * c2
        pe = m[0, 0] * p1 + m[0, 1] * p2
        pn = m[1, 0] * p1 + m[1, 1] * p2
        T.append(t[keep]); Q.append(np.full(int(keep.sum()), quarter, int))
        E.append(east[keep]); N.append(north[keep])
        PE.append(pe[keep]); PN.append(pn[keep])
    t = np.concatenate(T)
    order = np.argsort(t)
    return {"t": t[order], "quarter": np.concatenate(Q)[order],
            "east": np.concatenate(E)[order],
            "north": np.concatenate(N)[order],
            "pos_east": np.concatenate(PE)[order],
            "pos_north": np.concatenate(PN)[order],
            "n_total": int(n_total), "n_masked": int(n_masked),
            "quarters": sorted({int(q) for q in np.concatenate(Q)})}


# ---------------------------------------------------------------------------
# Stack fit
# ---------------------------------------------------------------------------

class Indeterminate(ValueError):
    """The stack cannot give a centroid shift for this ephemeris and data
    (e.g. period too short for independent windows, too few windows with
    out-of-transit baseline on both sides, rank-deficient design).  A
    ValueError subclass so callers that catch ValueError still work."""


def box_template(t, tc, t14_h):
    """Box of width T14 convolved with the long cadence, in [0, 1]."""
    half = 0.5 * t14_h / 24.0
    lo = np.maximum(t - 0.5 * CAD_D, tc - half)
    hi = np.minimum(t + 0.5 * CAD_D, tc + half)
    return np.clip(hi - lo, 0.0, None) / CAD_D


def _finite_pos(name, x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        raise ValueError("%s must be a number, got %r" % (name, x))
    if not np.isfinite(x) or x <= 0:
        raise ValueError("%s must be finite and > 0, got %r" % (name, x))
    return x


def validate_ephemeris(period, epoch_mjd, t14_h, half_days, min_oot_side=10):
    """Check the ephemeris and window size before any data is loaded.

    Raises ValueError for invalid numbers and when +-half_days cannot hold
    the transit plus min_oot_side out-of-transit cadences on each side."""
    period = _finite_pos("period", period)
    t14_h = _finite_pos("t14_h", t14_h)
    half_days = _finite_pos("half_days", half_days)
    try:
        epoch_mjd = float(epoch_mjd)
    except (TypeError, ValueError):
        raise ValueError("epoch_mjd must be a number, got %r" % (epoch_mjd,))
    if not np.isfinite(epoch_mjd):
        raise ValueError("epoch_mjd must be finite, got %r" % (epoch_mjd,))
    if int(min_oot_side) < 1:
        raise ValueError("min_oot_side must be >= 1")
    need = t14_h / 48.0 + CAD_D + int(min_oot_side) * CAD_D
    if half_days < need:
        raise ValueError(
            "half_days=%.4f d is too short for T14=%.2f h: each side needs "
            "%d out-of-transit cadences beyond ingress/egress "
            "(half_days >= %.4f d)" % (half_days, t14_h, int(min_oot_side),
                                       need))
    return period, epoch_mjd, t14_h, half_days


def _design(quarter, pos_e, pos_n, template, dt, win, nuisance=None):
    """Window offset+slope, per-quarter POS_CORR coeffs, optional nuisance
    column (e.g. the real transit in a null fit), template last."""
    cols = []
    wins = sorted(set(win.astype(int)))
    for w in wins:
        cols.append((win == w).astype(float))
    for w in wins:
        cols.append(np.where(win == w, dt, 0.0))
    for qq in sorted(set(quarter.astype(int))):
        m = quarter == qq
        cols.append(np.where(m, pos_e, 0.0))
        cols.append(np.where(m, pos_n, 0.0))
    if nuisance is not None and np.any(nuisance != 0):
        cols.append(nuisance)
    cols.append(template)
    return np.column_stack(cols)


MAX_COND = 1e8      # on the column-normalised design


def _ols(X, Y):
    """Least squares by SVD of the column-normalised design.

    Y is (n,) or (n, k).  Returns beta (p[,k]), unscaled covariance
    (X^T X)^-1 (p,p), residuals, and the condition number of the
    column-normalised X.  Raises Indeterminate on rank deficiency or a
    condition number above MAX_COND (the shift would be numerically
    meaningless even if an inverse exists)."""
    n, p = X.shape
    if n <= p:
        raise Indeterminate("design has %d rows for %d parameters" % (n, p))
    norms = np.sqrt((X * X).sum(axis=0))
    if np.any(norms == 0):
        raise Indeterminate("design has an all-zero column")
    Xs = X / norms
    U, s, Vt = np.linalg.svd(Xs, full_matrices=False)
    tol = s[0] * max(n, p) * np.finfo(float).eps
    rank = int((s > tol).sum())
    cond = float(s[0] / s[-1]) if s[-1] > 0 else float("inf")
    if rank < p:
        raise Indeterminate("design rank %d < %d parameters" % (rank, p))
    if cond > MAX_COND:
        raise Indeterminate("design condition number %.3g > %.0e"
                            % (cond, MAX_COND))
    V = Vt.T / s                       # (p, p): columns v_i / s_i
    beta_s = V @ (U.T @ Y)
    beta = beta_s / (norms[:, None] if beta_s.ndim == 2 else norms)
    cov_s = V @ V.T
    cov = cov_s / np.outer(norms, norms)
    resid = Y - X @ beta
    return beta, cov, resid, cond


def _ols_shift(X, y):
    """(shift, formal_err, resid, scatter) for one axis (kept for callers)."""
    beta, cov, resid, _ = _ols(X, y)
    dof = max(len(y) - X.shape[1], 1)
    s2 = float(resid @ resid) / dof
    return float(beta[-1]), float(np.sqrt(max(s2 * cov[-1, -1], 0.0))), \
        resid, float(np.sqrt(s2))


def _window_ok(template, dt, min_in, min_oot_side, min_cadences=None):
    """Per-window acceptance: enough in-transit cadences and enough strictly
    out-of-transit (template == 0) cadences before AND after the transit;
    min_cadences (default None = no separate rule) is an optional extra
    minimum on all cadences.  Returns (ok, n_in, n_pre, n_post)."""
    oot = template == 0
    n_in = int((template > 0.5).sum())
    n_pre = int((oot & (dt < 0)).sum())
    n_post = int((oot & (dt > 0)).sum())
    ok = (n_in >= min_in and n_pre >= min_oot_side
          and n_post >= min_oot_side
          and (min_cadences is None or len(dt) >= min_cadences))
    return ok, n_in, n_pre, n_post


def _select_windows(k, template, dt, idx, min_in, min_oot_side,
                    min_cadences):
    """Subset of cadence indices idx whose windows pass _window_ok."""
    keep = np.zeros(len(idx), bool)
    reasons = {"few_in": 0, "one_sided": 0, "few_cadences": 0}
    kk = k[idx]
    for w in np.unique(kk):
        m = kk == w
        ok, n_in, n_pre, n_post = _window_ok(
            template[idx[m]], dt[idx[m]], min_in, min_oot_side, min_cadences)
        if ok:
            keep |= m
        elif n_in < min_in:
            reasons["few_in"] += 1
        elif n_pre < min_oot_side or n_post < min_oot_side:
            reasons["one_sided"] += 1
        else:
            reasons["few_cadences"] += 1
    return idx[keep], reasons


def _fit_2d(data, template, dt, k, use, nuisance=None):
    """Joint east/north fit on one cadence set (same design for both axes).

    Returns shift (2,), formal covariance (2,2), residuals (n,2), residual
    covariance (2,2) per cadence, condition number."""
    X = _design(data["quarter"][use], data["pos_east"][use],
                data["pos_north"][use], template[use], dt[use], k[use],
                None if nuisance is None else nuisance[use])
    Y = np.column_stack([data["east"][use], data["north"][use]])
    beta, cov, resid, cond = _ols(X, Y)
    dof = max(len(use) - X.shape[1], 1)
    S = resid.T @ resid / dof
    return beta[-1].copy(), S * cov[-1, -1], resid, S, cond


def fit_shift(data, period, epoch_mjd, t14_h, half_days=1.5,
              clip_sigma=6.0, clip_passes=3, min_in=2, min_oot_side=10,
              min_cadences=None, min_windows=3, jackknife=True,
              return_index=False, nuisance=None):
    """Stacked (east, north) centroid shift in arcsec for one ephemeris.

    Windows: cadences with |t - tc| <= half_days, accepted only with
    >= min_in cadences of template > 0.5, >= min_oot_side cadences of
    template == 0 on EACH side of the transit (so the per-window
    offset/slope is interpolated across the transit, never extrapolated),
    and, only if min_cadences is given, >= min_cadences in all.
    nuisance (array over data["t"], optional) is fitted as one more
    shared column, e.g. the real transit's template in a null fit.  Both
    axes share one design and one
    cadence set (a cadence clipped on either axis is dropped from both),
    so the formal and jackknife errors form 2x2 covariances.

    Raises ValueError for invalid inputs and Indeterminate when the data
    cannot support a fit (see the module docstring, short periods).
    """
    period, epoch_mjd, t14_h, half_days = validate_ephemeris(
        period, epoch_mjd, t14_h, half_days, min_oot_side)
    if period < 2.0 * half_days:
        raise Indeterminate(
            "period %.4f d < 2*half_days = %.4f d: windows would overlap. "
            "Use a smaller --half-days if one window can still hold the "
            "transit and its baseline; shorter periods need multi-event "
            "blocks or a global phase model (not implemented)"
            % (period, 2 * half_days))
    t = data["t"]
    k = np.round((t - epoch_mjd) / period).astype(int)
    tc = epoch_mjd + k * period
    dt = t - tc
    template = box_template(t, tc, t14_h)
    idx0 = np.where(np.abs(dt) <= half_days)[0]
    idx, reasons = _select_windows(k, template, dt, idx0, min_in,
                                   min_oot_side, min_cadences)
    n_win_cand = int(len(np.unique(k[idx0])))
    if len(np.unique(k[idx])) < min_windows:
        raise Indeterminate(
            "%d usable windows (< %d) of %d with data; rejected: %s"
            % (len(np.unique(k[idx])), min_windows, n_win_cand, reasons))

    use = idx.copy()
    passes_done = 0
    if clip_sigma is not None and clip_passes > 0:
        for _ in range(clip_passes):
            _, _, resid, _, _ = _fit_2d(data, template, dt, k, use,
                                        nuisance)
            bad = np.zeros(len(use), bool)
            for j in range(2):
                r = resid[:, j] - np.median(resid[:, j])
                mad = 1.4826 * np.median(np.abs(r))
                if mad > 0:
                    bad |= np.abs(r) > clip_sigma * mad
            passes_done += 1
            if not bad.any():
                break
            use = use[~bad]
            # Clipping can thin a window below the acceptance rules.
            use, _ = _select_windows(k, template, dt, use, min_in,
                                     min_oot_side, min_cadences)
            if len(np.unique(k[use])) < min_windows:
                raise Indeterminate("fewer than %d windows left after "
                                    "clipping" % min_windows)
    # Final fit always on the final sample.
    shift, cov_formal, resid, S, cond = _fit_2d(data, template, dt, k, use,
                                                nuisance)

    wins = np.unique(k[use])
    cov_jk = np.full((2, 2), np.nan)
    jk = np.zeros((0, 2))
    if jackknife:
        vals = []
        for w in wins:
            sub = use[k[use] != w]
            vals.append(_fit_2d(data, template, dt, k, sub, nuisance)[0])
        jk = np.array(vals)
        d = jk - jk.mean(axis=0)
        cov_jk = (len(jk) - 1) / len(jk) * (d.T @ d)

    result = {"status": "ok",
              "n_cadences": int(len(use)),
              "n_windows": int(len(wins)),
              "n_windows_with_data": n_win_cand,
              "windows_rejected": reasons,
              "template_sum": float(template[use].sum()),
              "n_clipped": int(len(idx) - len(use)),
              "clip_passes_done": passes_done,
              "cond": cond,
              "shift_arcsec": shift.tolist(),
              "cov_formal_arcsec2": cov_formal.tolist(),
              "cov_jackknife_arcsec2": cov_jk.tolist(),
              "jackknife_shifts_arcsec": jk.tolist()}
    for j, axis in enumerate(("east", "north")):
        result[axis] = {
            "shift_arcsec": float(shift[j]),
            "formal_err_arcsec": float(np.sqrt(cov_formal[j, j])),
            "jackknife_err_arcsec": float(np.sqrt(cov_jk[j, j]))
            if jackknife else float("nan"),
            "resid_scatter_arcsec": float(np.sqrt(S[j, j])),
            "n_clipped": int(len(idx) - len(use))}
    if return_index:
        result["use_index"] = use      # ndarray, not JSON; for tests
    return result


def null_shifts(data, period, epoch_mjd, t14_h, n_null=40, seed=19,
                half_days=1.5, max_tries=None, **fit_kw):
    """fit_shift at epochs offset from the real one; returns ((n,2) arcsec,
    info).

    The offset is phase * period with phase ~ U[margin, 1 - margin],
    margin = (half_days + T14/2 + 1 cadence) / period, so no null window
    contains the real transit ("window-margin" mode).  When the period is
    too short for that (P <= 2 * margin days), the margin becomes
    (T14 + 2 cadences) / period, so null and real transit templates never
    overlap, and the real transit's template is fitted as one extra shared
    column in every null fit ("real-transit-modelled" mode).  The real
    in-transit cadences are kept, so the null windows have exactly the
    cadences and gaps of the data (cutting them out would leave holes the
    real windows do not have).

    Draws whose fit is Indeterminate are redrawn, up to max_tries draws in
    all (default 3 * n_null + 10).  info gives mode, requested, obtained,
    failed, tries, phase_range and per-null n_windows / n_cadences;
    obtained < requested is reported, never hidden."""
    n_null = int(n_null)
    if n_null < 0:
        raise ValueError("n_null must be >= 0")
    period, epoch_mjd, t14_h, half_days = validate_ephemeris(
        period, epoch_mjd, t14_h, half_days,
        fit_kw.get("min_oot_side", 10))
    rng = np.random.default_rng(seed)
    margin_d = half_days + t14_h / 48.0 + CAD_D
    mode = "window-margin"
    nuisance = None
    if period <= 2.0 * margin_d:
        mode = "real-transit-modelled"
        margin_d = t14_h / 24.0 + 2 * CAD_D
        if period <= 2.0 * margin_d:
            raise Indeterminate("period too short for null epochs")
        tt = data["t"]
        kr = np.round((tt - epoch_mjd) / period)
        nuisance = box_template(tt, epoch_mjd + kr * period, t14_h)
    lo, hi = margin_d / period, 1.0 - margin_d / period
    if max_tries is None:
        max_tries = 3 * n_null + 10
    out, n_win, n_cad, failed, tries = [], [], [], 0, 0
    while len(out) < n_null and tries < max_tries:
        tries += 1
        off = rng.uniform(lo, hi) * period
        try:
            r = fit_shift(data, period, epoch_mjd + off, t14_h,
                          half_days=half_days, jackknife=False,
                          nuisance=nuisance, **fit_kw)
        except Indeterminate:
            failed += 1
            continue
        out.append(r["shift_arcsec"])
        n_win.append(r["n_windows"])
        n_cad.append(r["n_cadences"])
    info = {"mode": mode, "requested": n_null, "obtained": len(out),
            "failed": failed, "tries": tries, "phase_range": [lo, hi],
            "n_windows": n_win, "n_cadences": n_cad}
    return np.array(out, float).reshape(-1, 2), info


def predicted_shift(depth_ppm, source_offset_arcsec):
    """Shift (arcsec, east/north) if the dip is on a source offset by
    source_offset_arcsec = (east, north) from the target: -delta * s."""
    return -depth_ppm * 1e-6 * np.asarray(source_offset_arcsec, float)


def projection_z(shift, cov, direction):
    """Projection of a 2-D shift on a direction and its z-score.

    u = direction / |direction|; returns (shift@u, sqrt(u^T C u),
    (shift@u) / sqrt(u^T C u))."""
    u = np.asarray(direction, float)
    nu = np.linalg.norm(u)
    if not np.isfinite(nu) or nu == 0:
        raise ValueError("direction must be a finite non-zero vector")
    u = u / nu
    C = np.asarray(cov, float)
    proj = float(np.asarray(shift, float) @ u)
    sig = float(np.sqrt(u @ C @ u))
    return proj, sig, proj / sig if sig > 0 else float("nan")


def chi2_2d(diff, cov, rcond=1e-10):
    """diff^T C^-1 diff for a 2-D difference (2 degrees of freedom).

    Returns nan, never raises, when C is not finite, not symmetric
    positive definite, or singular (smallest eigenvalue <= rcond *
    largest): a 2-D chi2 is meaningless then."""
    diff = np.asarray(diff, float)
    C = np.asarray(cov, float)
    if diff.shape != (2,) or C.shape != (2, 2) \
            or not np.all(np.isfinite(diff)) or not np.all(np.isfinite(C)):
        return float("nan")
    C = 0.5 * (C + C.T)
    w, V = np.linalg.eigh(C)
    if w[-1] <= 0 or w[0] <= rcond * w[-1]:
        return float("nan")
    y = V.T @ diff
    return float(np.sum(y * y / w))


def _corr(C):
    C = np.asarray(C, float)
    d = C[0, 0] * C[1, 1]
    return float(C[0, 1] / np.sqrt(d)) if np.isfinite(d) and d > 0 \
        else float("nan")


def _std(v):
    """Sample std (ddof=1), nan for fewer than 2 values (no warning)."""
    v = np.asarray(v, float)
    return float(v.std(ddof=1)) if v.size >= 2 else float("nan")


MIN_NULLS_FOR_Z = 10    # null-std z-scores are printed only above this


def analyse(kic, period, epoch_mjd, t14_h, cache, masks=(), n_null=40,
            half_days=1.5, files=None, min_oot_side=10, data=None):
    """Fit + nulls for one star.  data (a load_centroids()-style dict)
    skips fetching and loading; masks are then assumed already applied."""
    validate_ephemeris(period, epoch_mjd, t14_h, half_days, min_oot_side)
    if int(n_null) < 0:
        raise ValueError("n_null must be >= 0")
    for m in masks:
        _validate_mask(m)
    if data is not None:
        pass
    elif files is None:
        try:
            import gp_depth
        except Exception:
            raise RuntimeError(
                "gp_depth.fetch unavailable; pass files= or run in the "
                "repo next to gp_depth.py")
        files, _source = gp_depth.fetch(kic, cache)
    if data is None:
        data = load_centroids(files, masks=masks)
    res = {"kic": kic, "period": period, "epoch_mjd": epoch_mjd,
           "t14_h": t14_h, "half_days": half_days,
           "masks": [list(m) for m in masks],
           "quarters": data.get("quarters",
                                sorted({int(q) for q in data["quarter"]})),
           "n_total": int(data.get("n_total", len(data["t"]))),
           "n_kept": int(len(data["t"])),
           "n_masked": int(data.get("n_masked", 0))}
    try:
        fit = fit_shift(data, period, epoch_mjd, t14_h, half_days=half_days,
                        min_oot_side=min_oot_side)
    except Indeterminate as e:
        res.update({"status": "indeterminate", "reason": str(e)})
        return res
    if n_null:
        try:
            nulls, info = null_shifts(data, period, epoch_mjd, t14_h,
                                      n_null=n_null, half_days=half_days,
                                      min_oot_side=min_oot_side)
        except Indeterminate as e:
            nulls, info = np.zeros((0, 2)), {"requested": int(n_null),
                                             "obtained": 0, "error": str(e)}
    else:
        nulls, info = np.zeros((0, 2)), {"requested": 0, "obtained": 0}
    obtained = len(nulls)
    if n_null == 0:
        null_status = "not-requested"
    elif obtained == 0:
        null_status = "none"
    elif obtained < int(n_null):
        null_status = "short"
    else:
        null_status = "ok"
    res.update({"status": "ok", "fit": fit, "null_info": info,
                "null_status": null_status,
                "null_shifts_mas": (nulls * 1000.0).tolist()})
    return res


def _mas(x):
    return x * 1000.0


def validate_neighbour(depth_ppm, neighbour):
    """(depth_ppm, (east, north)) checked for the blend prediction: depth
    finite and > 0, offset finite and non-zero; both or neither."""
    if depth_ppm is None and neighbour is None:
        return None, None
    if depth_ppm is None or neighbour is None:
        raise ValueError("depth and neighbour offset must be given together")
    depth_ppm = _finite_pos("depth_ppm", depth_ppm)
    try:
        nb = tuple(float(x) for x in neighbour)
    except (TypeError, ValueError):
        raise ValueError("neighbour must be (east, north) arcsec, got %r"
                         % (neighbour,))
    if len(nb) != 2 or not np.all(np.isfinite(nb)):
        raise ValueError("neighbour must be 2 finite numbers 'east,north' "
                         "arcsec, got %r" % (neighbour,))
    if np.hypot(*nb) == 0:
        raise ValueError("neighbour offset must be non-zero (0,0 is the "
                         "target itself)")
    return depth_ppm, nb


def _fmt_mas(x, spec="%+.3f"):
    return spec % _mas(x) if np.isfinite(x) else "n/a"


def report(res, depth_ppm=None, neighbour=None):
    depth_ppm, neighbour = validate_neighbour(depth_ppm, neighbour)
    head = "KIC %s  P=%.8f d  epoch MJD %.6f  T14=%.2f h" % (
        res["kic"], res["period"], res["epoch_mjd"], res["t14_h"])
    if res.get("status") == "indeterminate":
        return "\n".join([head, "INDETERMINATE: " + res["reason"]])
    fit = res["fit"]
    lines = [
        head,
        "quarters %s; %d cadences kept of %d, %d masked; %d windows used "
        "of %d with data (rejected %s), %d cadences, template sum %.1f, "
        "%d clipped, design cond %.3g" % (
            res["quarters"], res.get("n_kept", -1), res["n_total"],
            res["n_masked"], fit["n_windows"], fit["n_windows_with_data"],
            fit["windows_rejected"], fit["n_cadences"], fit["template_sum"],
            fit["n_clipped"], fit["cond"]),
    ]
    for axis in ("east", "north"):
        a = fit[axis]
        lines.append(
            "%s shift %+.3f mas (formal +-%.3f, jackknife +-%s); "
            "resid scatter %.2f mas/cadence" % (
                axis, _mas(a["shift_arcsec"]),
                _mas(a["formal_err_arcsec"]),
                _fmt_mas(a["jackknife_err_arcsec"], "%.3f"),
                _mas(a["resid_scatter_arcsec"])))
    cj = np.array(fit["cov_jackknife_arcsec2"], float)
    shift = np.array(fit["shift_arcsec"])
    chi0 = chi2_2d(shift, cj)
    lines.append("jackknife east/north correlation %+.2f; 2-D chi2 vs no "
                 "shift %s (2 dof)%s" % (
                     _corr(cj), "%.2f" % chi0 if np.isfinite(chi0) else "n/a",
                     "" if np.isfinite(chi0) else
                     " [jackknife covariance singular or undefined]"))
    nulls = np.array(res.get("null_shifts_mas", []), float).reshape(-1, 2)
    info = res.get("null_info", {}) or {}
    nst = res.get("null_status")
    if nst in ("none", "short"):
        lines.append(
            "WARNING: %d null epochs obtained of %d requested (%s); "
            "null-based errors %s" % (
                len(nulls), info.get("requested", -1),
                info.get("error") or "%d draws failed in %d tries" % (
                    info.get("failed", 0), info.get("tries", 0)),
                "unavailable" if len(nulls) == 0 else "less reliable"))
    if len(nulls):
        for i, axis in enumerate(("east", "north")):
            v = nulls[:, i]
            sd = _std(v)
            lines.append(
                "null %s: median %+.3f mas, MAD-std %.3f, std %s, "
                "range [%+.3f, %+.3f] (n=%d)" % (
                    axis, np.median(v),
                    1.4826 * np.median(np.abs(v - np.median(v))),
                    "%.3f" % sd if np.isfinite(sd) else "n/a",
                    v.min(), v.max(), len(v)))
        if "mode" in info:
            lines.append("null epochs: %s, %d obtained of %d, %d draws "
                         "failed" % (info["mode"], len(nulls),
                                     info.get("requested", len(nulls)),
                                     info["failed"]))
    if depth_ppm and neighbour:
        pred = predicted_shift(depth_ppm, neighbour)
        u = -np.asarray(neighbour, float)
        un = u / np.linalg.norm(u)
        p_m, s_m, z_m = projection_z(shift, cj, u)
        p_p = float(pred @ un)
        z_diff = (p_m - p_p) / s_m if s_m > 0 else float("nan")
        chi_p = chi2_2d(shift - pred, cj)
        lines.append(
            "predicted shift if source is the neighbour at "
            "(%+.2f, %+.2f) arcsec and depth %.1f ppm: (%+.3f, %+.3f) mas; "
            "on-target prediction ~0" % (
                neighbour[0], neighbour[1], depth_ppm, _mas(pred[0]),
                _mas(pred[1])))
        lines.append(
            "away-from-neighbour projection: measured %+.3f +- %s mas "
            "(jackknife, 2-D cov) -> z = %+.2f vs 0 (on target); "
            "predicted %+.3f mas -> measured - predicted z = %+.2f; "
            "2-D chi2 vs neighbour prediction %s (2 dof)" % (
                _mas(p_m), _fmt_mas(s_m, "%.3f"), z_m, _mas(p_p), z_diff,
                "%.2f" % chi_p if np.isfinite(chi_p) else "n/a"))
        if len(nulls) >= 2:
            proj = nulls / 1000.0 @ un
            sd = _std(proj)
            line = ("null projection: median %+.3f mas, std %.3f, range "
                    "[%+.3f, %+.3f] (n=%d)" % (
                        _mas(np.median(proj)), _mas(sd), _mas(proj.min()),
                        _mas(proj.max()), len(proj)))
            if len(proj) >= MIN_NULLS_FOR_Z and sd > 0:
                line += ("; with null std: z vs 0 %+.2f, measured - "
                         "predicted z %+.2f" % (p_m / sd, (p_m - p_p) / sd))
            else:
                line += ("; fewer than %d nulls, no null-std z"
                         % MIN_NULLS_FOR_Z)
            lines.append(line)
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("kic", type=int)
    ap.add_argument("--period", type=float, required=True)
    ap.add_argument("--epoch-mjd", type=float, required=True)
    ap.add_argument("--t14-h", type=float, required=True)
    ap.add_argument("--cache", default="lc_cache")
    ap.add_argument("--mask", action="append", default=[],
                    help="P,EPOCH_MJD,T14_H[,FACTOR], repeatable")
    ap.add_argument("--half-days", type=float, default=1.5)
    ap.add_argument("--nulls", type=int, default=40)
    ap.add_argument("--min-oot-side", type=int, default=10,
                    help="out-of-transit cadences needed on each side of "
                         "a transit for its window to be used")
    ap.add_argument("--depth-ppm", type=float, default=None)
    ap.add_argument("--neighbour", default=None,
                    help="source offset 'east_arcsec,north_arcsec'")
    ap.add_argument("--out-json", default=None)
    args = ap.parse_args(argv)
    try:
        masks = [parse_mask(s) for s in args.mask]
        if args.nulls < 0:
            raise ValueError("--nulls must be >= 0")
        validate_ephemeris(args.period, args.epoch_mjd, args.t14_h,
                           args.half_days, args.min_oot_side)
        neighbour = None
        if args.neighbour is not None:
            parts = args.neighbour.split(",")
            if len(parts) != 2:
                raise ValueError("--neighbour must be 'east,north' arcsec")
            try:
                neighbour = tuple(float(x) for x in parts)
            except ValueError:
                raise ValueError("--neighbour must be 'east,north' arcsec")
        depth, neighbour = validate_neighbour(args.depth_ppm, neighbour)
    except ValueError as e:
        ap.error(str(e))
    res = analyse(args.kic, args.period, args.epoch_mjd, args.t14_h,
                  args.cache, masks=masks, n_null=args.nulls,
                  half_days=args.half_days, min_oot_side=args.min_oot_side)
    print(report(res, depth_ppm=depth, neighbour=neighbour))
    if args.out_json:
        with open(args.out_json, "w") as f:
            json.dump(res, f, indent=2)
    # Exit 3 = indeterminate (no usable fit), so scripts cannot mistake it
    # for a measured shift.
    return 0 if res.get("status") == "ok" else 3


if __name__ == "__main__":
    sys.exit(main())

