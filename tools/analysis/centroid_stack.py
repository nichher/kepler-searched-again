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
  4. Cut +-half_days windows around each predicted transit centre
     (windows need >= 2 cadences with template > 0.5 and >= 30
     cadences, as in gp_depth).  Fit, jointly over all windows and
     separately for east and north:

         centroid = window offset + window slope * dt
                    + per-quarter POS_CORR coefficients (2 per quarter)
                    + shift * template

     where template is the box of width T14 convolved with the
     29.424 min long cadence.  The per-window offset/slope absorbs
     slow drift (thermal, velocity aberration); POS_CORR absorbs
     pointing motion, which dominates the raw MOM_CENTR wander
     (~0.03-0.1 pix over a quarter, vs ~2e-4 pix cadence-to-cadence).
  5. Errors three ways: formal OLS, jackknife over windows, and
     empirical nulls (same fit at epochs shifted by U[2, P-2] d).
     The formal error alone is optimistic -- residual centroid noise
     is correlated and occasional cadence jumps survive quality flags
     -- so quote the jackknife/null scale.  An iterative sigma clip
     (default 6 x MAD of residuals, 3 passes) removes jump cadences;
     the same clipping is applied to the null fits.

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
    return tuple(parts)


def load_centroids(files, masks=()):
    """Kept cadences: dict t (MJD), quarter, east/north centroid (arcsec,
    arbitrary per-quarter zero point), pos_east/pos_north (arcsec)."""
    T, Q, E, N, PE, PN = [], [], [], [], [], []
    n_total = n_masked = 0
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

def box_template(t, tc, t14_h):
    """Box of width T14 convolved with the long cadence, in [0, 1]."""
    half = 0.5 * t14_h / 24.0
    lo = np.maximum(t - 0.5 * CAD_D, tc - half)
    hi = np.minimum(t + 0.5 * CAD_D, tc + half)
    return np.clip(hi - lo, 0.0, None) / CAD_D


def _design(quarter, pos_e, pos_n, template, dt, win):
    """Window offset+slope, per-quarter POS_CORR coeffs, template last."""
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
    cols.append(template)
    return np.column_stack(cols)


def _ols_shift(X, y):
    # Normal equations: the design is well conditioned after the
    # window/POS_CORR columns, and this is far faster than an SVD
    # lstsq when called for every jackknife/null fit.
    xtx = X.T @ X
    try:
        cov_unscaled = np.linalg.inv(xtx)
        beta = cov_unscaled @ (X.T @ y)
    except np.linalg.LinAlgError:
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        cov_unscaled = np.linalg.pinv(xtx)
    resid = y - X @ beta
    dof = max(len(y) - X.shape[1], 1)
    s2 = float(resid @ resid) / dof
    return float(beta[-1]), float(np.sqrt(max(s2 * cov_unscaled[-1, -1],
                                              0.0))), resid, \
        float(np.sqrt(s2))


def fit_shift(data, period, epoch_mjd, t14_h, half_days=1.5,
              clip_sigma=6.0, clip_passes=3):
    """Stacked (east, north) centroid shift in arcsec for one ephemeris.

    Returns dict with shift/err per axis (arcsec), residual scatter,
    window/cadence counts, and the per-window jackknife error.
    """
    t = data["t"]
    k = np.round((t - epoch_mjd) / period)
    tc = epoch_mjd + k * period
    dt = t - tc
    template = box_template(t, tc, t14_h)
    inwin = np.abs(dt) <= half_days
    keep = np.zeros(len(t), bool)
    for w in set(k[inwin].astype(int)):
        m = inwin & (k == w)
        if (template[m] > 0.5).sum() >= 2 and m.sum() >= 30:
            keep |= m
    if keep.sum() == 0:
        raise ValueError("no usable transit windows")
    idx = np.where(keep)[0]
    result = {"n_cadences": int(keep.sum()),
              "n_windows": int(len(set(k[keep].astype(int)))),
              "template_sum": float(template[keep].sum())}
    shifts = {}
    for axis in ("east", "north"):
        y_all = data[axis]
        use = idx.copy()
        for _ in range(clip_passes + 1):
            X = _design(data["quarter"][use], data["pos_east"][use],
                        data["pos_north"][use], template[use], dt[use],
                        k[use])
            shift, err, resid, scatter = _ols_shift(X, y_all[use])
            if clip_sigma is None:
                break
            mad = 1.4826 * np.median(np.abs(resid - np.median(resid)))
            if mad == 0:
                break
            bad = np.abs(resid - np.median(resid)) > clip_sigma * mad
            if not bad.any():
                break
            use = use[~bad]
        # Jackknife over windows (same clipped cadence set).
        wins = sorted(set(k[use].astype(int)))
        jk = []
        for w in wins:
            sub = use[k[use] != w]
            X = _design(data["quarter"][sub], data["pos_east"][sub],
                        data["pos_north"][sub], template[sub], dt[sub],
                        k[sub])
            jk.append(_ols_shift(X, y_all[sub])[0])
        jk = np.array(jk)
        # Jackknife variance ((n-1)/n) * sum((theta_(i) - mean)^2).
        jk_err = float(np.sqrt((len(jk) - 1) / len(jk)
                               * np.sum((jk - jk.mean()) ** 2))) \
            if len(jk) > 1 else float("nan")
        shifts[axis] = {"shift_arcsec": shift, "formal_err_arcsec": err,
                        "jackknife_err_arcsec": jk_err,
                        "resid_scatter_arcsec": scatter,
                        "n_clipped": int(len(idx) - len(use))}
    result.update(shifts)
    return result


def null_shifts(data, period, epoch_mjd, t14_h, n_null=40, seed=19,
                half_days=1.5):
    """fit_shift at epochs shifted by U[2, P-2] d; returns (n,2) arcsec."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_null):
        shift_d = rng.uniform(2.0, period - 2.0)
        r = fit_shift(data, period, epoch_mjd + shift_d, t14_h,
                      half_days=half_days)
        out.append([r["east"]["shift_arcsec"], r["north"]["shift_arcsec"]])
    return np.array(out)


def predicted_shift(depth_ppm, source_offset_arcsec):
    """Shift (arcsec, east/north) if the dip is on a source offset by
    source_offset_arcsec = (east, north) from the target: -delta * s."""
    return -depth_ppm * 1e-6 * np.asarray(source_offset_arcsec, float)


def analyse(kic, period, epoch_mjd, t14_h, cache, masks=(), n_null=40,
            half_days=1.5, files=None):
    if files is None:
        try:
            import gp_depth
            files = gp_depth.fetch(kic, cache)
        except Exception:
            raise RuntimeError(
                "gp_depth.fetch unavailable; pass files= or run in the "
                "repo next to gp_depth.py")
    data = load_centroids(files, masks=masks)
    fit = fit_shift(data, period, epoch_mjd, t14_h, half_days=half_days)
    nulls = null_shifts(data, period, epoch_mjd, t14_h, n_null=n_null,
                        half_days=half_days) if n_null else np.zeros((0, 2))
    return {"kic": kic, "period": period, "epoch_mjd": epoch_mjd,
            "t14_h": t14_h, "masks": [list(m) for m in masks],
            "quarters": data["quarters"], "n_total": data["n_total"],
            "n_masked": data["n_masked"], "fit": fit,
            "null_shifts_mas": (nulls * 1000.0).tolist()}


def _mas(x):
    return x * 1000.0


def report(res, depth_ppm=None, neighbour=None):
    fit = res["fit"]
    lines = [
        "KIC %s  P=%.8f d  epoch MJD %.6f  T14=%.2f h" % (
            res["kic"], res["period"], res["epoch_mjd"], res["t14_h"]),
        "quarters %s; %d cadences kept, %d masked; %d windows, "
        "%d cadences in windows, template sum %.1f" % (
            res["quarters"], res["n_total"], res["n_masked"],
            fit["n_windows"], fit["n_cadences"], fit["template_sum"]),
    ]
    for axis in ("east", "north"):
        a = fit[axis]
        lines.append(
            "%s shift %+.3f mas (formal +-%.3f, jackknife +-%.3f); "
            "resid scatter %.2f mas/cadence, %d clipped" % (
                axis, _mas(a["shift_arcsec"]),
                _mas(a["formal_err_arcsec"]),
                _mas(a["jackknife_err_arcsec"]),
                _mas(a["resid_scatter_arcsec"]), a["n_clipped"]))
    nulls = np.array(res["null_shifts_mas"])
    if len(nulls):
        for i, axis in enumerate(("east", "north")):
            v = nulls[:, i]
            lines.append(
                "null %s: median %+.3f mas, MAD-std %.3f, std %.3f, "
                "range [%+.3f, %+.3f] (n=%d)" % (
                    axis, np.median(v),
                    1.4826 * np.median(np.abs(v - np.median(v))),
                    v.std(ddof=1), v.min(), v.max(), len(v)))
    if depth_ppm and neighbour:
        pred = predicted_shift(depth_ppm, neighbour) * 1000.0
        meas = np.array([fit["east"]["shift_arcsec"],
                         fit["north"]["shift_arcsec"]]) * 1000.0
        u = -np.asarray(neighbour, float)
        u = u / np.linalg.norm(u)
        lines.append(
            "predicted shift if source is the neighbour at "
            "(%+.2f, %+.2f) arcsec and depth %.1f ppm: "
            "(%+.3f, %+.3f) mas; measured projection on the "
            "away-from-neighbour direction %+.3f mas vs predicted "
            "%+.3f mas; on-target prediction ~0" % (
                neighbour[0], neighbour[1], depth_ppm, pred[0], pred[1],
                float(meas @ u), float(pred @ u)))
        if len(nulls):
            proj = nulls @ u
            lines.append(
                "null projection: median %+.3f mas, MAD-std %.3f, "
                "std %.3f, range [%+.3f, %+.3f]" % (
                    np.median(proj),
                    1.4826 * np.median(np.abs(proj - np.median(proj))),
                    proj.std(ddof=1), proj.min(), proj.max()))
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
    ap.add_argument("--depth-ppm", type=float, default=None)
    ap.add_argument("--neighbour", default=None,
                    help="source offset 'east_arcsec,north_arcsec'")
    ap.add_argument("--out-json", default=None)
    args = ap.parse_args(argv)
    masks = [parse_mask(s) for s in args.mask]
    res = analyse(args.kic, args.period, args.epoch_mjd, args.t14_h,
                  args.cache, masks=masks, n_null=args.nulls,
                  half_days=args.half_days)
    neighbour = None
    if args.neighbour:
        neighbour = tuple(float(x) for x in args.neighbour.split(","))
    print(report(res, depth_ppm=args.depth_ppm, neighbour=neighbour))
    if args.out_json:
        with open(args.out_json, "w") as f:
            json.dump(res, f, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())

