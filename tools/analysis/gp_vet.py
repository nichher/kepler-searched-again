#!/usr/bin/env python3
"""Blended-eclipsing-binary vetting of a gp_depth transit candidate.

Intended repo location: tools/analysis/gp_vet.py, next to gp_depth.py
(task 17).  The GP hyperparameters are held fixed at the MAP values
read from a gp_depth --out-json file (the ephemeris and KIC also come
from that file); only linear depths and per-window offsets are
re-solved, exactly as gp_depth's null test and per-year depths do.
Four tests are reported, one printed line each:

  (a) odd/even: depth from even-numbered transits versus odd-numbered
      ones (transit number n in epoch + n*period), and the difference
      in sigma.  A blended EB folded at half its true period shows
      alternating primary/secondary eclipse depths here.
  (b) secondary scan: depth of a box of the same T14 at phase offsets
      0.05, 0.06, ..., 0.95 from the primary, each fitted in +-1.5 d
      windows around the shifted centres.  Where the primary transit
      falls inside those windows (phases near 0.05 and 0.95) the
      primary template is fitted jointly as a second linear depth, so
      primary leakage cannot masquerade as a secondary.  Reports the
      depth/SNR at phase 0.5 and the most significant (largest
      depth/error, i.e. deepest dip) phase.
  (c) shape: box depth at T14 = 1.5, 2.0, 2.5, 3.0, 3.5 h on the same
      window set, plus a trapezoid template at the nominal T14 with
      ingress = egress = T14/4 (flat bottom T14/2), comparing fitted
      depth and GLS chi2 against the box at the same T14.  A V-shaped
      (grazing/blended EB) event prefers the trapezoid and a longer
      best T14; a U-shaped planet transit prefers the box.  chi2 is
      (y - model)^T C^-1 (y - model) at the fixed hyperparameters
      with offsets and depth fitted; delta chi2 = chi2_trap - chi2_box,
      so positive favours the box.
  (d) rotation-slope split: for each primary window, fit the GP only
      (no transit; in-transit cadences masked so the dip itself cannot
      tilt the slope) and take the sign of the GP posterior-mean slope
      at mid-transit.  Depth from rising-slope windows versus
      falling-slope windows.  A spot/rotation artefact masquerading as
      a transit at a period near the rotation period tends to live in
      one slope class; a real transit is in both.

Windows, templates, kernel, fetching and PDCSAP loading are gp_depth's
(same +-1.5 d windows, cadence-convolved box, rotation kernel, offset
per quarter segment).  Windows are treated as independent GP
realisations, as in gp_depth, so subset depth errors combine in
quadrature for the difference significances.

Units: times MJD days, T14 hours, depths/errors ppm (positive = dip),
slopes ppm/day.  Only numpy and scipy (via gp_depth) are required;
network use is only what gp_depth.fetch already does.

If the gp_depth fit was run with --mask, the mask recorded in the
fit json is applied here too (same cadences dropped before windows
are cut), so the vetting sees exactly the light curve the depth fit
saw; --mask P,EPOCH_MJD,T14_H[,FACTOR] (repeatable) overrides it.

Usage
-----
    python3 gp_vet.py --fit gp_depth_12166755.json --cache lc_cache \
        --out-json gp_vet_12166755.json
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np


def _import_gp_depth():
    """gp_depth from the same directory, however this file was loaded."""
    try:
        from . import gp_depth  # package layout: tools.analysis.*
        return gp_depth
    except Exception:
        pass
    try:
        import gp_depth  # sibling on sys.path / run as a script
        return gp_depth
    except Exception:
        pass
    import importlib.util
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "gp_depth.py")
    spec = importlib.util.spec_from_file_location("gp_depth", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


gd = _import_gp_depth()

HALF_WINDOW_D = 1.5
SECONDARY_PHASES = np.arange(5, 96) / 100.0   # 0.05 .. 0.95 step 0.01
SHAPE_T14_H = (1.5, 2.0, 2.5, 3.0, 3.5)


# ---------------------------------------------------------------------------
# Templates and windows
# ---------------------------------------------------------------------------

def _trapezoid_antiderivative(x, half_total, flat_half, ingress):
    """Integral from -inf to x of the unit trapezoid shape.

    Shape: 1 for |x| <= flat_half, linear ramp to 0 at |x| = half_total
    (ingress = half_total - flat_half), 0 outside.  x in days.
    """
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    total = 2.0 * flat_half + ingress
    left = (x > -half_total) & (x < -flat_half)
    out[left] = (x[left] + half_total) ** 2 / (2.0 * ingress)
    mid = (x >= -flat_half) & (x <= flat_half)
    out[mid] = 0.5 * ingress + (x[mid] + flat_half)
    right = (x > flat_half) & (x < half_total)
    u = x[right] - flat_half
    out[right] = 0.5 * ingress + 2.0 * flat_half + u - u ** 2 / (2.0 * ingress)
    out[x >= half_total] = total
    return out


def trapezoid_template(t, tc, t14_h, ingress_frac=0.25):
    """Trapezoid transit convolved with the long cadence.

    Total duration T14, ingress = egress = ingress_frac * T14, flat
    bottom T14 - 2*ingress.  Value at cadence centre t is the mean of
    the shape over [t-CAD/2, t+CAD/2], in [0, 1] (exact integral).
    """
    t14_d = t14_h / 24.0
    ingress = ingress_frac * t14_d
    half_total = 0.5 * t14_d
    flat_half = half_total - ingress
    x = np.asarray(t, dtype=float) - tc
    return (_trapezoid_antiderivative(x + 0.5 * gd.CAD_D, half_total,
                                      flat_half, ingress)
            - _trapezoid_antiderivative(x - 0.5 * gd.CAD_D, half_total,
                                        flat_half, ingress)) / gd.CAD_D


def extract_windows(lc, centres, t14_h, half_d=HALF_WINDOW_D,
                    min_in=2, min_n=30):
    """gp_depth.extract_windows cuts, via searchsorted on the sorted t.

    Same windows and same acceptance cuts; faster when called for the
    91 secondary-scan centre sets.  lc["t"] must be sorted (it is, from
    gp_depth.load_pdcsap).
    """
    t, y, err, quarter = lc["t"], lc["y"], lc["err"], lc["quarter"]
    out = []
    for tc in centres:
        lo = np.searchsorted(t, tc - half_d, side="left")
        hi = np.searchsorted(t, tc + half_d, side="right")
        if hi - lo < min_n:
            continue
        template = gd.box_template(t[lo:hi], tc, t14_h)
        if (template > 0.1).sum() < min_in:
            continue
        out.append(gd.Window(tc, t[lo:hi], y[lo:hi], err[lo:hi],
                             template, quarter[lo:hi]))
    return out


def _with_template(window, template):
    """Copy of a gp_depth.Window with a different template (shares tau)."""
    w = object.__new__(gd.Window)
    w.tc, w.t, w.y, w.err = window.tc, window.t, window.y, window.err
    w.template, w.quarter = template, window.quarter
    w.tau, w.seg = window.tau, window.seg
    w.n_in = int((template > 0.1).sum())
    return w


# ---------------------------------------------------------------------------
# GLS depth(s) at fixed hyperparameters (gp_depth._profile, generalised
# to several linear depth columns and returning chi2)
# ---------------------------------------------------------------------------

class _Prep(object):
    """Per-window Cholesky factor and offset-residualised quantities."""
    __slots__ = ("chol", "ci_y", "ci_xo", "xo", "m_chol", "sol_y", "quad")


def _prepare(window, theta):
    sigma, period, q0, dq, jitter = gd._unpack(theta)
    cov = gd.rotation_kernel(window.tau, sigma, period, q0, dq)
    cov[np.diag_indices_from(cov)] += window.err ** 2 + jitter ** 2
    prep = _Prep()
    prep.chol = np.linalg.cholesky(cov)
    nseg = int(window.seg.max()) + 1
    xo = np.zeros((window.t.size, nseg))
    xo[np.arange(window.t.size), window.seg] = 1.0
    prep.xo = xo
    sol = np.linalg.solve(prep.chol.T,
                          np.linalg.solve(prep.chol,
                                          np.column_stack([window.y, xo])))
    prep.ci_y, prep.ci_xo = sol[:, 0], sol[:, 1:]
    m_mat = xo.T @ prep.ci_xo
    m_mat = 0.5 * (m_mat + m_mat.T)
    prep.m_chol = np.linalg.cholesky(m_mat)
    b_y = xo.T @ prep.ci_y
    prep.sol_y = np.linalg.solve(prep.m_chol.T,
                                 np.linalg.solve(prep.m_chol, b_y))
    prep.quad = float(window.y @ prep.ci_y - b_y @ prep.sol_y)
    return prep


def gls_depths(windows, templates, theta, prep_cache=None):
    """Joint GLS fit of linear depths at fixed hyperparameters.

    templates: list, one entry per window, each a list of template
    arrays (mean model = offsets - sum_i depth_i * template_i).
    Returns dict with depths, errs, cov, chi2 (offsets and depths
    fitted), n_windows, n_cadences, n_in_transit (first template).
    prep_cache, if given, is a dict caching per-window preparations
    keyed by id(window); pass it only for a window set that is refitted
    several times (the primary windows), not for the secondary scan.
    """
    if not windows:
        raise ValueError("no windows to fit")
    n_col = len(templates[0])
    schur = np.zeros((n_col, n_col))
    rhs = np.zeros(n_col)
    quad = 0.0
    n_cad = n_in = 0
    for w, templs in zip(windows, templates):
        if prep_cache is not None and id(w) in prep_cache:
            prep = prep_cache[id(w)]
        else:
            prep = _prepare(w, theta)
            if prep_cache is not None:
                prep_cache[id(w)] = prep
        g = -np.column_stack(templs)          # mean = offsets + g @ depths
        ci_g = np.linalg.solve(prep.chol.T, np.linalg.solve(prep.chol, g))
        b_g = prep.xo.T @ ci_g
        sol_g = np.linalg.solve(prep.m_chol.T,
                                np.linalg.solve(prep.m_chol, b_g))
        schur += g.T @ ci_g - b_g.T @ sol_g
        rhs += g.T @ prep.ci_y - b_g.T @ prep.sol_y
        quad += prep.quad
        n_cad += w.t.size
        n_in += int((templs[0] > 0.1).sum())
    schur = 0.5 * (schur + schur.T)
    cov = np.linalg.inv(schur)
    depths = cov @ rhs
    chi2 = quad - float(rhs @ depths)
    return {"depths_ppm": [float(d) for d in depths],
            "depth_errs_ppm": [float(math.sqrt(max(cov[i, i], 0.0)))
                               for i in range(n_col)],
            "cov_ppm2": [[float(v) for v in row] for row in cov],
            "chi2": float(chi2),
            "n_windows": len(windows), "n_cadences": int(n_cad),
            "n_in_transit": int(n_in)}


def _single(windows, theta, prep_cache=None, templates=None):
    """One-depth GLS result as a flat dict."""
    if templates is None:
        templates = [[w.template] for w in windows]
    r = gls_depths(windows, templates, theta, prep_cache=prep_cache)
    return {"depth_ppm": r["depths_ppm"][0],
            "depth_err_ppm": r["depth_errs_ppm"][0],
            "snr": r["depths_ppm"][0] / r["depth_errs_ppm"][0],
            "chi2": r["chi2"], "n_windows": r["n_windows"],
            "n_cadences": r["n_cadences"], "n_in_transit": r["n_in_transit"]}


def _difference(a, b):
    """a - b for two independent subset depths, with significance."""
    diff = a["depth_ppm"] - b["depth_ppm"]
    err = math.hypot(a["depth_err_ppm"], b["depth_err_ppm"])
    return {"diff_ppm": float(diff), "diff_err_ppm": float(err),
            "diff_sigma": float(diff / err) if err > 0 else float("nan")}


# ---------------------------------------------------------------------------
# (d) GP-only slope at mid-transit
# ---------------------------------------------------------------------------

def rotation_kernel_deriv(d, sigma, period, q0, dq, f=0.5):
    """d/dt_c of gp_depth.rotation_kernel(|t_c - t_i|), d = t_c - t_i.

    For one SHO term, dk/dtau = -var * (omega/eta) * exp(-omega*tau/(2Q))
    * sin(eta*omega*tau) with eta = sqrt(1 - 1/(4Q^2)); the chain rule
    contributes sign(d).  Units: ppm^2/day for sigma in ppm.
    """
    d = np.asarray(d, dtype=float)
    tau = np.abs(d)
    q1 = 0.5 + q0 + dq
    q2 = 0.5 + q0
    omega1 = 4.0 * math.pi * q1 / (period * math.sqrt(4.0 * q1 * q1 - 1.0))
    omega2 = 2.0 * omega1
    var1 = sigma ** 2 / (1.0 + f)
    var2 = f * sigma ** 2 / (1.0 + f)
    out = np.zeros_like(tau)
    for var, q, omega in ((var1, q1, omega1), (var2, q2, omega2)):
        eta = math.sqrt(1.0 - 1.0 / (4.0 * q * q))
        out += (-var * (omega / eta) * np.exp(-omega * tau / (2.0 * q))
                * np.sin(eta * omega * tau))
    return out * np.sign(d)


def gp_slope_at_transit(window, theta):
    """Slope (ppm/day) of the GP-only posterior mean at window.tc.

    In-transit cadences (template > 0) are masked, per-segment offsets
    are fitted by GLS (universal kriging; constants have zero slope),
    and the slope is k'(tc - t) @ C^-1 (y - offsets) over kept cadences.
    """
    sigma, period, q0, dq, jitter = gd._unpack(theta)
    keep = window.template <= 0.0
    if keep.sum() < 30:
        return float("nan")
    t, y, err = window.t[keep], window.y[keep], window.err[keep]
    seg = window.seg[keep]
    tau = np.abs(t[:, None] - t[None, :])
    cov = gd.rotation_kernel(tau, sigma, period, q0, dq)
    cov[np.diag_indices_from(cov)] += err ** 2 + jitter ** 2
    chol = np.linalg.cholesky(cov)
    segs = np.unique(seg)
    xo = np.zeros((t.size, segs.size))
    for j, s in enumerate(segs):
        xo[seg == s, j] = 1.0
    sol = np.linalg.solve(chol.T, np.linalg.solve(
        chol, np.column_stack([y, xo])))
    ci_y, ci_xo = sol[:, 0], sol[:, 1:]
    beta = np.linalg.solve(xo.T @ ci_xo, xo.T @ ci_y)
    alpha = ci_y - ci_xo @ beta       # C^-1 (y - Xo beta)
    kderiv = rotation_kernel_deriv(window.tc - t, sigma, period, q0, dq)
    return float(kderiv @ alpha)


# ---------------------------------------------------------------------------
# The four tests
# ---------------------------------------------------------------------------

def vet(lc, period, epoch_mjd, t14_h, theta, masks=None):
    """Run tests (a)-(d) on a loaded light curve.  Returns a dict with
    one sub-dict per test plus "lines": the four printed lines."""
    theta = np.asarray(theta, dtype=float)
    masks = [gd.parse_mask(m) for m in (masks or [])]
    centres = gd.transit_centres(lc["t"].min(), lc["t"].max(),
                                 period, epoch_mjd)
    lc, mask_stats = gd.apply_masks(lc, masks)
    windows = extract_windows(lc, centres, t14_h)
    if not windows:
        raise ValueError("no primary windows to vet")
    cache = {}
    full = _single(windows, theta, prep_cache=cache)

    # (a) odd / even by transit number n in epoch + n*period
    numbers = np.array([int(round((w.tc - epoch_mjd) / period))
                        for w in windows])
    even = [w for w, n in zip(windows, numbers) if n % 2 == 0]
    odd = [w for w, n in zip(windows, numbers) if n % 2 == 1]
    odd_even = {"even": _single(even, theta, prep_cache=cache),
                "odd": _single(odd, theta, prep_cache=cache)}
    odd_even.update(_difference(odd_even["odd"], odd_even["even"]))
    odd_even["transit_numbers"] = [int(n) for n in numbers]

    # (b) secondary scan; primary template fitted jointly where it
    # falls inside the shifted windows (phases near 0.05 / 0.95)
    scan = []
    for phase in SECONDARY_PHASES:
        sec_windows = extract_windows(lc, centres + phase * period, t14_h)
        templates = []
        primary_present = False
        for w in sec_windows:
            n_near = int(round((w.tc - epoch_mjd) / period))
            primary = gd.box_template(w.t, epoch_mjd + n_near * period,
                                      t14_h)
            if primary.max() > 0.0:
                primary_present = True
            templates.append([w.template, primary])
        if not primary_present:
            templates = [[t[0]] for t in templates]
        r = gls_depths(sec_windows, templates, theta)
        depth, err = r["depths_ppm"][0], r["depth_errs_ppm"][0]
        scan.append({"phase": float(phase), "depth_ppm": depth,
                     "depth_err_ppm": err, "snr": depth / err,
                     "n_windows": r["n_windows"],
                     "primary_fitted_jointly": bool(primary_present),
                     "primary_depth_ppm": (r["depths_ppm"][1]
                                           if primary_present else None)})
    at_half = min(scan, key=lambda s: abs(s["phase"] - 0.5))
    best = max(scan, key=lambda s: s["snr"])
    secondary = {"scan": scan, "at_phase_0p5": at_half,
                 "most_significant": best}

    # (c) shape: box depth versus T14, trapezoid versus box at nominal
    by_t14 = []
    for t14 in SHAPE_T14_H:
        templates = [[gd.box_template(w.t, w.tc, t14)] for w in windows]
        r = _single(windows, theta, prep_cache=cache, templates=templates)
        r["t14_h"] = float(t14)
        by_t14.append(r)
    box_nominal = _single(windows, theta, prep_cache=cache)
    trap_templates = [[trapezoid_template(w.t, w.tc, t14_h)]
                      for w in windows]
    trap = _single(windows, theta, prep_cache=cache,
                   templates=trap_templates)
    shape = {"box_by_t14": by_t14, "box_nominal": box_nominal,
             "trapezoid_nominal": trap, "t14_nominal_h": float(t14_h),
             "ingress_frac": 0.25,
             "delta_chi2_trap_minus_box": trap["chi2"] - box_nominal["chi2"]}

    # (d) rising- versus falling-slope windows
    slopes = [gp_slope_at_transit(w, theta) for w in windows]
    rising = [w for w, s in zip(windows, slopes) if s > 0]
    falling = [w for w, s in zip(windows, slopes) if s < 0]
    slope_split = {"rising": _single(rising, theta, prep_cache=cache),
                   "falling": _single(falling, theta, prep_cache=cache),
                   "slopes_ppm_per_day": [float(s) for s in slopes],
                   "n_unclassified": int(len(windows)
                                         - len(rising) - len(falling))}
    slope_split.update(_difference(slope_split["rising"],
                                   slope_split["falling"]))

    result = {"period_d": float(period), "epoch_mjd": float(epoch_mjd),
              "t14_h": float(t14_h),
              "theta": [float(v) for v in theta],
              "hyper": dict(zip(("sigma_ppm", "period_d", "q0", "dq",
                                 "jitter_ppm"),
                                (float(v) for v in gd._unpack(theta)))),
              "mask": masks, "mask_stats": mask_stats,
              "full_depth": full, "odd_even": odd_even,
              "secondary": secondary, "shape": shape,
              "slope_split": slope_split}
    result["lines"] = format_lines(result)
    return result


def format_lines(r):
    """The four printed lines, one per test."""
    oe, sec, sh, sl = (r["odd_even"], r["secondary"], r["shape"],
                       r["slope_split"])
    half, best = sec["at_phase_0p5"], sec["most_significant"]
    t14s = "; ".join("T14=%.1f h: %.0f+-%.0f ppm"
                     % (b["t14_h"], b["depth_ppm"], b["depth_err_ppm"])
                     for b in sh["box_by_t14"])
    return [
        "odd/even: even %.0f+-%.0f ppm (%d windows), odd %.0f+-%.0f ppm "
        "(%d windows); odd-even = %+.0f+-%.0f ppm (%+.2f sigma)"
        % (oe["even"]["depth_ppm"], oe["even"]["depth_err_ppm"],
           oe["even"]["n_windows"], oe["odd"]["depth_ppm"],
           oe["odd"]["depth_err_ppm"], oe["odd"]["n_windows"],
           oe["diff_ppm"], oe["diff_err_ppm"], oe["diff_sigma"]),
        "secondary scan (phase 0.05-0.95 step 0.01, same T14): phase 0.50 "
        "depth %.0f+-%.0f ppm (SNR %+.2f); most significant phase %.2f, "
        "depth %.0f+-%.0f ppm (SNR %+.2f)"
        % (half["depth_ppm"], half["depth_err_ppm"], half["snr"],
           best["phase"], best["depth_ppm"], best["depth_err_ppm"],
           best["snr"]),
        "shape: box depth %s; trapezoid (T14=%.1f h, ingress=T14/4) "
        "%.0f+-%.0f ppm vs box %.0f+-%.0f ppm; chi2 trap-box = %+.1f "
        "(positive favours box)"
        % (t14s, sh["t14_nominal_h"], sh["trapezoid_nominal"]["depth_ppm"],
           sh["trapezoid_nominal"]["depth_err_ppm"],
           sh["box_nominal"]["depth_ppm"],
           sh["box_nominal"]["depth_err_ppm"],
           sh["delta_chi2_trap_minus_box"]),
        "slope split (GP-only slope at mid-transit, in-transit masked): "
        "rising %.0f+-%.0f ppm (%d windows), falling %.0f+-%.0f ppm "
        "(%d windows); rising-falling = %+.0f+-%.0f ppm (%+.2f sigma)"
        % (sl["rising"]["depth_ppm"], sl["rising"]["depth_err_ppm"],
           sl["rising"]["n_windows"], sl["falling"]["depth_ppm"],
           sl["falling"]["depth_err_ppm"], sl["falling"]["n_windows"],
           sl["diff_ppm"], sl["diff_err_ppm"], sl["diff_sigma"]),
    ]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def load_fit(path):
    """(kic, period, epoch_mjd, t14_h, theta, masks) from a gp_depth
    out-json; masks is the --mask list recorded by gp_depth (may be
    empty for fits made without --mask)."""
    with open(path) as f:
        d = json.load(f)
    fit = d.get("fit", d)
    theta = fit.get("theta", d.get("theta"))
    if theta is None:
        hyper = fit.get("hyper", d.get("hyper"))
        if hyper is None:
            raise ValueError("%s: no fit theta or hyper" % path)
        theta = [math.log(hyper[k]) for k in
                 ("sigma_ppm", "period_d", "q0", "dq", "jitter_ppm")]
    period = d.get("period_d", d.get("period"))
    epoch = d.get("epoch_mjd", d.get("epoch"))
    t14 = d.get("t14_h", d.get("t14"))
    if d.get("kic") is None or period is None or epoch is None or t14 is None:
        raise ValueError("%s: missing kic/period_d/epoch_mjd/t14_h" % path)
    masks = [gd.parse_mask(m) for m in (d.get("mask") or [])]
    return (int(d["kic"]), float(period), float(epoch), float(t14),
            theta, masks)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fit", required=True,
                    help="gp_depth --out-json file (ephemeris + MAP hyper)")
    ap.add_argument("--cache", default="lc_cache")
    ap.add_argument("--mask", action="append", default=None,
                    metavar="P,EPOCH_MJD,T14_H[,FACTOR]",
                    help="override the mask recorded in the fit json; "
                         "repeatable")
    ap.add_argument("--out-json", default=None)
    a = ap.parse_args(argv)

    kic, period, epoch_mjd, t14_h, theta, masks = load_fit(a.fit)
    if a.mask is not None:
        try:
            masks = [gd.parse_mask(m) for m in a.mask]
        except ValueError as e:
            ap.error(str(e))
    start = time.time()
    files, source = gd.fetch(kic, a.cache)
    lc = gd.load_pdcsap(files)
    result = vet(lc, period, epoch_mjd, t14_h, theta, masks=masks)
    result.update({"kic": kic, "fit_file": a.fit, "fetch_source": source,
                   "n_files": len(files),
                   "elapsed_s": time.time() - start})
    for m in result["mask"]:
        print("mask P=%.8f d epoch MJD %.6f T14=%.2f h FACTOR=%.3g "
              "(%d cadences dropped)"
              % (m["period_d"], m["epoch_mjd"], m["t14_h"], m["factor"],
                 result["mask_stats"]["cadences_dropped"]))
    for line in result["lines"]:
        print(line)
    if a.out_json:
        with open(a.out_json, "w") as f:
            json.dump(result, f, indent=2)
        print("wrote %s" % a.out_json)
    return 0


if __name__ == "__main__":
    sys.exit(main())
