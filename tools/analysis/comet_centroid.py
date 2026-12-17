#!/usr/bin/env python3
"""tools/analysis/comet_centroid.py (Kitty, TASK 38, 2026-12-17; committed by Claude from the shared doc)
Committed centroid test for single-dip ("comet lead") candidates in Kepler
long-cadence data. For each target it measures, from the archived light-curve
file (MOM_CENTR1/2, PSF_CENTR1/2 where present) and the target pixel file
(TPF) of the dip quarter:
  (a) the in-dip centroid shift (pixels and arcsec) after removing slow
      pointing drift with a low-order polynomial fitted outside the dip,
      with an error from the scatter of the identical measurement repeated
      at 50 random dip-free times in the same quarter;
  (b) the implied source offset = shift / fractional depth (equivalently
      the slope of centroid position regressed on fractional depth), with
      its error, compared against every Gaia DR3 star within 20 arcsec;
  (c) a difference image (out-of-dip minus in-dip) from the TPF, with its
      peak and flux-weighted centroid relative to the target position.
Physics: if a fraction f of the aperture flux disappears from a source at
offset vector d from the out-of-dip centroid, the centroid moves by
    shift(t) = -f(t) * d / (1 - f(t))  ~=  -f(t) * d     (f << 1; exact
form used in the regression below via g = f/(1-f)).
Regressing the drift-detrended centroid on g(t) therefore gives -d
directly: d ~ 0 means the dip is on the star that dominates the aperture
centroid; d pointing at a neighbour means the dip is on that neighbour.
The simple in-dip mean shift (a) is reported as well, as requested.
Data: MAST Kepler archive (archive.stsci.edu), Gaia DR3 TAP
(gea.esac.esa.int). Kepler pixel scale 3.98 arcsec/pixel.
BKJD = BJD - 2454833.
Usage: python3 comet_centroid.py [--outdir DIR]
Requires: numpy, requests, astropy.
"""
import argparse
import io
import json
import os
import re
import sys
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
PIXEL_ARCSEC = 3.98
MAST = "https://archive.stsci.edu/pub/kepler"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
# (KIC, dip centre BKJD, nominal depth, nominal FWHM hours) -- from Claude.
TARGETS = [
    (5125633, 670.32, 0.084, 4.9),
    (9413755, 1475.59, 0.0093, 6.9),
]
RNG_SEED = 20261217
N_NULL = 50          # random dip-free control times per target
WINDOW_D = 1.5       # half-window (days) around dip for drift fit
DRIFT_DEG = 2        # low-order polynomial for pointing drift
IN_FRAC = 0.5        # in-dip: depth >= IN_FRAC * max depth in window


def fetch(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 10000:
        return dest
    r = requests.get(url, timeout=300)
    r.raise_for_status()
    with open(dest, "wb") as fh:
        fh.write(r.content)
    return dest


def find_quarter_files(kic, t_dip, outdir):
    """Download the LC file whose TIME range contains t_dip, plus its TPF."""
    s = f"{kic:09d}"
    lc_dir = f"{MAST}/lightcurves/{s[:4]}/{s}/"
    listing = requests.get(lc_dir, timeout=120).text
    names = sorted(set(re.findall(rf"kplr{s}-\d+_llc\.fits", listing)))
    if not names:
        raise RuntimeError(f"no LC files listed for KIC {kic}")
    for name in names:
        path = fetch(lc_dir + name, os.path.join(outdir, name))
        with fits.open(path) as hdul:
            t = hdul[1].data["TIME"]
            if np.nanmin(t) <= t_dip <= np.nanmax(t):
                ts = name.split("-")[1].split("_")[0]
                tpf_name = f"kplr{s}-{ts}_lpd-targ.fits.gz"
                tpf_url = f"{MAST}/target_pixel_files/{s[:4]}/{s}/{tpf_name}"
                tpf = fetch(tpf_url, os.path.join(outdir, tpf_name))
                return path, tpf, lc_dir + name, tpf_url
    raise RuntimeError(f"no quarter contains BKJD {t_dip} for KIC {kic}")


def depth_fraction(t, flux, t_dip):
    """Fractional depth f(t) in WINDOW_D of t_dip.
    Baseline = quadratic fit to cadences 0.5-1.5 d from t_dip (outside any
    plausible dip core); f = 1 - flux/baseline, clipped at >= 0 in-window.
    """
    m = np.abs(t - t_dip) <= WINDOW_D
    tt, ff = t[m], flux[m]
    ok = np.isfinite(tt) & np.isfinite(ff)
    tt, ff = tt[ok], ff[ok]
    out = np.abs(tt - t_dip) > 0.5
    coef = np.polyfit(tt[out] - t_dip, ff[out], 2)
    base = np.polyval(coef, tt - t_dip)
    f = 1.0 - ff / base
    return tt, f, base


def centroid_measurement(t, cx, cy, t0, f_template_t, f_template, quality=None):
    """One centroid measurement centred at t0.
    f_template is the dip depth profile (times relative to the true dip)
    transplanted to t0, so the identical procedure can be run at control
    times. Returns dict with in-dip mean shift and regression offset d,
    or None if the window lacks data.
    """
    rel = f_template_t  # relative times of template cadences
    m = np.abs(t - t0) <= WINDOW_D
    tt, xx, yy = t[m], cx[m], cy[m]
    ok = np.isfinite(tt) & np.isfinite(xx) & np.isfinite(yy)
    if quality is not None:
        ok &= quality[m] == 0
    tt, xx, yy = tt[ok], xx[ok], yy[ok]
    # identical 5-MAD outlier clip (pointing tweaks / argabrightening)
    for _ in range(2):
        keep = np.ones(len(tt), bool)
        for c in (xx, yy):
            med = np.median(c)
            mad = 1.4826 * np.median(np.abs(c - med)) or np.inf
            keep &= np.abs(c - med) < 5 * mad
        if keep.all():
            break
        tt, xx, yy = tt[keep], xx[keep], yy[keep]
    if len(tt) < 60:
        return None
    # depth profile interpolated onto this window's cadences
    f = np.interp(tt - t0, rel, f_template, left=0.0, right=0.0)
    fmax = f.max()
    if fmax <= 0:
        return None
    in_dip = f >= IN_FRAC * fmax
    out_dip = np.abs(tt - t0) > 0.5
    if in_dip.sum() < 3 or out_dip.sum() < 40:
        return None
    # (a) drift: low-order poly fitted OUTSIDE the dip, evaluated in-dip
    shift = []
    for c in (xx, yy):
        coef = np.polyfit(tt[out_dip] - t0, c[out_dip], DRIFT_DEG)
        resid = c - np.polyval(coef, tt - t0)
        shift.append(float(np.mean(resid[in_dip])))
    # (b) regression: resid = -d * g, g = f/(1-f), drift refit jointly.
    # Design: [1, dt, dt^2, -g]; coefficient of -g is d.
    g = f / (1.0 - f)
    dt = tt - t0
    design = np.column_stack([np.ones_like(dt), dt, dt ** 2, -g])
    dvec = []
    for c in (xx, yy):
        keep = np.ones(len(c), bool)
        for _ in range(3):               # 5-sigma residual clip, refit
            coef, *_ = np.linalg.lstsq(design[keep], c[keep], rcond=None)
            resid = c - design @ coef
            mad = 1.4826 * np.median(np.abs(resid[keep]
                                            - np.median(resid[keep])))
            if mad == 0:
                break
            new_keep = np.abs(resid - np.median(resid[keep])) < 5 * mad
            if (new_keep == keep).all():
                break
            keep = new_keep
        dvec.append(float(coef[3]))
    return {
        "shift_px": shift,                # [dcol, drow] in-dip mean shift
        "offset_px": dvec,                # [dcol, drow] implied source offset
        "n_in": int(in_dip.sum()),
        "fmax": float(fmax),
        "f_in_mean": float(np.mean(f[in_dip])),
    }


def gaia_neighbours(ra, dec, radius_arcsec=20.0):
    """Gaia DR3 stars within radius of (ra, dec) degrees, via TAP sync."""
    adql = (
        "SELECT source_id, ra, dec, phot_g_mean_mag, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) * 3600 AS sep_arcsec "
        "FROM gaiadr3.gaia_source "
        f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
        f"CIRCLE('ICRS', {ra}, {dec}, {radius_arcsec / 3600.0})) "
        "ORDER BY sep_arcsec"
    )
    r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL",
                                      "FORMAT": "csv", "QUERY": adql},
                      timeout=300)
    r.raise_for_status()
    rows = []
    lines = [ln for ln in r.text.strip().splitlines() if ln]
    if len(lines) > 1:
        hdr = lines[0].split(",")
        for ln in lines[1:]:
            vals = ln.split(",")
            row = dict(zip(hdr, vals))
            rows.append({
                "source_id": row["source_id"],
                "ra": float(row["ra"]), "dec": float(row["dec"]),
                "g_mag": float(row["phot_g_mean_mag"]) if row["phot_g_mean_mag"] else None,
                "sep_arcsec": float(row["sep_arcsec"]),
            })
    return rows


def difference_image(tpf_path, t_dip, f_by_time):
    """Out-of-dip median minus in-dip mean image from the TPF.
    f_by_time: dict cadence time (rounded) -> depth fraction, from the LC.
    Returns peak/centroid positions in CCD pixel coordinates and the WCS.
    """
    with fits.open(tpf_path) as hdul:
        hdr0 = hdul[0].header
        data = hdul[1].data
        t = data["TIME"]
        cube = data["FLUX"]                      # (ncad, nrow, ncol)
        ap_hdr = hdul[2].header
        wcs = WCS(ap_hdr, naxis=2)
        ra_obj, dec_obj = hdr0["RA_OBJ"], hdr0["DEC_OBJ"]
    f = np.array([f_by_time.get(round(float(x), 6), 0.0) if np.isfinite(x)
                  else 0.0 for x in t])
    fmax = np.nanmax(f)
    if not np.isfinite(fmax) or fmax <= 0:      # no LC cadence matched: never fall back to "all cadences in-dip"
        raise RuntimeError("difference image: no in-dip cadences matched between LC and TPF")
    in_dip = np.isfinite(f) & (f > 0) & (f >= IN_FRAC * fmax)
    out_dip = (np.abs(t - t_dip) > 0.5) & (np.abs(t - t_dip) <= WINDOW_D)
    out_dip &= np.isfinite(t)
    in_img = np.nanmean(cube[in_dip], axis=0)
    out_img = np.nanmedian(cube[out_dip], axis=0)
    diff = out_img - in_img
    # per-pixel noise of the difference from out-of-dip cadence scatter
    # (median of n_out minus mean of n_in: variance sigma^2 (1/n_in + (pi/2)/n_out); DeepSeek review)
    noise = np.nanstd(cube[out_dip], axis=0) * np.sqrt(1.0 / max(in_dip.sum(), 1) + (np.pi / 2) / max(out_dip.sum(), 1))
    # peak pixel
    pk = np.unravel_index(np.nanargmax(diff), diff.shape)
    # flux-weighted centroid of positive part within 3 px of peak
    yy, xx = np.mgrid[0:diff.shape[0], 0:diff.shape[1]]
    near = (np.abs(xx - pk[1]) <= 2) & (np.abs(yy - pk[0]) <= 2)
    w = np.where(near & np.isfinite(diff), np.clip(diff, 0, None), 0.0)
    cx = float((w * xx).sum() / w.sum())
    cy = float((w * yy).sum() / w.sum())
    # target position in stamp pixels from WCS (0-based)
    tx, ty = wcs.world_to_pixel_values(ra_obj, dec_obj)
    # out-of-dip photocentre in the stamp (flux-weighted, finite positive pixels): the regression offset d is
    # relative to this photocentre, not to the catalogue target position (DeepSeek review)
    wo = np.where(np.isfinite(out_img), np.clip(out_img, 0, None), 0.0)
    pcx, pcy = float((wo * xx).sum() / wo.sum()), float((wo * yy).sum() / wo.sum())
    return {
        "shape": list(diff.shape),
        "n_in": int(in_dip.sum()), "n_out": int(out_dip.sum()),
        "peak_stamp_xy": [int(pk[1]), int(pk[0])],
        "peak_value_e_per_s": float(diff[pk]),
        "peak_noise_e_per_s": float(noise[pk]),
        "peak_snr": float(diff[pk] / noise[pk]),
        "diff_centroid_stamp_xy": [cx, cy],
        "target_stamp_xy": [float(tx), float(ty)],
        "peak_minus_target_px": [float(pk[1] - tx), float(pk[0] - ty)],
        "centroid_minus_target_px": [cx - float(tx), cy - float(ty)],
        "photocentre_stamp_xy": [pcx, pcy],
        "photocentre_minus_target_px": [pcx - float(tx), pcy - float(ty)],
        "diff_image": [[None if not np.isfinite(v) else round(float(v), 2)
                        for v in row] for row in diff],
        "_wcs": wcs,
    }


def analyse(kic, t_dip, depth_nom, fwhm_h, outdir):
    lc_path, tpf_path, lc_url, tpf_url = find_quarter_files(kic, t_dip, outdir)
    with fits.open(lc_path) as hdul:
        hdr0 = hdul[0].header
        d = hdul[1].data
        t = np.asarray(d["TIME"], float)
        flux = np.asarray(d["PDCSAP_FLUX"], float)
        ra_obj, dec_obj = float(hdr0["RA_OBJ"]), float(hdr0["DEC_OBJ"])
        quarter = int(hdr0["QUARTER"])
        series = {}
        for name in ("MOM_CENTR1", "MOM_CENTR2", "PSF_CENTR1", "PSF_CENTR2"):
            v = np.asarray(d[name], float)
            series[name] = v
        quality = np.asarray(d["SAP_QUALITY"], int)
    psf_present = bool(np.isfinite(series["PSF_CENTR1"]).any())
    # depth profile template from the real dip
    tt, f, _ = depth_fraction(t, flux, t_dip)
    rel = tt - t_dip
    f_clip = np.clip(f, 0, None)
    fmax = float(f_clip.max())
    t_min_flux = float(tt[np.argmax(f_clip)])
    result = {
        "kic": kic, "quarter": quarter, "t_dip_bkjd": t_dip,
        "lc_url": lc_url, "tpf_url": tpf_url,
        "ra_obj": ra_obj, "dec_obj": dec_obj,
        "psf_centroids_present": psf_present,
        "measured_fmax": fmax, "t_of_max_depth_bkjd": t_min_flux,
        "nominal_depth": depth_nom, "nominal_fwhm_h": fwhm_h,
    }
    # (a)+(b) for MOM (and PSF if present), errors from 50 control times
    rng = np.random.default_rng(RNG_SEED + kic)
    t_lo, t_hi = np.nanmin(t) + WINDOW_D, np.nanmax(t) - WINDOW_D
    controls = []                       # candidate control times; valid ones are kept below (up to N_NULL)
    while len(controls) < 6 * N_NULL:
        cand = rng.uniform(t_lo, t_hi)
        if abs(cand - t_dip) > 3.0:      # keep clear of the real dip
            controls.append(cand)
    for label, c1, c2 in (("MOM", "MOM_CENTR1", "MOM_CENTR2"),
                          ("PSF", "PSF_CENTR1", "PSF_CENTR2")):
        if not np.isfinite(series[c1]).any():
            result[label] = None
            continue
        meas = centroid_measurement(t, series[c1], series[c2], t_dip,
                                    rel, f_clip, quality)
        nulls = []
        for c0 in controls:              # draw until N_NULL controls are valid (gap-hit windows return None)
            n = centroid_measurement(t, series[c1], series[c2], c0, rel, f_clip, quality)
            if n is not None:
                nulls.append(n)
            if len(nulls) >= N_NULL:
                break
        if len(nulls) < 10:
            raise RuntimeError(f"only {len(nulls)} valid control windows for KIC {kic}")
        shift_err = np.std([n["shift_px"] for n in nulls], axis=0, ddof=1)
        off_err = np.std([n["offset_px"] for n in nulls], axis=0, ddof=1)
        # robust (MAD) errors too, in case of outlier control windows
        def mad_err(vals):
            vals = np.asarray(vals)
            return 1.4826 * np.median(np.abs(vals - np.median(vals, axis=0)),
                                      axis=0)
        result[label] = {
            "shift_px": meas["shift_px"],
            "shift_err_px": shift_err.tolist(),
            "shift_err_mad_px": mad_err([n["shift_px"] for n in nulls]).tolist(),
            "shift_arcsec": (np.array(meas["shift_px"]) * PIXEL_ARCSEC).tolist(),
            "offset_px": meas["offset_px"],
            "offset_err_px": off_err.tolist(),
            "offset_err_mad_px": mad_err([n["offset_px"] for n in nulls]).tolist(),
            "offset_arcsec": (np.array(meas["offset_px"]) * PIXEL_ARCSEC).tolist(),
            "n_in_dip_cadences": meas["n_in"],
            "f_in_mean": meas["f_in_mean"],
            "n_controls": len(nulls),
            "control_offset_median_px": np.median(
                [n["offset_px"] for n in nulls], axis=0).tolist(),
        }
    # (c) difference image
    f_by_time = {round(float(x), 6): float(y) for x, y in zip(tt, f_clip)}
    diff = difference_image(tpf_path, t_dip, f_by_time)
    wcs = diff.pop("_wcs")
    result["difference_image"] = diff
    # (b) Gaia neighbours, projected into stamp pixels and CCD offset frame.
    # MOM_CENTR1/2 are CCD column/row; stamp x/y increase with col/row, so
    # neighbour offset from target in stamp pixels = offset in CCD pixels.
    tx, ty = diff["target_stamp_xy"]
    neighbours = gaia_neighbours(ra_obj, dec_obj, 20.0)
    for nb in neighbours:
        nx, ny = wcs.world_to_pixel_values(nb["ra"], nb["dec"])
        nb["stamp_xy"] = [float(nx), float(ny)]
        nb["offset_from_target_px"] = [float(nx - tx), float(ny - ty)]
        pcx, pcy = diff["photocentre_stamp_xy"]
        nb["offset_from_photocentre_px"] = [float(nx - pcx), float(ny - pcy)]   # compare with MOM offset_px
    result["gaia_neighbours_20arcsec"] = neighbours
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="comet_centroid_data")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    results = []
    for kic, t_dip, depth, fwhm in TARGETS:
        res = analyse(kic, t_dip, depth, fwhm, args.outdir)
        results.append(res)
        mom = res["MOM"]
        print(f"KIC {kic} Q{res['quarter']} dip BKJD {t_dip} "
              f"fmax={res['measured_fmax']:.4f} "
              f"shift_px={np.round(mom['shift_px'],4)} "
              f"+/- {np.round(mom['shift_err_px'],4)} "
              f"offset_px={np.round(mom['offset_px'],3)} "
              f"+/- {np.round(mom['offset_err_px'],3)} "
              f"diff_centroid_minus_target_px="
              f"{np.round(res['difference_image']['centroid_minus_target_px'],3)}")
    out = os.path.join(args.outdir, "comet_centroid_results.json")
    with open(out, "w") as fh:
        json.dump(results, fh, indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()
