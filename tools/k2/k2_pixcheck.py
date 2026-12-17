#!/usr/bin/env python3
"""Pixel-level check of K2 transit signals: which star in the target-pixel stamp makes the dip.

For each signal (epic, camp, P, t0 [MJD], dur [h], depth [ppm]) it reads the K2 target pixel file(s) and builds a
pointing-matched difference image: every in-transit cadence minus the median of the 8 out-of-transit cadences
within 1.5 d that have the closest stamp centroid (this cancels most of K2's roll motion). Then:
  * registration: the out-of-transit image is fit with every Gaia source in the stamp (pixel-integrated Gaussians at
    their WCS positions plus one common shift, one common width, free fluxes), which fixes where each star sits;
  * localisation: a single Gaussian fit to the mean difference image gives where the dip comes from, with errors
    from a bootstrap over transits;
  * attribution: the difference image is fit as a sum of the stars' PSFs (target plus every neighbour bright enough
    to make the dip), giving how much of the dip each star carries and how deep its own eclipse would have to be.
Verdict: weak (difference image too faint to locate), on_target, off_target (names the neighbour), or unclear.
Usage: k2_pixcheck.py pix_in.tsv tpf_dir gaia_pos.csv out_dir"""
import csv, glob, math, os, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.special import erf

PIX = 3.98  # arcsec per K2 pixel
RNG = np.random.default_rng(1)


def psf(ny, nx, x0, y0, s):
    """pixel-integrated circular Gaussian, unit total flux; pixel (i,j) spans [j-0.5, j+0.5] x [i-0.5, i+0.5]"""
    xe = np.arange(nx + 1) - 0.5; ye = np.arange(ny + 1) - 0.5
    gx = np.diff(0.5 * erf((xe - x0) / (math.sqrt(2) * s)))
    gy = np.diff(0.5 * erf((ye - y0) / (math.sqrt(2) * s)))
    return np.outer(gy, gx)


KP = [None]


def read(files):
    halves = []
    for f in sorted(files):
        with fits.open(f) as h:
            d = h[1].data
            pc = [d[c].astype(float) if c in d.names else np.full(len(d), np.nan) for c in ("POS_CORR1", "POS_CORR2")]
            halves.append((d["TIME"].astype(float), d["FLUX"].astype(float), d["QUALITY"], WCS(h[2].header), h[2].data.copy(), pc[0], pc[1]))
            KP[0] = h[0].header.get("KEPMAG")
    # campaign halves (c101/c102...) have their own stamps: keep the half with most good cadences
    k = int(np.argmax([np.sum(np.isfinite(hv[0]) & (hv[2] == 0)) for hv in halves]))
    t, fl, q, W, AP, p1, p2 = halves[k]
    good = np.isfinite(t) & (q == 0)
    t, fl, p1, p2 = t[good], fl[good], p1[good], p2[good]
    pix_ok = np.isfinite(fl).mean(0) > 0.9
    fl = np.where(np.isfinite(fl), fl, 0.0) * pix_ok
    ok = fl.sum((1, 2)) > 0
    t, fl, p1, p2 = t[ok], fl[ok], p1[ok], p2[ok]
    k = t > t.min() + 0.5  # drop the first half day, as the search does
    return t[k] + 54832.5, fl[k], W, AP, pix_ok, p1[k], p2[k]


def centroids(fl):
    ny, nx = fl.shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    s = fl.sum((1, 2))
    return (fl * xx).sum((1, 2)) / s, (fl * yy).sum((1, 2)) / s


def diff_images(t, fl, P, t0, dur_d, p1, p2):
    """per transit event: every pixel is modelled on nearby out-of-transit cadences (within 1.5 d) as a smooth
    function of time and of the stamp light centre (K2 roll drift), the model is predicted at the in-transit
    cadences, and the difference image is model - data, averaged over the in-transit cadences of that event"""
    dt = ((t - t0) / P + 0.5) % 1.0 * P - 0.5 * P
    ep = np.round((t - t0 - dt) / P).astype(int)  # event number from the same phase as dt
    inn = np.abs(dt) < 0.35 * dur_d
    out = np.abs(dt) > 1.0 * dur_d
    ny, nx = fl.shape[1:]
    if np.isfinite(p1).mean() > 0.9 and np.isfinite(p2).mean() > 0.9 and np.nanstd(p1) > 0:
        g = np.isfinite(p1) & np.isfinite(p2)
        cx = np.interp(t, t[g], p1[g]); cy = np.interp(t, t[g], p2[g])
    else:
        ccx, ccy = centroids(fl)
        cx = np.interp(t, t[out], ccx[out]); cy = np.interp(t, t[out], ccy[out])
        cx[out], cy[out] = ccx[out], ccy[out]
    per_ev, n_in = [], 0
    for e in np.unique(ep[inn]):
        ii = np.where(inn & (ep == e))[0]
        tc = t[ii].mean()
        oo = np.where(out & (np.abs(t - tc) < 1.5))[0]
        if len(oo) < 30 or len(ii) < 1:
            continue
        def X(k):
            u, v, w = cx[k] - cx[oo].mean(), cy[k] - cy[oo].mean(), t[k] - tc
            return np.column_stack([np.ones(len(k)), w, w * w, u, v, u * u, v * v, u * v])
        Xo, Xi = X(oo), X(ii)
        Y = fl[oo].reshape(len(oo), -1)
        c = np.linalg.lstsq(Xo, Y, rcond=None)[0]
        # one round of 4-sigma clipping of outlier cadences
        r = Y - Xo @ c
        bad = np.abs(r).max(1) > 4 * np.std(r, 0).max() if False else (np.abs(r) > 4 * r.std(0)).any(1)
        if (~bad).sum() > 25:
            c = np.linalg.lstsq(Xo[~bad], Y[~bad], rcond=None)[0]
        D = (Xi @ c - fl[ii].reshape(len(ii), -1)).mean(0).reshape(ny, nx)
        per_ev.append(D); n_in += len(ii)
    if not per_ev:
        return None, None, None
    O = np.median(fl[out], 0)
    return np.array(per_ev), O, n_in


def fit_single(img, s0):
    ny, nx = img.shape
    j = np.unravel_index(np.argmax(img), img.shape)
    p0 = [img.max() * 2 * math.pi * s0 ** 2, j[1], j[0], s0, 0.0]
    def r(p):
        return (p[0] * psf(ny, nx, p[1], p[2], p[3]) + p[4] - img).ravel()
    res = least_squares(r, p0, bounds=([0, -1, -1, 0.4, -np.inf], [np.inf, nx, ny, 3.0, np.inf]))
    return res.x


def main():
    inp, tdir, gpos, out = sys.argv[1:5]
    os.makedirs(out + "/png", exist_ok=True)
    gaia = {}
    if os.path.exists(gpos):
        for r in csv.DictReader(open(gpos)):
            try:
                gaia.setdefault(r["epic"], []).append((float(r["ra"]), float(r["dec"]), float(r["phot_g_mean_mag"]), r["source_id"]))
            except ValueError:
                pass
    rows = list(csv.DictReader(open(inp), delimiter="\t"))
    res_rows = []
    for r in rows:
        e = r["epic"]; P = float(r["P"]); t0 = float(r["t0"]); dur_d = float(r["dur"]) / 24; depth = float(r["depth"]) * 1e-6
        files = glob.glob(f"{tdir}/ktwo{e}-c*_lpd-targ.fits.gz")
        o = {"epic": e, "group": r.get("group", ""), "P": r["P"], "depth_ppm": r["depth"]}
        try:
            t, fl, W, AP, pix_ok, p1, p2 = read(files)
            per_ev, O, n_in = diff_images(t, fl, P, t0, dur_d, p1, p2)
            if per_ev is None:
                raise RuntimeError("no in-transit cadences")
            ny, nx = O.shape
            Dm = per_ev.mean(0)
            nev = len(per_ev)
            if nev < 2:   # bootstrap errors are zero with one event: SNRs would be ~1e12 (DeepSeek audit 2026-12-17)
                raise RuntimeError("fewer than 2 events with pixel data")
            ap = (AP & 2) > 0
            o["n_events"] = nev; o["n_in"] = n_in
            boot = np.array([per_ev[RNG.integers(0, nev, nev)].mean(0) for _ in range(200)])
            ap_sum = boot[:, ap].sum(1)
            o["tpf_depth_ppm"] = round(Dm[ap].sum() / O[ap].sum() * 1e6, 1)
            o["diff_snr"] = round(Dm[ap].sum() / (ap_sum.std() + 1e-12), 1)
            # sources in pixel coordinates (0-based)
            srcs = []
            tx, ty = W.all_world2pix([[float(r["ra"]), float(r["dec"])]], 0)[0]
            gl = gaia.get(e, [])
            tgt_G = None
            if gl:
                d2 = [((g[0] - float(r["ra"])) * math.cos(math.radians(float(r["dec"])))) ** 2 + (g[1] - float(r["dec"])) ** 2 for g in gl]
                k = int(np.argmin(d2)); tgt_G = gl[k][2]
                for i, g in enumerate(gl):
                    x, y = W.all_world2pix([[g[0], g[1]]], 0)[0]
                    if -2 <= x <= nx + 1 and -2 <= y <= ny + 1 and g[2] < tgt_G + 7:
                        srcs.append({"x": x, "y": y, "G": g[2], "id": g[3], "tgt": i == k})
            if not any(s["tgt"] for s in srcs):
                srcs.insert(0, {"x": tx, "y": ty, "G": tgt_G or 0, "id": "target", "tgt": True})
            # registration: common shift + width; star fluxes solved linearly for each trial shape (fast in crowded stamps)
            srcs.sort(key=lambda S: (not S["tgt"], S["G"]))
            srcs = srcs[:40]
            w = pix_ok.ravel() / math.sqrt(max(O.max(), 1))
            Gt = tgt_G if tgt_G else 0.0
            rel = np.array([10 ** (-0.4 * (S["G"] - Gt)) for S in srcs])  # brightness ratios fixed from Gaia G
            def design(dx, dy, s):
                m = sum(r_ * psf(ny, nx, S["x"] + dx, S["y"] + dy, s) for r_, S in zip(rel, srcs)).ravel()
                return np.column_stack([m, np.ones(ny * nx)])
            def solve(p):
                A = design(*p) * w[:, None]
                c = np.linalg.lstsq(A, O.ravel() * w, rcond=None)[0]
                return c, A @ c - O.ravel() * w
            # coarse grid first: campaign 11a (c111) has a known roll error, so stamps can sit a pixel or more off their WCS;
            # star brightness ratios come from Gaia, so only a shift, a width, one scale and a background are fitted
            starts = [(gx, gy, gs) for gx in np.arange(-3, 3.01, 0.5) for gy in np.arange(-3, 3.01, 0.5) for gs in (0.8, 1.2)]
            best = min(starts, key=lambda p: np.sum(solve(p)[1] ** 2))
            ro = least_squares(lambda p: solve(p)[1], best, bounds=([-3.5, -3.5, 0.4], [3.5, 3.5, 3]))
            dx, dy, sig = ro.x
            cf = solve(ro.x)[0]
            for S, r_ in zip(srcs, rel):
                S["xr"], S["yr"] = S["x"] + dx, S["y"] + dy; S["flux"] = max(cf[0] * r_, 1e-9)
            o["reg_chi2_ratio"] = round(float(np.sum(solve(ro.x)[1] ** 2) / max(np.sum(solve((0, 0, ro.x[2]))[1] ** 2), 1e-9)), 3)
            tg = next(S for S in srcs if S["tgt"])
            o["reg_shift_px"] = round(math.hypot(dx, dy), 2); o["psf_sigma_px"] = round(sig, 2)
            # localisation of the dip
            fit = fit_single(Dm, sig)
            bx = []
            for b in boot[:100]:
                try:
                    bx.append(fit_single(b, sig)[1:3])
                except Exception:
                    pass
            bx = np.array(bx)
            ex, ey = bx.std(0) if len(bx) > 10 else (np.nan, np.nan)
            # out-of-transit light centre of the target: Gaussian fit in a 7x7 box round its registered position
            ix, iy = int(round(tg["xr"])), int(round(tg["yr"]))
            x0, y0 = max(ix - 3, 0), max(iy - 3, 0)
            box = O[y0:iy + 4, x0:ix + 4]
            fo = fit_single(box - np.median(O), sig)
            ox, oy = fo[1] + x0, fo[2] + y0
            o["wcs_vs_light_arcsec"] = round(math.hypot(ox - tg["xr"], oy - tg["yr"]) * PIX, 2)
            offx, offy = fit[1] - ox, fit[2] - oy
            off = math.hypot(offx, offy); err = math.hypot(ex, ey) / math.sqrt(2)
            o["dip_offset_arcsec"] = round(off * PIX, 2); o["dip_offset_err_arcsec"] = round(err * PIX, 2)
            err = math.hypot(err if np.isfinite(err) else 1.0, 0.5)  # 0.5 px systematic floor
            o["dip_offset_err_arcsec"] = round(err * PIX, 2)
            o["dip_offset_sigma"] = round(off / err, 1)
            # attribution among the stars that could make the dip
            cand = [S for S in srcs if S["tgt"] or 0.5 * S["flux"] >= depth * tg["flux"] * 0.5]
            A = np.array([psf(ny, nx, S["xr"], S["yr"], sig).ravel() for S in cand]).T
            A1 = np.hstack([A, np.ones((A.shape[0], 1))])
            def attrib(img):
                return np.linalg.lstsq(A1, img.ravel(), rcond=None)[0][:-1]
            a = attrib(Dm); ab = np.array([attrib(b) for b in boot])
            ae = ab.std(0)
            parts = []
            for S, ai, aei in zip(cand, a, ae):
                sep = math.hypot(S["xr"] - tg["xr"], S["yr"] - tg["yr"]) * PIX
                own = ai / S["flux"] if S["flux"] > 0 else np.inf
                parts.append((S, ai, aei, sep, own))
            tp = parts[0] if parts[0][0]["tgt"] else next(p for p in parts if p[0]["tgt"])
            o["target_share_snr"] = round(tp[1] / (tp[2] + 1e-12), 1)
            nb = [p for p in parts if not p[0]["tgt"]]
            best_nb = max(nb, key=lambda p: p[1] / (p[2] + 1e-12)) if nb else None
            if best_nb:
                o["best_nb"] = f'{best_nb[0]["id"]} sep={best_nb[3]:.1f}" dG={best_nb[0]["G"] - (tgt_G or 0):.1f} snr={best_nb[1] / (best_nb[2] + 1e-12):.1f} own_depth={min(best_nb[4], 9.99) * 100:.1f}%'
            # nearest star to the dip position
            near = min(srcs, key=lambda S: math.hypot(fit[1] - S["xr"], fit[2] - S["yr"]))
            o["nearest_to_dip"] = "target" if near["tgt"] else f'{near["id"]} ({math.hypot(near["xr"] - tg["xr"], near["yr"] - tg["yr"]) * PIX:.1f}" away)'
            o["n_sources"] = len(srcs)
            o["kepmag"] = KP[0]
            capable = [S for S in srcs if not S["tgt"] and S["flux"] >= depth * tg["flux"]]
            # saturation: K2 pixels fill near ~1.5e5 e-/s in long cadence; charge then bleeds along the column
            jy, jx = np.unravel_index(np.argmax(O), O.shape)
            o["peak_e_s"] = int(O.max())
            sat_any = O.max() > 1.5e5 or np.sum(O[:, jx] > 0.8 * O.max()) >= 3
            # which star saturates: the target if the peak pixel is within 2 px of it
            tgt_sat = sat_any and math.hypot(jx - tg["xr"], jy - tg["yr"]) <= 2.0
            o["saturated"] = 2 if tgt_sat else int(sat_any)  # 2 = target saturated, 1 = another star saturated
            # local dip signal at each star: difference flux within 1.5 px of it, with bootstrap SNR (a real
            # eclipse gives a positive sum; leftover pointing drift at a bright star gives a +/- pair that cancels)
            yy, xx = np.mgrid[:ny, :nx]
            ped = np.median(Dm); pedb = np.median(boot.reshape(len(boot), -1), 1)  # remove the stamp-wide offset
            def local(S):
                m = (xx - S["xr"]) ** 2 + (yy - S["yr"]) ** 2 <= 1.5 ** 2
                if not m.any():
                    return 0.0, 0.0
                v = (Dm[m] - ped).sum(); e_ = (boot[:, m] - pedb[:, None]).sum(1).std() + 1e-12
                return v / e_, v / max(O[m].sum(), 1e-9)
            lt_raw = local(tg)[0]
            o["target_local_snr"] = round(lt_raw, 1)
            loc = sorted(((local(S)[0], S) for S in capable), key=lambda z: -z[0])
            o["best_nb_local_snr"] = round(loc[0][0], 1) if loc else ""
            o["best_nb_local"] = f'{loc[0][1]["id"]} {math.hypot(loc[0][1]["xr"] - tg["xr"], loc[0][1]["yr"] - tg["yr"]) * PIX:.1f}" G={loc[0][1]["G"]:.1f}' if loc else ""
            # verdict: the dip position versus the registered positions of the target and of every neighbour bright
            # enough to make the dip (a 100% eclipse of it, diluted by the stamp light, reaches the measured depth)
            REG = 0.5  # px, systematic floor (registration, PSF model), as the DeepSeek review suggested
            st = err  # already includes the 0.5 px floor
            dt = math.hypot(fit[1] - tg["xr"], fit[2] - tg["yr"])
            dn = min(((math.hypot(fit[1] - S["xr"], fit[2] - S["yr"]), S) for S in capable), key=lambda z: z[0], default=(np.inf, None))
            o["dip_to_target_arcsec"] = round(dt * PIX, 2)
            o["dip_to_capable_nb_arcsec"] = round(dn[0] * PIX, 2) if dn[1] else ""
            o["capable_nb"] = f'{dn[1]["id"]} G={dn[1]["G"]:.1f}' if dn[1] else ""
            t_ok = dt < 3 * st or dt * PIX < 2.0
            n_ok = dn[1] is not None and (dn[0] < 3 * st or dn[0] * PIX < 2.0)
            # local dip signal decides first (robust to leftover pointing drift at bright stars), the dip position second
            lt = lt_raw; ln = loc[0][0] if loc else -np.inf
            # one neighbour throughout: the one with the strongest local dip, and its distance to the fitted dip
            if loc:
                bn = loc[0][1]; dbn = math.hypot(fit[1] - bn["xr"], fit[2] - bn["yr"])
                n_ok = dbn < 3 * st or dbn * PIX < 2.0
                o["dip_to_capable_nb_arcsec"] = round(dbn * PIX, 2); o["capable_nb"] = f'{bn["id"]} G={bn["G"]:.1f}'
            # a saturated target can only be cleared if the neighbour lies off its bleed column
            nb_clear = ln >= 5 and lt < 1.5 and (not loc or abs(loc[0][1]["xr"] - jx) > 1.5)
            # pointing/focus residual: a strong negative pixel (flux gained in transit) next to the target means the
            # difference image is dominated by image motion, not by an eclipse; then neither on nor off target is safe
            near_t = (xx - tg["xr"]) ** 2 + (yy - tg["yr"]) ** 2 <= 2.0 ** 2
            pstd = boot.std(0) + 1e-12
            neg = ((ped - Dm) / pstd)[near_t].max() if near_t.any() else 0.0
            o["neg_pix_snr"] = round(float(neg), 1)
            drift = neg >= 5
            nb_sep_px = math.hypot(loc[0][1]["xr"] - tg["xr"], loc[0][1]["yr"] - tg["yr"]) if loc else np.inf
            if o["saturated"] == 2 and not nb_clear:
                v = "saturated"  # bleed columns move the dip along the column; position cannot be trusted
            elif ln >= 5 and (lt < 1.5 or ((lt < 3 or ln > 4 * lt) and nb_sep_px >= 3)):
                v = "off_target"  # within 3 px the two stars' local regions overlap, so only a clear case counts
            elif max(lt, ln, o["diff_snr"]) < 5:
                v = "weak"
            elif lt >= 5 and ln < 3:
                v = "on_target"
            elif lt >= 3 and ln >= 3:
                # nearby stars' local regions overlap, so the fitted dip position decides
                v = "on_target" if (t_ok and not n_ok) else ("off_target" if (n_ok and not t_ok) else "blended")
            elif t_ok and not n_ok and lt >= 3:
                v = "on_target"
            else:
                v = "unclear"
            if drift and v in ("on_target", "off_target", "blended"):
                v = "drift"  # image-motion residual (a +/- pair at the target); the dip position cannot be trusted
            o["verdict"] = v
            # picture
            try:
                import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
                fig, axs = plt.subplots(1, 2, figsize=(8, 3.6))
                for axx, im, ttl in ((axs[0], O, "out of transit"), (axs[1], Dm, "difference (dip)")):
                    axx.imshow(im, origin="lower", cmap="viridis"); axx.set_title(ttl, fontsize=9)
                    for S in srcs:
                        axx.plot(S["xr"], S["yr"], "r*" if S["tgt"] else "wx", ms=9 if S["tgt"] else 6)
                    axx.contour(ap, levels=[0.5], colors="orange", linewidths=0.8)
                axs[1].plot(fit[1], fit[2], "co", mfc="none", ms=12); axs[0].plot(ox, oy, "c+", ms=12); axs[1].plot(ox, oy, "c+", ms=12)
                fig.suptitle(f"EPIC {e}  P={P:.3f} d  depth={r['depth']} ppm  verdict: {v}", fontsize=10)
                fig.savefig(f"{out}/png/{e}.png", dpi=90, bbox_inches="tight"); plt.close(fig)
            except Exception as ex:
                print(e, "plot failed", ex)
        except Exception as ex:
            o["verdict"] = "error"; o["error"] = str(ex)[:80]
        print(o, flush=True)
        res_rows.append(o)
    cols = ["group", "epic", "P", "depth_ppm", "tpf_depth_ppm", "diff_snr", "n_events", "dip_offset_arcsec", "dip_offset_err_arcsec",
            "dip_offset_sigma", "wcs_vs_light_arcsec", "dip_to_target_arcsec", "dip_to_capable_nb_arcsec", "capable_nb", "target_local_snr", "best_nb_local_snr", "best_nb_local", "neg_pix_snr", "peak_e_s", "kepmag", "saturated", "target_share_snr", "nearest_to_dip", "best_nb", "n_sources", "reg_shift_px", "reg_chi2_ratio", "psf_sigma_px", "verdict", "error"]
    with open(out + "/pixcheck.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for o in res_rows:
            f.write("\t".join(str(o.get(c, "")) for c in cols) + "\n")


if __name__ == "__main__":
    main()
