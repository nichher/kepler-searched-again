#!/usr/bin/env python3
"""K2 front end for tools/kr_search.cu: one K2 target, one campaign (one or more llc files, e.g. the
two halves c111+c112 of campaign 11) -> a dump directory in the format of
tests/octave/pilot/stitch_dump.m (flux.f64, qlabel.f64, ..., meta.txt), so the Kepler search runs
unchanged on K2.

What replaces NASA's quarter stitching for K2 (K2 has no TPS run of its own in our pipeline):
  * flux: SAP_FLUX or PDCSAP_FLUX, whichever has the lower robust 6.5 h noise after the steps below
    (K2_FLUX=auto, default; sap or pdc forces one), cadences with bad quality bits dropped
    (BAD_BITS below, includes thruster firings), normalized to fractional flux;
  * pointing systematics (K2's 6-hour roll drift): decorrelation against POS_CORR1/2 in K2_DECOR_D-day
    windows (default 3; 0 = off), see decorrelate();
  * slow trends: a robust spline-like baseline (medians in KNOT_D-day bins, iteratively clipped so
    transits do not pull it down, linearly interpolated) is subtracted; the NASA wavelet whitening
    in kr_search then handles the remaining red noise;
  * positive outliers (> POS_SIG robust sigma, one or two cadences) are marked as outliers with fill
    value 0, as TPS's positive-outlier haircut;
  * gaps inside a file: filled with 0 plus white noise of the local scatter (seeded per target, so
    reproducible), listed in fillidx (zero weight in the fold, NASA de-emphasis ramps around long gaps);
  * cadences between two files of the same campaign: label -1 (outside any "quarter"), filled.
Each file is one whitening segment ("quarter" label 1, 2, ...).

Usage: k2_dump.py OUTDIR EPIC file1.fits [file2.fits ...]
       k2_dump.py --batch < jobs   (one "OUTDIR EPIC FILE [FILE ...]" per line; one process for many stars)
Env: K2_TRIM_START_D (days dropped at the start of each file, thermal settling; default 0.5),
     K2_KNOT_D (default 1.5), K2_DECOR_D (default 3), K2_INVERT=1 (flip the flux: false-alarm runs),
     K2_DURATIONS (comma list, hours; default DR25's 14).
Prints one line: "k2dump <epic> <campaign> ncad <n> good <k> cdpp_ppm <rms of 6.5 h means> ok".
"""
import os
import sys

import numpy as np
from astropy.io import fits

CPH = 2.0391251008976989          # long-cadence cadences per hour (Kepler and K2: same 29.4244 min)
CPD = 48.939002421544778
DR25_DURS = [1.5, 2, 2.5, 3, 3.5, 4.5, 5, 6, 7.5, 9, 10.5, 12, 12.5, 15]
# K2 quality bits dropped: attitude tweak 1, safe mode 2, coarse point 4, earth point 8,
# argabrightening 16, desat 32, manual exclude 128, impulsive outlier 512? (kept: we clip positives
# ourselves and negative "outliers" can be transits), detector anomaly 1024? no;
# 32768 (no fine point in K2), 65536 (K2: no data), 1048576 (thruster firing), 524288 (possible
# thruster firing: dropped too, conservative).
BAD_BITS = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 32768 | 65536 | 524288 | 1048576
POS_SIG = 5.0
BJD_TO_MJD = 54832.5               # K2 TIME = BJD - 2454833; MJD = BJD - 2400000.5


def robust_sigma(x):
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def baseline(t, y, knot_d):
    """Median in knot_d bins, clipped at 3 sigma (both sides, 3 rounds), interpolated linearly."""
    keep = np.isfinite(y)
    for _ in range(3):
        edges = np.arange(t[0], t[-1] + knot_d, knot_d)
        idx = np.digitize(t, edges) - 1
        cx, cy = [], []
        for b in range(len(edges) - 1):
            m = keep & (idx == b)
            if m.sum() >= 8:
                cx.append(np.median(t[m]))
                cy.append(np.median(y[m]))
        if len(cx) < 2:
            return np.full_like(y, np.nanmedian(y[keep]) if keep.any() else 0.0)
        base = np.interp(t, cx, cy)
        r = y - base
        s = robust_sigma(r[keep])
        if not np.isfinite(s) or s == 0:
            break
        keep = np.isfinite(y) & (np.abs(r) < 3 * s)
    return base


def read_file(path, trim_d):
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        cad = np.asarray(d["CADENCENO"], dtype=np.int64)
        t = np.asarray(d["TIME"], dtype=float)
        fs = {c: np.asarray(d[c], dtype=float) for c in ("SAP_FLUX", "PDCSAP_FLUX")}
        q = np.asarray(d["SAP_QUALITY"], dtype=np.int64)
        p1 = np.asarray(d["POS_CORR1"], dtype=float)
        p2 = np.asarray(d["POS_CORR2"], dtype=float)
        if not np.isfinite(p1).any():
            p1 = np.asarray(d["MOM_CENTR1"], dtype=float)
            p2 = np.asarray(d["MOM_CENTR2"], dtype=float)
        camp = h[0].header.get("CAMPAIGN")
        epic = h[0].header.get("KEPLERID")
    base = np.isfinite(t) & ((q & BAD_BITS) == 0) & np.isfinite(p1) & np.isfinite(p2)
    goods = {c: base & np.isfinite(f) & (f > 0) for c, f in fs.items()}
    if max(g.sum() for g in goods.values()) < 100:
        return None
    for c in goods:
        g = goods[c]
        if g.sum() < 100:
            continue
        # drop trim_d days at the start and after every gap > 0.5 d (thermal settling after pointing
        # changes and safe modes)
        tg = t[g]
        starts = np.concatenate([[tg[0]], tg[1:][np.diff(tg) > 0.5]])
        for s0 in starts:
            g &= ~((t >= s0) & (t < s0 + trim_d))
    return dict(cad=cad, t=t, fs=fs, goods=goods, p1=p1, p2=p2, camp=camp, epic=epic)


def robust_cdpp(r, k=13):
    """robust 6.5 h noise: 1.4826 x MAD of k-cadence running means (k=13 ~ 6.4 h)"""
    if len(r) <= k:
        return np.inf
    m = np.convolve(r, np.ones(k) / k, mode="valid")
    return 1.4826 * np.median(np.abs(m - np.median(m)))


def prepare(p, trim_d, decor_w, knot_d, choice):
    """Decorrelated, detrended fractional flux of one file for each flux column; keeps the column with
    the lower robust 6.5 h noise (choice 'auto'), or the named one ('sap' / 'pdc')."""
    best = None
    for col in ("SAP_FLUX", "PDCSAP_FLUX"):
        if choice == "sap" and col != "SAP_FLUX" or choice == "pdc" and col != "PDCSAP_FLUX":
            continue
        g = p["goods"][col]
        if g.sum() < 100:
            continue
        tg = p["t"][g]
        fg = p["fs"][col][g] / np.median(p["fs"][col][g]) - 1.0
        if decor_w > 0:
            fg = decorrelate(tg, fg, p["p1"][g], p["p2"][g], decor_w)
        fg = fg - baseline(tg, fg, knot_d)
        n6 = robust_cdpp(fg)
        if best is None or n6 < best[3]:
            best = (col, g, fg, n6)
    return best


def decorrelate(t, y, p1, p2, win_d):
    """Pointing decorrelation (a windowed stand-in for self-flat-fielding): in windows of win_d days,
    least squares of the flux on 1, t, t^2 and a cubic in the two position offsets, 3-sigma clipped
    (4 rounds, so transits do not enter the fit); returns the residual flux."""
    out = np.zeros_like(y)
    for a in np.arange(t[0], t[-1] + win_d, win_d):
        m = (t >= a) & (t < a + win_d)
        k = int(m.sum())
        if k == 0:
            continue
        if k < 30:
            out[m] = y[m] - np.median(y[m])
            continue
        x1 = p1[m] - p1[m].mean(); x2 = p2[m] - p2[m].mean(); tt = t[m] - t[m].mean()
        A = np.vstack([np.ones(k), tt, tt**2, x1, x2, x1 * x1, x2 * x2, x1 * x2, x1**3, x2**3]).T
        yy = y[m]
        keep = np.ones(k, bool)
        r = yy - np.median(yy)
        for _ in range(4):
            if keep.sum() < 15:
                break
            c, *_ = np.linalg.lstsq(A[keep], yy[keep], rcond=None)
            r = yy - A @ c
            s = robust_sigma(r[keep])
            if not np.isfinite(s) or s == 0:
                break
            keep = np.abs(r) < 3 * s
        out[m] = r
    return out


def run(argv):
    out, epic = argv[0], int(argv[1])
    files = argv[2:]
    trim_d = float(os.environ.get("K2_TRIM_START_D", "0.5"))
    knot_d = float(os.environ.get("K2_KNOT_D", "1.5"))
    decor_w = float(os.environ.get("K2_DECOR_D", "3"))
    durs = [float(x) for x in os.environ.get("K2_DURATIONS", ",".join(map(str, DR25_DURS))).split(",")]
    choice = os.environ.get("K2_FLUX", "auto")
    invert = os.environ.get("K2_INVERT", "0") == "1"
    parts = [p for p in (read_file(f, trim_d) for f in files) if p is not None]
    for p in parts:
        p["prep"] = prepare(p, trim_d, decor_w, knot_d, choice)
    parts = [p for p in parts if p["prep"] is not None]
    if not parts:
        print(f"k2dump {epic} - fail too-few-good-cadences")
        return 1
    for p in parts:
        if p["epic"] is not None and int(p["epic"]) != epic:
            print(f"k2dump {epic} - fail keplerid-mismatch {p['epic']}")
            return 1
    parts.sort(key=lambda p: p["cad"][p["prep"][1]][0])
    c0 = min(p["cad"][p["prep"][1]][0] for p in parts)
    c1 = max(p["cad"][p["prep"][1]][-1] for p in parts)
    cols = []
    n = int(c1 - c0 + 1)
    flux = np.zeros(n)
    lab = np.full(n, -1.0)
    isgood = np.zeros(n, bool)
    noise = np.zeros(n)
    # time of every cadence from a linear fit of time vs cadence number (all files)
    allc = np.concatenate([p["cad"][np.isfinite(p["t"])] for p in parts])
    allt = np.concatenate([p["t"][np.isfinite(p["t"])] for p in parts])
    a, b = np.polyfit(allc - c0, allt, 1)
    rng = np.random.default_rng(epic % (2**32))
    for qi, p in enumerate(parts, start=1):
        col, g, fg, n6 = p["prep"]
        cols.append(f"{'sap' if col == 'SAP_FLUX' else 'pdc'}:{n6 * 1e6:.1f}")
        cg = p["cad"][g] - c0
        lo, hi = cg[0], cg[-1]
        if invert:
            fg = -fg
        s = robust_sigma(fg)
        lab[lo:hi + 1] = qi
        flux[cg] = fg
        isgood[cg] = True
        noise[lo:hi + 1] = s
    # positive outliers (TPS haircut analogue): > POS_SIG robust sigma above zero
    out_ind = np.zeros(n)
    posout = []
    for qi in range(1, len(parts) + 1):
        m = (lab == qi) & isgood
        s = robust_sigma(flux[m])
        hit = np.where(m & (flux > POS_SIG * s))[0]
        posout.extend(hit.tolist())
    posout = np.array(sorted(posout), dtype=int)
    out_ind[posout] = 1
    out_fill = np.zeros(len(posout))
    # gaps: everything not good is filled (0 + white noise at the local scatter), weight 0 in the fold
    fill = np.where(~isgood)[0]
    sig = np.where(noise[fill] > 0, noise[fill], np.nanmedian(noise[noise > 0]) if (noise > 0).any() else 1e-4)
    flux[fill] = rng.normal(0.0, 1.0, len(fill)) * sig
    if not np.all(np.isfinite(flux)):
        print(f"k2dump {epic} - fail nonfinite")
        return 1
    os.makedirs(out, exist_ok=True)

    def w(name, x):
        np.asarray(x, dtype="<f8").tofile(os.path.join(out, name))

    w("flux.f64", flux)
    w("qlabel.f64", lab)
    w("outind.f64", out_ind)
    w("outfill.f64", out_fill)
    w("posout.f64", posout + 1)
    w("gapidx.f64", [])
    w("fillidx.f64", fill + 1)
    w("outidx.f64", [])
    w("discidx.f64", [])
    w("deemph0.f64", np.ones(n))
    w("durations.f64", durs)
    t_mid0 = b + BJD_TO_MJD
    camp = parts[0]["camp"]
    # robust 6.5 h noise of the good flux, ppm
    cd = robust_cdpp(flux[isgood]) * 1e6
    with open(os.path.join(out, "meta.txt"), "w") as fh:
        fh.write(f"kic {epic}\nncad {n}\nsr 3\ncph {CPH:.17g}\ncpd {CPD:.17g}\nt0mjd {t_mid0:.10f}\n")
        fh.write("minses 3\nrho 0.94999999999999996\n")
        fh.write(f"t0start_mjd {t_mid0 - 0.5 / CPD:.10f}\n")
        fh.write("tweak_cad 12\nsafemode_days 2\nmax_ar_order 25\nmax_corr_win_x 5\n")
        fh.write("dropout_thr 1000000\ntransit_thr 7.0999999999999996\nvar_win_x 7\nzero_cross 0\n")
        fh.write(f"disc_shape 0 1\nrmscdpp1 {cd:.10g}\n")
        fh.write(f"campaign {camp}\nngood {int(isgood.sum())}\nnfiles {len(parts)}\nflux {','.join(cols)}\n")
    print(f"k2dump {epic} {camp} ncad {n} good {int(isgood.sum())} cdpp_ppm {cd:.1f} flux {','.join(cols)} ok")
    return 0


def main():
    # --batch: one "OUTDIR EPIC FILE [FILE ...]" job per line on stdin, so that one process (one numpy and
    # astropy start-up, ~0.4 s) prepares many stars; prints one k2dump line per job, flushed at once
    if sys.argv[1:] == ["--batch"]:
        for line in sys.stdin:
            a = line.split()
            if len(a) < 3:
                continue
            try:
                run(a)
            except Exception as e:  # one bad file must not stop the worker
                print(f"k2dump {a[1]} - fail exception {type(e).__name__}: {str(e)[:120]}")
            sys.stdout.flush()
        return 0
    if len(sys.argv) < 4:
        print(__doc__, file=sys.stderr)
        return 2
    return run(sys.argv[1:])


if __name__ == "__main__":
    sys.exit(main())
