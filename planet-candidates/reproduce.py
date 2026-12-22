#!/usr/bin/env python3
"""Fold the Kepler light curves of the eight candidates and measure P, T0 and box depth.

Usage:  python reproduce.py --lc-dir LC --fig candidates_folded.png --json measured.json [--download]

LC must hold one folder per star, named by the nine-digit KIC number
(for example LC/009412623/), with the long-cadence *_llc.fits files from
https://archive.stsci.edu/pub/kepler/lightcurves/ . With --download, missing files are fetched
(about 8 MB per star).

Method: PDCSAP flux, quality flag 0, each quarter divided by its median; a cubic spline with knots
every 1 day, fitted with all transits masked, removes slow changes; upward outliers above 5 sigma are
dropped. The model is a box as long as the transit, smeared by the 29.4-minute exposure. Period and
mid-transit time maximise the fit; their errors come from 400 random resamplings of the transits.
Needs numpy, scipy, astropy, matplotlib."""
import argparse, glob, json, os, re, urllib.request
import numpy as np
from astropy.io import fits
from scipy.interpolate import LSQUnivariateSpline

# KIC: (label, period d, T0 BKJD (BJD-2454833), duration h, [other known signals to mask: P, T0, half-width h])
STARS = {
    9412623:  ("Kepler-1618",  11.1588,     866.985, 6.10, [(6.1082945, 131.8756, 3.6)]),
    5095499:  ("",              4.29497769, 134.098, 3.10, []),
    12734396: ("KOI-4303",     17.870741,   144.866, 3.83, [(200.721168, 280.0733, 7.5)]),
    5445873:  ("",              4.646215,   134.986, 4.00, []),
    7287677:  ("KOI-4815",     24.248068,   149.533, 4.71, [(18.3721835, 149.4627, 4.0)]),
    6342145:  ("",              4.72572349, 134.857, 2.13, []),
    11822200: ("",             41.05222534, 143.317, 5.70, []),
    7013575:  ("",              3.04621177, 133.436, 1.15, []),
}
EXPOSURE = 29.4244 / 1440


def fetch(kic, folder):
    name = f"{kic:09d}"
    base = f"https://archive.stsci.edu/pub/kepler/lightcurves/{name[:4]}/{name}/"
    page = urllib.request.urlopen(base, timeout=60).read().decode()
    os.makedirs(folder, exist_ok=True)
    for f in sorted(set(re.findall(r"kplr\d+-\d+_llc\.fits", page))):
        path = os.path.join(folder, f)
        if not os.path.exists(path):
            with open(path, "wb") as out:
                out.write(urllib.request.urlopen(base + f, timeout=120).read())


def offset(t, P, T0):
    """Time from the nearest predicted mid-transit, in days."""
    return (t - T0 + P / 2) % P - P / 2


def load(folder, masks):
    """Flattened flux. masks: list of (P, T0, half-width in days) kept out of the baseline fit."""
    T, F = [], []
    files = sorted(glob.glob(os.path.join(folder, "*_llc.fits")))
    if not files:
        raise SystemExit(f"no light curves in {folder} (try --download)")
    for fn in files:
        with fits.open(fn) as h:
            d = h[1].data
            t, f, q = (np.array(d[c], float) for c in ("TIME", "PDCSAP_FLUX", "SAP_QUALITY"))
        ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
        t, f = t[ok], f[ok] / np.median(f[ok])
        out = np.ones(len(t), bool)
        for P, T0, w in masks:
            out &= np.abs(offset(t, P, T0)) > w
        for s in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.5)[0] + 1):
            use = out[s].copy()
            if use.sum() < 50:
                continue
            for _ in range(5):
                a, b = t[s][use][0], t[s][use][-1]
                k = np.arange(a + 0.5, b - 0.5, 1.0)
                try:
                    trend = LSQUnivariateSpline(t[s][use], f[s][use], k, k=3)(t[s])
                except ValueError:      # a masked transit left a knot interval empty
                    x = t[s][use]
                    k = np.array([v for v in k if ((x > v - .5) & (x < v + .5)).sum() > 8])[::2]
                    trend = LSQUnivariateSpline(x, f[s][use], k, k=3)(t[s])
                r = f[s] - trend
                sd = 1.4826 * np.median(np.abs(r[use]))
                use = out[s] & (np.abs(r) < 4 * sd)
            inside = (t[s] >= a) & (t[s] <= b)
            T.append(t[s][inside]); F.append((f[s] / trend)[inside])
    t, f = np.concatenate(T), np.concatenate(F)
    sd = 1.4826 * np.median(np.abs(f - 1))
    keep = f - 1 < 5 * sd
    return t[keep], f[keep], sd


def box(x, dur):
    """Unit-depth box of length dur (days), averaged over one exposure."""
    return np.clip((dur / 2 + EXPOSURE / 2 - np.abs(x)) / EXPOSURE, 0, 1)


def measure(t, f, sd, P0, T0, dur, nboot=400, seed=1):
    """Best P and T0 near the given values, box depth, and errors from resampled transits."""
    n = np.round((t - T0) / P0).astype(int)
    x = t - T0 - n * P0
    near = np.abs(x) < max(3 * dur, 0.4)
    x, n, y = x[near], n[near], 1 - f[near]
    ev, idx = np.unique(n, return_inverse=True)
    shifts = np.arange(-0.16, 0.1601, 1 / 480)          # 3-minute steps
    A = np.empty((len(ev), len(shifts))); B = A.copy()
    for j, s in enumerate(shifts):
        m = box(x - s, dur)
        A[:, j] = np.bincount(idx, m * y, len(ev)); B[:, j] = np.bincount(idx, m * m, len(ev))
    good = B.max(1) > 0
    ev, A, B = ev[good], A[good], B[good]
    nm = int(round(np.average(ev, weights=B.max(1))))
    span = np.abs(ev - nm).max()
    dT = np.arange(-0.07, 0.0701, 1 / 720)
    dP = np.linspace(-0.08, 0.08, 97) / span
    a = np.zeros((len(ev), len(dT) * len(dP))); b = a.copy()
    sh = (dT[None, :, None] + (ev - nm)[:, None, None] * dP[None, None, :]).reshape(len(ev), -1)
    for i in range(len(ev)):
        a[i] = np.interp(sh[i], shifts, A[i]); b[i] = np.interp(sh[i], shifts, B[i])

    def best(w):
        sa, sb = w @ a, w @ b
        k = np.argmax(np.where(sa > 0, sa * sa / sb, 0))
        i, j = divmod(k, len(dP))
        return dT[i], dP[j], sa[k] / sb[k], sa[k] / np.sqrt(sb[k]) / sd
    d0, p0, depth, snr = best(np.ones(len(ev)))
    rng = np.random.default_rng(seed)
    R = np.array([best(np.bincount(rng.integers(0, len(ev), len(ev)), minlength=len(ev)).astype(float))
                  for _ in range(nboot)])
    e = (np.percentile(R, 84, axis=0) - np.percentile(R, 16, axis=0)) / 2
    return dict(P=P0 + p0, P_err=e[1], T0_bkjd=T0 + nm * P0 + d0, T0_err=e[0], depth_ppm=depth * 1e6,
                depth_err_ppm=e[2] * 1e6, snr_white=snr, n_transits=int(len(ev)))


def figure(res, curves, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 13, "font.family": "DejaVu Sans"})
    fig, axes = plt.subplots(4, 2, figsize=(8, 12.6))
    for i, (ax, (kic, r)) in enumerate(zip(axes.flat, res.items())):
        t, f = curves[kic]
        dur = r["duration_h"]
        x = offset(t, r["P"], r["T0_bkjd"]) * 24
        w = 2.5 * dur
        m = np.abs(x) < w
        step = dur / 5
        e = np.arange(-w, w + step / 2, step)
        k = np.digitize(x[m], e) - 1
        y = (f[m] - 1) * 1e6
        ok = [j for j in range(len(e) - 1) if (k == j).sum() > 5]
        c = [x[m][k == j].mean() for j in ok]
        v = [y[k == j].mean() for j in ok]
        s = [y[k == j].std() / np.sqrt((k == j).sum()) for j in ok]
        ax.axhline(0, color="0.8", lw=1, zorder=0)
        ax.errorbar(c, v, s, fmt="o", ms=4.5, color="#33475b", ecolor="#9aa7b4", lw=1.3)
        g = np.linspace(-w, w, 1500)
        ax.plot(g, -r["depth_ppm"] * box(g / 24, dur / 24), color="#d1495b", lw=2.4)
        ax.set_title(f"KIC {kic}\n{r['P']:.4g} days",
                     fontsize=14, fontweight="bold")
        ax.set_xlim(-w, w)
        ax.set_ylim(-1.75 * r["depth_ppm"], 0.95 * r["depth_ppm"])
        ax.spines[["top", "right"]].set_visible(False)
        if i % 2 == 0:
            ax.set_ylabel("Brightness change\n(parts per million)")
        if i > 5:
            ax.set_xlabel("Hours from mid-transit")
    fig.tight_layout(h_pad=1.4, w_pad=1.6)
    fig.savefig(path, dpi=130)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lc-dir", required=True)
    ap.add_argument("--fig", default="candidates_folded.png")
    ap.add_argument("--json", default="measured.json")
    ap.add_argument("--download", action="store_true")
    a = ap.parse_args()
    res, curves = {}, {}
    for kic, (name, P, T0, dur, other) in STARS.items():
        folder = os.path.join(a.lc_dir, f"{kic:09d}")
        if a.download:
            fetch(kic, folder)
        oth = [(p, x, w / 24) for p, x, w in other]
        t, f, sd = load(folder, [(P, T0, 0.75 * dur / 24 + 0.04)] + oth)
        for p, x, w in oth:                       # drop the star's other known signal
            keep = np.abs(offset(t, p, x)) > w
            t, f = t[keep], f[keep]
        r = measure(t, f, sd, P, T0, dur / 24)
        r.update(duration_h=dur, scatter_ppm=sd * 1e6)
        res[kic], curves[kic] = r, (t, f)
        print(f"KIC {kic}: P {r['P']:.6f} +- {r['P_err']:.6f} d, T0 {r['T0_bkjd'] + 2454833:.4f} +- "
              f"{r['T0_err']:.4f} BJD, depth {r['depth_ppm']:.0f} +- {r['depth_err_ppm']:.0f} ppm, "
              f"{r['n_transits']} transits", flush=True)
    json.dump(res, open(a.json, "w"), indent=1)
    figure(res, curves, a.fig)


if __name__ == "__main__":
    main()
