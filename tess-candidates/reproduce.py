#!/usr/bin/env python3
"""Fit the TESS transits of the six stars in candidates.csv and draw the folded light curves.

Usage:  python reproduce.py --lc-dir LC --download [--fig candidates_folded.png] [--json measured.json]

Data: the public QLP full-frame-image light curves (https://archive.stsci.edu/hlsp/qlp), one file per star
and sector, fetched from MAST with --download into LC/<TIC number>/. Only sectors with a transit are fetched.

Method: column SAP_FLUX (the detrended QLP columns flatten transits this long), quality flag 0. Around each
transit a straight line or parabola is fitted together with a trapezoid that is the same for all transits of
the star. Then each transit gets its own mid-time, and a straight line through the times gives the period.
Transits with less than 70% of the dip, or too little data on one side, are left out.

The table in candidates.csv also uses two other light curves (our own from the TESS pixels, and TGLC) and a
full transit model, so its numbers differ a little from what this script prints.
Needs numpy, astropy, matplotlib."""
import argparse, glob, json, os, urllib.error, urllib.request
import numpy as np
from astropy.io import fits

# TIC: (period d, mid-transit BTJD = BJD - 2457000, duration h, sectors with a usable QLP transit)
STARS = {
    300240005: (99.4008, 3216.546, 7.7, [1, 4, 8, 30, 33, 63, 66, 88, 96, 98]),
    357127500: (115.4308, 2680.883, 9.2, [16, 21, 25, 80, 84]),
    260003386: (30.7281, 2468.070, 12.1, [1, 2, 5, 7, 9, 10, 27, 31, 32, 33, 36, 37, 62, 64, 66, 67, 68, 69, 87,
                                         88, 89, 90, 93, 96, 97]),
    32089427: (370.9907, 2242.674, 22.7, [7, 61, 89]),
    149253288: (80.6776, 2813.092, 9.0, [2, 11, 31, 37, 61, 67, 88, 94, 97]),
    229706495: (102.6058, 2592.282, 8.8, [17, 21, 24, 47, 58, 73, 81, 85]),
}
MAST = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/"


def fetch(tic, sectors, folder):
    os.makedirs(folder, exist_ok=True)
    t = f"{tic:016d}"
    for s in sectors:
        name = f"hlsp_qlp_tess_ffi_s{s:04d}-{t}_tess_v01_llc.fits"
        path = os.path.join(folder, name)
        if os.path.exists(path):
            continue
        url = f"{MAST}s{s:04d}/{t[:4]}/{t[4:8]}/{t[8:12]}/{t[12:]}/{name}"
        try:
            data = urllib.request.urlopen(url, timeout=120).read()
        except urllib.error.HTTPError as e:
            print(f"  TIC {tic} sector {s}: {e}")
            continue
        with open(path, "wb") as out:
            out.write(data)


def trapezoid(x, dur, ing, exp):
    """Unit-depth trapezoid: full length dur (days), ingress = ing * dur, averaged over one exposure."""
    x = np.abs(x[:, None] + (np.arange(7) - 3) / 7 * exp)
    return np.clip((dur / 2 - x) / (ing * dur), 0, 1).mean(1)


def cut(t, f, tc, dur):
    """Data around one transit, or None if too little of it was seen."""
    u = t - tc
    near = np.abs(u) < max(1.7 * dur, 0.6 + dur / 2)
    u, f = u[near], f[near]
    if len(u) < 20:
        return None
    cad = np.median(np.diff(u))
    before, after = (u < -0.6 * dur).sum() * cad, (u > 0.6 * dur).sum() * cad
    if (np.abs(u) < dur / 2).sum() * cad < 0.7 * dur or min(before, after) < 0.3 * dur:
        return None
    order = 2 if min(before, after) > 0.8 * dur else 1
    for _ in range(4):
        out = np.abs(u) > 0.6 * dur
        r = f / np.polyval(np.polyfit(u[out], f[out], order), u) - 1
        sd = 1.4826 * np.median(np.abs(r[out] - np.median(r[out])))
        keep = (np.abs(r) < 5 * sd) | (~out & (r < 0) & (r > -0.08))
        u, f = u[keep], f[keep]
    out = np.abs(u) > 0.6 * dur
    r = (f / np.polyval(np.polyfit(u[out], f[out], order), u) - 1)[out]
    n = max(2, int(dur / 3 / cad))                         # slow noise: scatter of averages of n points
    q = len(r) // n
    slow = np.std(r[:q * n].reshape(q, n).mean(1)) / (sd / np.sqrt(n)) if q > 2 else 1
    return dict(u=u, f=f, order=order, cad=cad, sd=sd * np.clip(slow, 1, 4), tc=tc)


def one(e, m, depth=None):
    """Fit baseline and depth for shape m: (chi2, depth, error); or chi2 at a fixed depth."""
    X = np.c_[np.vander(e["u"], e["order"] + 1), -m * np.median(e["f"])] / e["sd"]
    y = e["f"] / e["sd"]
    if depth is not None:
        y, X = y - X[:, -1] * depth, X[:, :-1]
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    chi2 = ((y - X @ c) ** 2).sum()
    return chi2 if depth is not None else (chi2, c[-1], np.linalg.inv(X.T @ X)[-1, -1] ** 0.5)


def measure(ev, dur0):
    n = np.array([e["n"] for e in ev])
    tc = np.array([e["tc"] for e in ev])
    shift = np.zeros(len(ev))

    def total(dur, ing):
        a = np.array([one(e, trapezoid(e["u"] - s, dur, ing, e["cad"])) for e, s in zip(ev, shift)])
        w = 1 / a[:, 2] ** 2
        D = (a[:, 1] * w).sum() / w.sum()
        return a[:, 0].sum() + ((a[:, 1] - D) ** 2 * w).sum(), D, a[:, 1], a[:, 2]
    for _ in range(4):
        dur, ing = min(((a, b) for a in dur0 * np.arange(0.7, 1.36, 0.05)
                        for b in (0.03, 0.06, 0.1, 0.15, 0.22, 0.3, 0.4, 0.49)), key=lambda p: total(*p)[0])
        dur, ing = min(((a, b) for a in dur + dur0 * np.arange(-0.04, 0.041, 0.01)
                        for b in np.clip(ing * np.array([0.7, 0.85, 1, 1.15, 1.3]), 0.01, 0.5)),
                       key=lambda p: total(*p)[0])
        _, D, d, de = total(dur, ing)
        grid = np.arange(-0.35 * dur - 0.05, 0.35 * dur + 0.05, 1 / 720)
        t, te = [], []
        for e in ev:
            c = np.array([one(e, trapezoid(e["u"] - s, dur, ing, e["cad"]), D) for s in grid])
            ok = grid[c < c.min() + 4]
            t.append(e["tc"] + grid[c.argmin()])
            te.append(max((ok[-1] - ok[0]) / 4, 1 / 1440))
        t, te = np.array(t), np.array(te)
        w = 1 / te ** 2
        n0 = int(round((n * w).sum() / w.sum()))
        A = np.c_[np.ones(len(n)), n - n0]
        C = np.linalg.inv((A * w[:, None]).T @ A)
        x = C @ (A.T @ (w * t))
        C = C * max(1, ((t - A @ x) ** 2 * w).sum() / max(1, len(n) - 2))
        new = A @ x - tc
        if np.abs(new - shift).max() < 3e-4:
            break
        shift = new
    spread = max(1, ((d - D) ** 2 / de ** 2).sum() / max(1, len(d) - 1))
    return dict(P=x[1], P_err=C[1, 1] ** 0.5, T0=x[0], T0_err=C[0, 0] ** 0.5, depth_ppm=D * 1e6,
                depth_err_ppm=(spread / (1 / de ** 2).sum()) ** 0.5 * 1e6, duration_h=dur * 24, ingress=ing,
                n_transits=len(ev), minutes_early_or_late=[round(v * 1440, 1) for v in t - A @ x])


def load(folder):
    for fn in sorted(glob.glob(os.path.join(folder, "*_llc.fits"))):
        with fits.open(fn) as h:
            d = h[1].data
            t, f, q = (np.array(d[c], float) for c in ("TIME", "SAP_FLUX", "QUALITY"))
        ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
        if ok.sum() > 60:
            yield t[ok], f[ok] / np.median(f[ok])


def figure(res, folded, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 13, "font.family": "DejaVu Sans"})
    fig, axes = plt.subplots(3, 2, figsize=(8, 9.8))
    for i, (ax, (tic, r)) in enumerate(zip(axes.flat, res.items())):
        x, y = folded[tic]
        dur, D = r["duration_h"], r["depth_ppm"] / 1e4
        w = 1.6 * dur
        k = np.floor((x + w) / (dur / 10)).astype(int)
        ok = [j for j in range(32) if (k == j).sum() > 5]
        c = [x[k == j].mean() for j in ok]
        v = [y[k == j].mean() for j in ok]
        s = [y[k == j].std() / np.sqrt((k == j).sum()) for j in ok]
        ax.axhline(0, color="0.8", lw=1, zorder=0)
        ax.errorbar(c, v, s, fmt="o", ms=4.5, color="#33475b", ecolor="#9aa7b4", lw=1.3)
        g = np.linspace(-w, w, 1000)
        ax.plot(g, -D * trapezoid(g, dur, r["ingress"], 0.2), color="#d1495b", lw=2.2)
        label = "371.0 or 742.0 days" if tic == 32089427 else f"{r['P']:.2f} days"
        ax.set_title(f"TIC {tic}\n{label}", fontsize=14, fontweight="bold")
        ax.set_xlim(-w, w)
        ax.set_ylim(-1.5 * D, 0.5 * D)
        ax.spines[["top", "right"]].set_visible(False)
        if i % 2 == 0:
            ax.set_ylabel("Brightness change (%)")
        if i > 3:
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
    res, folded = {}, {}
    for tic, (P, T0, dur, sectors) in STARS.items():
        folder = os.path.join(a.lc_dir, str(tic))
        if a.download:
            fetch(tic, sectors, folder)
        ev = {}
        for t, f in load(folder):
            for n in range(int(np.floor((t[0] - T0) / P)), int(np.ceil((t[-1] - T0) / P)) + 1):
                e = cut(t, f, T0 + n * P, dur / 24)
                if e:
                    ev[n] = dict(e, n=n)
        ev = list(ev.values())
        if len(ev) < 3:
            print(f"TIC {tic}: only {len(ev)} usable transits found (try --download)")
            continue
        r = measure(ev, dur / 24)
        n0 = int(round((r["T0"] - T0) / P))
        X, Y = [], []
        for e in ev:
            u = e["u"] + e["tc"] - (r["T0"] + (e["n"] - n0) * r["P"])
            out = np.abs(u) > 0.55 * r["duration_h"] / 24
            X.append(u * 24)
            Y.append((e["f"] / np.polyval(np.polyfit(u[out], e["f"][out], e["order"]), u) - 1) * 100)
        res[tic], folded[tic] = r, (np.concatenate(X), np.concatenate(Y))
        print(f"TIC {tic}: P {r['P']:.5f} +- {r['P_err']:.5f} d, mid-transit BJD {r['T0'] + 2457000:.4f} +- "
              f"{r['T0_err']:.4f}, depth {r['depth_ppm']:.0f} +- {r['depth_err_ppm']:.0f} ppm, "
              f"duration {r['duration_h']:.1f} h, {r['n_transits']} transits", flush=True)
    json.dump(res, open(a.json, "w"), indent=1, default=float)
    figure(res, folded, a.fig)


if __name__ == "__main__":
    main()
