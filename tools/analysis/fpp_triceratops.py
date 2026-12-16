#!/usr/bin/env python3
"""False-positive probability of the KIC 7287677 24.25 d signal with TRICERATOPS (Giacalone & Dressing 2020;
Giacalone et al. 2021), Kepler mode.

Light curve: Kepler long-cadence PDCSAP, all quarters (lightkurve), K04815.01 (DR25 ephemeris) masked, each quarter
flattened with a 1.5 d Savitzky-Golay window with the 24.25 d transits masked, folded at the search ephemeris,
|t - tc| < 0.75 d kept. The epoch is refined by a box scan of +-0.5 d before folding.

Variants (each run NRUN times, N draws):
  A: TIC neighbours within 10 Kepler pixels, no imaging constraint
  B: as A plus a Gaia-based contrast curve (no Gaia DR3 source within 12", target RUWE 1.05)
  C: as B, with every TIC neighbour beyond 2" dropped: the stacked difference image puts the source 0.46" +- 0.25"
     from the target (FREEZE.md 2026-12-15 17:06), so a neighbour > 2" (8 sigma) cannot be the host.
Multi-planet boost: the star also hosts K04815.01 (DR25 candidate, score 0.848). Lissauer et al. 2012 give a factor
of ~25 lower false-positive odds for a candidate in a multi-candidate Kepler system; reported separately because the
other KOI is itself unconfirmed.
"""
import argparse, json, os, sys, time
import numpy as np

BKJD_TO_MJD = 54832.5


def get_lc(kic, P, ep_bkjd, dur_h, kois, cache):
    import lightkurve as lk
    sr = lk.search_lightcurve(f"KIC {kic}", mission="Kepler", author="Kepler", exptime=1800)
    lcs = sr.download_all(download_dir=cache, flux_column="pdcsap_flux")
    ts, fs = [], []
    for lc in lcs:
        lc = lc.remove_nans().normalize()
        t = lc.time.value
        m = np.zeros(t.size, bool)
        for (Pk, ek, dk) in kois:                       # mask the known KOI
            m |= np.abs(((t - ek + 0.5 * Pk) % Pk) - 0.5 * Pk) < 0.75 * dk / 24
        lc = lc[~m]
        t = lc.time.value
        tm = np.abs(((t - ep_bkjd + 0.5 * P) % P) - 0.5 * P) < 1.0 * dur_h / 24   # this signal, wide mask
        flat = lc.flatten(window_length=73, polyorder=2, mask=tm, break_tolerance=10)
        ts.append(flat.time.value); fs.append(flat.flux.value)
    t = np.concatenate(ts); f = np.concatenate(fs)
    ok = np.isfinite(f)
    t, f = t[ok], f[ok]
    # 5-sigma clip of outliers (upward only, and very low points far from transit)
    med = np.median(f); mad = 1.4826 * np.median(np.abs(f - med))
    keep = f < med + 5 * mad
    return t[keep], f[keep], len(lcs)


def refine_epoch(t, f, P, ep, dur_h):
    best = (0, ep)
    for d in np.arange(-0.5, 0.5001, 0.01):
        ph = ((t - (ep + d) + 0.5 * P) % P) - 0.5 * P
        it = np.abs(ph) < 0.5 * dur_h / 24
        oot = (np.abs(ph) > dur_h / 24) & (np.abs(ph) < 0.75)
        if it.sum() < 20:
            continue
        dep = np.median(f[oot]) - np.mean(f[it])
        snr = dep / (np.std(f[oot]) / np.sqrt(it.sum()))
        if snr > best[0]:
            best = (snr, ep + d, dep)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kic", type=int, default=7287677)
    ap.add_argument("--period", type=float, default=24.24789803)
    ap.add_argument("--epoch-mjd", type=float, default=54982.027882)
    ap.add_argument("--dur-h", type=float, default=4.5)
    ap.add_argument("--quarters", default="2,3,4,5")
    ap.add_argument("--n", type=int, default=1000000)
    ap.add_argument("--nrun", type=int, default=3)
    ap.add_argument("--variants", default="A,B,C")
    ap.add_argument("--out", default="/tmp/out")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cache = os.path.join(a.out, "..", "lkcache"); os.makedirs(cache, exist_ok=True)
    import triceratops.triceratops as tr

    ep = a.epoch_mjd - BKJD_TO_MJD
    kois = [(18.3721835, 54981.9627 - BKJD_TO_MJD, 3.738)]   # K04815.01, data/known/dr25_koi_ephem.csv
    t, f, nq = get_lc(a.kic, a.period, ep, a.dur_h, kois, cache)
    print(f"light curve: {nq} quarters, {t.size} cadences")
    snr0 = refine_epoch(t, f, a.period, ep, a.dur_h)
    print(f"epoch scan: best offset {snr0[1] - ep:+.3f} d, box depth {snr0[2] * 1e6:.1f} ppm, snr {snr0[0]:.1f}")
    ep = snr0[1]
    ph = ((t - ep + 0.5 * a.period) % a.period) - 0.5 * a.period
    sel = np.abs(ph) < 0.75
    time_f, flux_f = ph[sel], f[sel]
    oot = np.abs(time_f) > a.dur_h / 24
    sig = float(np.std(flux_f[oot]))
    depth = float(np.median(flux_f[oot]) - np.mean(flux_f[np.abs(time_f) < 0.5 * a.dur_h / 24]))
    flux_f = flux_f / np.median(flux_f[oot])
    np.savetxt(os.path.join(a.out, "folded_lc.txt"), np.c_[time_f, flux_f], fmt="%.6f %.7f",
               header=f"KIC {a.kic} P={a.period} epoch_bkjd={ep:.5f}; days from mid-transit, normalised flux")
    print(f"folded: {time_f.size} points, per-point sigma {sig * 1e6:.0f} ppm, depth {depth * 1e6:.1f} ppm")

    qs = np.array([int(x) for x in a.quarters.split(",")])
    res = {"kic": a.kic, "period": a.period, "epoch_bkjd": ep, "depth_ppm": depth * 1e6, "sigma_ppm": sig * 1e6,
           "n_points": int(time_f.size), "quarters_for_pixels": qs.tolist(), "N": a.n, "runs": {}}
    cc = os.path.join(a.out, "gaia_contrast.txt")
    # Gaia DR3: no source within 12"; DR3 resolves pairs down to ~0.7" at small contrast and reaches ~dG 4-6 by 2-4"
    # (Ziegler et al. 2018, Brandeker & Cataldi 2019). Conservative curve, visual band:
    np.savetxt(cc, np.array([[0.7, 0.0], [1.0, 1.5], [1.5, 3.0], [2.0, 4.0], [3.0, 5.0], [5.0, 6.0], [12.0, 6.0]]),
               fmt="%.2f")
    for v in a.variants.split(","):
        target = tr.target(ID=a.kic, sectors=qs, mission="Kepler", search_radius=10, lightkurve_cache_dir=cache)
        target.calc_depths(tdepth=depth)
        st = target.stars
        if v == "C":                             # after calc_depths, as remove_nearby_stars() asks
            from astropy.coordinates import SkyCoord
            c0 = SkyCoord(st["ra"].values[0], st["dec"].values[0], unit="deg")
            c = SkyCoord(st["ra"].values, st["dec"].values, unit="deg")
            sep = c0.separation(c).arcsec
            drop = [x for x, d in zip(st["ID"].values, sep) if d > 2.0 and x != st["ID"].values[0]]
            if drop:
                target.remove_star(np.array(drop))
        if v == "A":
            target.stars.to_csv(os.path.join(a.out, "stars_A.csv"), index=False)
        print(f"variant {v}: {len(target.stars)} stars, {int((target.stars['tdepth'] > 0).sum())} could host it")
        fpps, nfpps = [], []
        for r in range(a.nrun):
            t0 = time.time()
            target.calc_probs(time=time_f, flux_0=flux_f, flux_err_0=sig, P_orb=a.period,
                              contrast_curve_file=(cc if v in "BC" else None), filt="Vis",
                              N=a.n, parallel=True, exptime=0.0204, nsamples=20, verbose=0)
            fpps.append(float(target.FPP)); nfpps.append(float(target.NFPP))
            print(f"  run {r}: FPP {target.FPP:.4g}  NFPP {target.NFPP:.4g}  ({time.time() - t0:.0f} s)", flush=True)
            if r == 0:
                target.probs.to_csv(os.path.join(a.out, f"probs_{v}.csv"), index=False)
        fpp = float(np.mean(fpps)); boost = 25.0
        fpp_multi = fpp / (fpp + boost * (1 - fpp)) if fpp < 1 else 1.0
        res["runs"][v] = {"FPP": fpps, "NFPP": nfpps, "FPP_mean": fpp, "FPP_std": float(np.std(fpps)),
                          "NFPP_mean": float(np.mean(nfpps)), "FPP_with_multi_boost_25": fpp_multi}
        json.dump(res, open(os.path.join(a.out, "fpp_result.json"), "w"), indent=1)
    print(json.dumps(res["runs"], indent=1))


if __name__ == "__main__":
    main()
