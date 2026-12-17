#!/usr/bin/env python3
"""Profile transitleastsquares 2.3 backends (numba, fused-pl default, c, events, events-gpu) and wotan
on synthetic Kepler-like light curves with planted limb-darkened transits.

Writes one CSV row per (backend, star): wall time, best period, SDE, depth, and whether the planted
period was recovered (within 0.1 %, or a 1/2 or 2x alias). Synthetic data only; no real targets.
Usage: tls_bench.py --out res.csv --stars 4 --years 4 --backends numba,fused-pl,c,events,events-gpu
"""
import argparse, csv, os, sys, time
import numpy as np


def synth(rng, years, cadence_min, period, rp_rs, a_rs=None, spot_amp=0.01, noise=1e-4):
    import batman
    t = np.arange(0.0, 365.25 * years, cadence_min / 1440.0)
    for g0 in rng.uniform(0, t[-1], 6):            # Kepler-like gaps (downlinks, safe modes)
        t = t[(t < g0) | (t > g0 + rng.uniform(0.5, 4))]
    p = batman.TransitParams()
    p.t0 = rng.uniform(0, period); p.per = period; p.rp = rp_rs
    p.a = a_rs or (period / 365.25) ** (2 / 3) * 215.0; p.inc = 89.7; p.ecc = 0.0; p.w = 90.0
    p.u = [0.4, 0.25]; p.limb_dark = "quadratic"
    m = batman.TransitModel(p, t, supersample_factor=5, exp_time=cadence_min / 1440.0)
    prot = rng.uniform(5, 25)
    var = 1 + spot_amp * np.sin(2 * np.pi * t / prot) + 0.3 * spot_amp * np.sin(4 * np.pi * t / prot + 1)
    y = m.light_curve(p) * var + rng.normal(0, noise, t.size)
    return t, y, p.t0


def recovered(found, true):
    return any(abs(found / (true * k) - 1) < 1e-3 for k in (0.5, 1, 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--stars", type=int, default=4)
    ap.add_argument("--years", type=float, default=4)
    ap.add_argument("--cadence", type=float, default=29.4)
    ap.add_argument("--backends", default="numba,fused-pl,c,events,events-gpu")
    ap.add_argument("--threads", type=int, default=os.cpu_count())
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if not hasattr(np, "row_stack"):   # numba-cuda 0.30.4 (used by TLS events-gpu) registers numpy.row_stack, removed in numpy 2.5 (numba-cuda #907)
        np.row_stack = np.vstack
    import wotan, transitleastsquares as tls
    rng = np.random.default_rng(a.seed)
    rows = []
    stars = []
    for i in range(a.stars):
        period = rng.uniform(3, 60)
        rp = rng.uniform(0.012, 0.03)              # ~1.3-3.3 Earth radii on a Sun: low to moderate SNR
        t, y, t0 = synth(rng, a.years, a.cadence, period, rp)
        t0w = time.perf_counter()
        flat, trend = wotan.flatten(t, y, method="biweight", window_length=0.75, return_trend=True)
        tw = time.perf_counter() - t0w
        ok = np.isfinite(flat)
        stars.append((i, period, rp, t[ok], flat[ok]))
        rows.append(dict(backend="wotan-biweight", star=i, n=t.size, seconds=round(tw, 3)))
        print(f"star {i}: n={t.size} P={period:.4f} rp={rp:.4f} wotan {tw:.2f}s", flush=True)
    for be in a.backends.split(","):
        for (i, period, rp, t, f) in stars:
            try:
                model = tls.transitleastsquares(t, f)
                t0 = time.perf_counter()
                r = model.power(backend=be, use_threads=a.threads, show_progress_bar=False, verbose=False)
                dt = time.perf_counter() - t0
                rows.append(dict(backend=be, star=i, n=t.size, seconds=round(dt, 3), true_period=round(period, 6),
                                 period=round(float(r.period), 6), sde=round(float(r.SDE), 3),
                                 depth=round(float(r.depth), 7), duration=round(float(r.duration), 5),
                                 recovered=int(recovered(float(r.period), period))))
            except Exception as e:  # report and carry on with the next backend
                dt = time.perf_counter() - t0 if "t0" in dir() else 0
                rows.append(dict(backend=be, star=i, n=t.size, seconds=-1, error=repr(e)[:200]))
            print(rows[-1], flush=True)
    keys = ["backend", "star", "n", "seconds", "true_period", "period", "sde", "depth", "duration", "recovered", "error"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    sys.exit(main())
