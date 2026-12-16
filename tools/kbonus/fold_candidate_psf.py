#!/usr/bin/env python3
"""Fold one KBonus PSF light curve (PSF_FLAT_FLUX, SAP_QUALITY == 0) at a candidate ephemeris (kbonus-cands, 2026-12-16).

Usage: fold_candidate_psf.py KBONUS.fits P_DAYS EPOCH_MJD DURATION_H [--ref TARGET_KBONUS.fits --g G --g-ref G_REF]
Depth = mean of a local out-of-transit band (1-4 durations from mid-transit) minus the in-transit mean (|t| < D/2),
in ppm of the source's own median PSF flux. The error is the standard deviation of the same depth at 400 random
epochs on the same light curve (red noise included); max_random_snr shows how far that noise reaches.
With --ref, also print the source's median flux relative to the reference source and the ratio expected from the
two Gaia G magnitudes: a ratio far above the expectation means KBonus cannot separate the two sources.
"""
import argparse, numpy as np
from astropy.io import fits
BKJD_TO_MJD = 54832.5
ap = argparse.ArgumentParser(); ap.add_argument('fits'); ap.add_argument('P', type=float); ap.add_argument('E', type=float)
ap.add_argument('D', type=float); ap.add_argument('--ref'); ap.add_argument('--g', type=float); ap.add_argument('--g-ref', type=float)
a = ap.parse_args()
def load(fn):
    d = fits.open(fn)[1].data
    t = np.asarray(d['TIME'], float); f = np.asarray(d['PSF_FLAT_FLUX'], float); q = np.asarray(d['SAP_QUALITY'])
    m = np.isfinite(t) & np.isfinite(f) & (q == 0)
    return t[m] + BKJD_TO_MJD, f[m]
def depth(t, f, P, E, D):
    x = (((t - E) / P + 0.5) % 1.0 - 0.5) * P * 24.0
    inn = np.abs(x) < D / 2; out = (np.abs(x) > D) & (np.abs(x) < 4 * D)
    if inn.sum() < 5 or out.sum() < 5: return np.nan, int(inn.sum())
    return float(np.mean(f[out]) - np.mean(f[inn])) * 1e6, int(inn.sum())
t, raw = load(a.fits)
if raw.size == 0:
    print('no usable PSF flux'); raise SystemExit
f = raw / np.median(raw) - 1.0
d0, nin = depth(t, f, a.P, a.E, a.D)
rnd = np.array([depth(t, f, a.P, a.E + a.P * u, a.D)[0] for u in np.random.default_rng(1).uniform(0.1, 0.9, 400)])
rnd = rnd[np.isfinite(rnd)]; err = float(np.std(rnd))
out = f'depth_ppm {d0:.1f} err_ppm {err:.1f} snr {d0 / err:.2f} n_in {nin} max_random_snr {np.max(np.abs(rnd)) / err:.2f}'
if a.ref:
    r = np.median(raw) / np.median(load(a.ref)[1]); e = 10 ** (-0.4 * (a.g - a.g_ref))
    out += f' flux_ratio_to_ref {r:.4f} expected_from_G {e:.4f}'
print(out)
