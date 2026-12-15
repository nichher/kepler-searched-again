"""Injection depth for a target MES (KR_INJ_MES in export_tps.py)."""
import numpy as np


def target_depth_ppm(flux, qtr, tmjd, P, t0, dur_h, mes):
    """Depth (ppm) that gives a box signal of duration dur_h about the target MES on this light curve:
    mes * sigma_D / sqrt(N), with sigma_D the robust scatter of non-overlapping duration-long bin means of the
    flux divided by a 1-day running median (per quarter, so red noise counts), and N the transits with at
    least half of their cadences valid. An estimate: NASA's MES uses whitened noise, so the measured MES of
    a recovered injection is what the report compares, binned by this target."""
    from numpy.lib.stride_tricks import sliding_window_view as swv
    nd = max(1, int(round(dur_h / 24 / (29.4243814 / 1440))))
    means = []
    for q in np.unique(qtr[qtr >= 0]):
        x = flux[(qtr == q) & np.isfinite(flux)]
        if x.size < 3 * 49:
            continue
        med = np.median(swv(np.pad(x, 24, mode='edge'), 49), axis=1)
        r = x / med - 1
        nb = r.size // nd
        if nb >= 3:
            means.append(r[:nb * nd].reshape(nb, nd).mean(axis=1))
    if not means:
        return float('nan')
    m = np.concatenate(means)
    sig = 1.4826 * np.median(np.abs(m - np.median(m)))
    ok = np.isfinite(flux) & np.isfinite(tmjd)
    ph = np.round((tmjd[ok] - t0) / P)
    near = np.abs(tmjd[ok] - t0 - ph * P) <= dur_h / 48
    ep, cnt = np.unique(ph[near], return_counts=True)
    ntr = int((cnt >= 0.5 * nd).sum())
    if ntr < 1:
        return float('nan')
    return float(1e6 * mes * sig / np.sqrt(ntr))
