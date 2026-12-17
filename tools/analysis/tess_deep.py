#!/usr/bin/env python3
"""Deep TESS check of Kepler signals: predict every transit in every TESS sector that covers the star, carrying the
Kepler ephemeris uncertainty forward, stack the TESS data at those times and say whether TESS backs the signal,
rules it out, or cannot test it (with the depth TESS can rule out).

Builds on tools/analysis/tess_check.py (the quick check, which uses one light-curve product per star, a rough
period error and no photometry of its own). Differences:
  1. Ephemeris: refit from the Kepler long-cadence PDC data (box of the given duration on a (period, mid-time)
     grid, two passes). The grid posterior (inflated by the scatter of per-transit depths, which also absorbs
     red noise and modest TTVs) is the prior on where the TESS transits fall.
  2. TESS data, per sector: our own aperture photometry of a TESScut FFI cutout (four aperture sizes, systematics
     regressed on background and centroid, dilution from TIC neighbours), plus SPOC 2-min / 20-s and TESS-SPOC
     curves when they exist. Every sector keeps the product with the lowest undiluted noise, measured away from
     the predicted transits (so the choice cannot favour or hide the signal).
  3. Stack: for every point of the ephemeris grid, the depth of each predicted transit against its local
     baseline, weighted by a per-sector error that includes red noise (scatter of boxes at random times).
  4. Statistics: Bayes factor BF of "a transit of the Kepler depth on the Kepler ephemeris" over "no transit",
     averaged over the ephemeris prior; the same number for null ephemerides (phase offsets, or period offsets
     when the phase is lost) for a false-alarm rate; injections of the Kepler signal into the real TESS data
     for the recovery rate; and the smallest depth TESS rules out (BF < 1/100).
  5. Verdict:
       backs          BF >= 100, no null as high (FAP <= 2%), TESS depth 0.4-2.5x the Kepler depth
       rules out      BF <= 1/100 and injections recovered >= 80% of the time (so TESS could have seen it)
       can't test     no predicted transit in TESS data, expected TESS SNR < 3, or injections recovered < 50%
       mixed          anything else (TESS sensitive but the answer is in between, or a dip of the wrong depth)
     Single-transit signals: every trial period in [pmin, pmax] is marked excluded by Kepler (another transit
     would have shown), excluded by TESS (BF < 1/100), supported by TESS (BF >= 100) or open.
"backs" means TESS sees a consistent dip at the predicted times; it does not make the signal a planet.

Usage:  tess_deep.py --in list.csv --out DIR [--shard i/n] [--cache DIR] [--inj 20] [--nulls 99]
list.csv columns: kic, period_d, epoch_mjd, duration_h, depth_ppm, n_tr, kind (periodic|single|control), name,
pmin, pmax (single only).  Writes DIR/<kic>_<tag>.json, DIR/<kic>_<tag>.png and DIR/summary_<shard>.csv.
The numerical core (functions above "network parts") is pure numpy: tests/py/test_tess_deep.py."""
import argparse, csv, io, json, math, os, sys, time, urllib.parse, zipfile
import numpy as np

BKJD_TO_MJD = 2454833.0 - 2400000.5
BTJD_TO_MJD = 2457000.0 - 2400000.5
LN100 = math.log(100.0)


# ------------------------------------------------------------------ box sums on sorted data
class Series:
    """Sorted times t, residual r = 1 - flux (positive in transit), per-point sector index; cumulative sums for
    O(1) box means at any centre."""

    def __init__(self, t, r, sec=None):
        o = np.argsort(t)
        self.t = np.asarray(t, float)[o]
        self.r = np.asarray(r, float)[o]
        self.sec = (np.zeros(len(t), int) if sec is None else np.asarray(sec, int)[o])
        self.cs = np.concatenate([[0.0], np.cumsum(self.r)])

    def box(self, lo, hi):
        a = np.searchsorted(self.t, lo); b = np.searchsorted(self.t, hi)
        return self.cs[b] - self.cs[a], b - a, a

    def local_depth(self, tc, dur, gap=None, base=None):
        """Depth of a box at each centre tc (any shape) against the mean of the flux on both sides
        (from dur/2+gap to dur/2+base). Returns depth, n_in, n_left, n_right, index of first in-transit point."""
        gap = max(0.25 * dur, 0.04) if gap is None else gap
        base = max(1.5 * dur, 0.75) if base is None else base
        s_in, n_in, a = self.box(tc - dur / 2, tc + dur / 2)
        s_l, n_l, _ = self.box(tc - dur / 2 - base, tc - dur / 2 - gap)
        s_r, n_r, _ = self.box(tc + dur / 2 + gap, tc + dur / 2 + base)
        with np.errstate(invalid='ignore', divide='ignore'):
            d = s_in / n_in - (s_l + s_r) / (n_l + n_r)
        return d, n_in, n_l, n_r, a


def robust_std(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if x.size < 5:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


# ------------------------------------------------------------------ Kepler ephemeris posterior
def kepler_grid(ser, P0, t00, dur, sig, n_t=41, n_p=41, span=None, centre=None, half=None):
    """Delta chi^2 of a box (free depth) on a (period, mid-time) grid. Mid-time is at a reference epoch near the
    middle of the data (small P-t covariance). Returns dict with grids and per-point dchi2, depth, error."""
    if span is None:
        span = ser.t.max() - ser.t.min()
    tmid = 0.5 * (ser.t.max() + ser.t.min())
    tref0 = t00 + round((tmid - t00) / P0) * P0
    n_half = max(span / 2 / P0, 1.0)
    if centre is None:
        centre = (0.0, 0.0)
    if half is None:
        half = (dur, dur / n_half)
    dts = centre[0] + np.linspace(-half[0], half[0], n_t)
    dps = centre[1] + np.linspace(-half[1], half[1], n_p)
    n = np.arange(math.floor((ser.t.min() - tref0) / P0) - 1, math.ceil((ser.t.max() - tref0) / P0) + 2)
    DT, DP = np.meshgrid(dts, dps, indexing='ij')
    tc = (tref0 + DT)[..., None] + n[None, None, :] * (P0 + DP)[..., None]
    s, k, _ = ser.box(tc - dur / 2, tc + dur / 2)
    S, N = s.sum(-1), k.sum(-1)
    with np.errstate(invalid='ignore', divide='ignore'):
        depth = np.where(N > 0, S / N, 0.0)
        err = np.where(N > 0, sig / np.sqrt(N), np.inf)
    dchi2 = np.where(N > 0, np.maximum(depth, 0.0) ** 2 / err ** 2, 0.0)   # depth >= 0 prior
    return dict(tref0=tref0, dts=dts, dps=dps, dchi2=dchi2, depth=depth, err=err, n=n, P0=P0)


def per_transit_depths(ser, P, tref, dur, sig, n):
    tc = tref + n * P
    s, k, _ = ser.box(tc - dur / 2, tc + dur / 2)
    m = k >= 3
    return tc[m], s[m] / k[m], sig / np.sqrt(k[m])


def transit_times(ser, P, tref, dur, sig, n, snr_min=4.0):
    """Mid-time of each Kepler transit with per-transit SNR >= snr_min: box scan over +-0.75 dur, error from the
    Delta chi^2 = 1 interval (at least the scan step). Returns cycle numbers, times, errors, SNRs."""
    cad = float(np.median(np.diff(ser.t))) if ser.t.size > 1 else 0.0204
    step = min(cad / 3, dur / 30)
    dts = np.arange(-0.75 * dur, 0.75 * dur + step / 2, step)
    out = []
    for k in n:
        tc = tref + k * P + dts
        S, N, _ = ser.box(tc - dur / 2, tc + dur / 2)
        if N.max() < 0.5 * dur / cad:
            continue
        with np.errstate(invalid='ignore', divide='ignore'):
            dchi = np.where(N >= 0.5 * dur / cad, S * np.abs(S) / (N * sig ** 2), -np.inf)
        j = int(np.argmax(dchi))
        if dchi[j] < snr_min ** 2:
            continue
        ok = dchi >= dchi[j] - 1
        lo, hi = j, j
        while lo > 0 and ok[lo - 1]:
            lo -= 1
        while hi < len(dts) - 1 and ok[hi + 1]:
            hi += 1
        out.append((k, tc[j], max((dts[hi] - dts[lo]) / 2, step), math.sqrt(dchi[j])))
    if not out:
        return np.array([]), np.array([]), np.array([]), np.array([])
    a = np.array(out)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3]


def linear_ephemeris(nc, tt, et, tref_cycle_time, P):
    """Weighted straight-line fit t = tref + n P (n counted from the reference epoch); sigmas inflated by
    sqrt(chi2_red) when there are >= 3 times. Returns P, tref, sig_P, sig_t, cov, chi2r."""
    n = np.round((tt - tref_cycle_time) / P)
    w = 1 / et ** 2
    A = np.column_stack([np.ones_like(n), n])
    C = np.linalg.inv(A.T @ (A * w[:, None]))
    b = C @ (A.T @ (w * tt))
    res = tt - A @ b
    chi2r = float(np.sum(w * res ** 2) / (len(tt) - 2)) if len(tt) > 2 else 1.0
    C = C * max(1.0, chi2r)
    return float(b[1]), float(b[0]), math.sqrt(C[1, 1]), math.sqrt(C[0, 0]), float(C[0, 1]), chi2r


def kepler_posterior(ser, P0, t00, dur, sig=None):
    """Ephemeris (P, tref) and its uncertainty from the Kepler data.
    (a) Two-pass grid posterior of a box with free depth; temperature = per-transit depth chi2_red clipped to
        [1, 4] (red noise; inconsistent depths say little about timing, so the clip).
    (b) When >= 2 transits have per-transit SNR >= 4: a straight-line fit to the individual mid-times, inflated by
        the timing chi2_red (absorbs TTVs and red noise in timing).
    The larger of (a) and (b) is kept for each sigma, then x1.5 for the box model (sharper edges than a real
    transit), with the grid step as a floor."""
    if sig is None:
        sig = robust_std(ser.r)
    g1 = kepler_grid(ser, P0, t00, dur, sig)
    i = np.unravel_index(np.argmax(g1['dchi2']), g1['dchi2'].shape)
    P1 = P0 + g1['dps'][i[1]]; tr1 = g1['tref0'] + g1['dts'][i[0]]
    tcs, d_i, e_i = per_transit_depths(ser, P1, tr1, dur, sig, g1['n'])
    dbar = np.sum(d_i / e_i ** 2) / np.sum(1 / e_i ** 2) if len(d_i) else np.nan
    chi2r = float(np.sum((d_i - dbar) ** 2 / e_i ** 2) / max(len(d_i) - 1, 1)) if len(d_i) > 1 else 1.0
    temp = min(max(1.0, chi2r), 4.0)
    w = np.exp((g1['dchi2'] - g1['dchi2'].max()) / (2 * temp))
    w /= w.sum()
    DT, DP = np.meshgrid(g1['dts'], g1['dps'], indexing='ij')
    mt, mp = np.sum(w * DT), np.sum(w * DP)
    st = math.sqrt(max(np.sum(w * (DT - mt) ** 2), 0)); sp = math.sqrt(max(np.sum(w * (DP - mp) ** 2), 0))
    step_t = np.diff(g1['dts'][:2])[0]; step_p = np.diff(g1['dps'][:2])[0]
    half = (max(5 * st, 3 * step_t), max(5 * sp, 3 * step_p))
    g2 = kepler_grid(ser, P0, t00, dur, sig, n_t=61, n_p=61, centre=(mt, mp), half=half)
    w2 = np.exp((g2['dchi2'] - g2['dchi2'].max()) / (2 * temp)); w2 /= w2.sum()
    DT, DP = np.meshgrid(g2['dts'], g2['dps'], indexing='ij')
    mt, mp = np.sum(w2 * DT), np.sum(w2 * DP)
    ct = np.sum(w2 * (DT - mt) ** 2); cp = np.sum(w2 * (DP - mp) ** 2); ctp = np.sum(w2 * (DT - mt) * (DP - mp))
    j = np.unravel_index(np.argmax(g2['dchi2']), g2['dchi2'].shape)
    # warning signs that a Gaussian summary misrepresents the posterior: mass at the grid edge, or the
    # posterior mean sitting far down the likelihood from the best fit (two modes / banana)
    edge = np.zeros(w2.shape, bool); edge[[0, -1], :] = True; edge[:, [0, -1]] = True
    im = int(np.argmin(np.abs(g2['dts'] - mt))); jm = int(np.argmin(np.abs(g2['dps'] - mp)))
    edge_mass = float(w2[edge].sum())
    mean_loss = float((g2['dchi2'][j] - g2['dchi2'][im, jm]) / (2 * temp))
    P, tref = P0 + mp, g2['tref0'] + mt
    s2t = np.diff(g2['dts'][:2])[0]; s2p = np.diff(g2['dps'][:2])[0]
    sig_t, sig_P = max(math.sqrt(ct), s2t), max(math.sqrt(cp), s2p)
    rho = ctp / math.sqrt(ct * cp) if ct > 0 and cp > 0 else 0.0
    # (b) individual transit times
    nc, tt, et, sn = transit_times(ser, P, tref, dur, sig, g2['n'])
    timing = dict(n_timed=int(len(tt)))
    if len(tt) >= 2:
        Pl, tl, sPl, stl, cl, c2t = linear_ephemeris(nc, tt, et, tref, P)
        timing.update(P_lin=Pl, tref_lin=tl, sig_P_lin=sPl, sig_t_lin=stl, chi2r_timing=c2t,
                      oc_max_h=float(np.max(np.abs(tt - (tl + np.round((tt - tref) / P) * Pl))) * 24))
        if sPl > sig_P or stl > sig_t:
            sig_P, sig_t = max(sig_P, sPl), max(sig_t, stl)
            rho = cl / (sPl * stl) if sPl > 0 and stl > 0 else 0.0
    sig_t *= 1.5; sig_P *= 1.5
    return dict(P=P, tref=tref, sig_P=sig_P, sig_t=sig_t, cov_tp=float(np.clip(rho, -0.99, 0.99) * sig_P * sig_t),
                depth=float(g2['depth'][j]), depth_err=float(g2['err'][j]) * math.sqrt(max(1.0, chi2r)),
                snr=float(math.sqrt(max(g2['dchi2'][j], 0))), chi2r=chi2r, n_tr=int(len(d_i)), sig_pt=sig,
                timing=timing, grid_edge_mass=edge_mass, loglike_loss_at_mean=mean_loss,
                prior_suspect=bool(edge_mass > 0.01 or mean_loss > LN100), grid=dict(P=(P0 + DP).ravel(), t=(g2['tref0'] + DT).ravel(), w=w2.ravel()))


def gaussian_prior_grid(P, tref, sig_P, sig_t, cov_tp=0.0, n_cyc_max=1.0, dur=0.1, max_pts=40000, k=3.5):
    """Grid over (P, tref) covering +-k sigma in whitened coordinates (zt, zp):
        P = P + sig_P zp,   tref = tref + sig_t sqrt(1-rho^2) zt + rho sig_t zp,
    so the grid follows the correlation ridge. Steps are fine enough that one step moves the furthest predicted
    transit by <= dur/4. Weights = standard normal in (zt, zp). Capped at max_pts (coarser; 'coarse' flag)."""
    sig_t = max(sig_t, 1e-6); sig_P = max(sig_P, 1e-9)
    rho = float(np.clip(cov_tp / (sig_t * sig_P), -0.999, 0.999))
    cond_t = sig_t * math.sqrt(1 - rho ** 2)
    n_cyc_max = max(abs(n_cyc_max), 1.0)
    h = dur / 4

    def size(width):
        return max(7, (int(math.ceil(2 * k * width / h)) + 1) | 1)
    nt = size(cond_t); npp = size(abs(rho) * sig_t + sig_P * n_cyc_max)
    coarse = False
    while nt * npp > max_pts:
        coarse = True
        if npp >= nt:
            npp = max(7, int(npp * 0.7) | 1)
        else:
            nt = max(7, int(nt * 0.7) | 1)
        if nt == 7 and npp == 7:
            break
    ZT, ZP = np.meshgrid(np.linspace(-k, k, nt), np.linspace(-k, k, npp), indexing='ij')
    DP = sig_P * ZP
    DT = cond_t * ZT + rho * sig_t * ZP
    w = np.exp(-0.5 * (ZT ** 2 + ZP ** 2)); w /= w.sum()
    sig_T_max = math.sqrt(max(sig_t ** 2 + (n_cyc_max * sig_P) ** 2 + 2 * n_cyc_max * abs(cov_tp), 0.0))
    return dict(P=(P + DP).ravel(), t=(tref + DT).ravel(), w=w.ravel(), coarse=coarse, shape=(nt, npp),
                sig_T_max=sig_T_max, k=k, sig_t=sig_t, sig_P=sig_P, cov_tp=float(cov_tp))


# ------------------------------------------------------------------ TESS stacking
def box_geometry(dur, period=None):
    """Gap and outer edge of the out-of-transit baseline on each side. For short periods the baseline stops
    half-way to the next transit, so a transit never sits in its neighbour's baseline and neighbouring
    measurements share no points."""
    gap = max(0.25 * dur, 0.04)
    base = max(1.5 * dur, 0.75)
    if period is not None and np.isfinite(period) and period > 0:
        base = max(gap + 0.5 * dur, min(base, (period - dur) / 2))
    return gap, base


def measure(ser, tc, dur, period=None):
    """Local box depth at centres tc with the geometry above. Also returns n_in, n_out, index of the first
    in-transit point, whether the whole window is in one sector, and the white-noise variance factor
    q = 1/n_in + 1/n_out (units of the per-point variance)."""
    gap, base = box_geometry(dur, period)
    d, k, nl, nr, ai = ser.local_depth(tc, dur, gap=gap, base=base)
    a = np.searchsorted(ser.t, tc - dur / 2 - base); b = np.searchsorted(ser.t, tc + dur / 2 + base)
    n = len(ser.t)
    same = (b > a) & (ser.sec[np.clip(a, 0, n - 1)] == ser.sec[np.clip(b - 1, 0, n - 1)])
    with np.errstate(invalid='ignore', divide='ignore'):
        q = 1 / np.maximum(k, 1) + 1 / np.maximum(nl + nr, 1)
    return d, k, nl + nr, ai, same, q


def q_ref(dur, cad, period=None):
    """q of a complete box at this cadence."""
    gap, base = box_geometry(dur, period)
    return cad / dur + cad / (2 * (base - gap))


def sector_noise(ser, dur, mask, rng, n=400, period=None):
    """Per-sector reference box noise: robust scatter of complete-box depths at random unmasked times (red noise
    included), each normalised to a complete box. A measurement with variance factor q then gets error
    noise * sqrt(q / q_ref). Returns dicts sector -> noise, sector -> cadence."""
    out_noise, out_cad = {}, {}
    gap, base = box_geometry(dur, period)
    for s in np.unique(ser.sec):
        m = ser.sec == s
        ts = ser.t[m]
        if ts.size < 50:
            continue
        cad = float(np.median(np.diff(ts)))
        out_cad[s] = cad
        free = ts[~mask[m]] if mask is not None else ts
        if free.size < 50:
            out_noise[s] = np.nan
            continue
        tc = rng.choice(free, size=min(n, free.size), replace=False) + rng.uniform(-cad / 2, cad / 2, min(n, free.size))
        d, k, no, _, same, q = measure(ser, tc, dur, period)
        ok = same & (k >= 0.7 * dur / cad) & (no >= 10) & np.isfinite(d)
        if mask is not None:
            # drop boxes whose whole window (transit + baseline) touches protected points; for short periods
            # every window does, so then only the in-transit part (+ gap) must stay clear (a real transit in
            # the baseline can only make the noise look larger)
            cm = np.concatenate([[0], np.cumsum(mask)])
            a = np.searchsorted(ser.t, tc - dur / 2 - base); b = np.searchsorted(ser.t, tc + dur / 2 + base)
            clear = (cm[b] - cm[a]) == 0
            if (ok & clear).sum() < 20:
                a = np.searchsorted(ser.t, tc - dur / 2 - gap); b = np.searchsorted(ser.t, tc + dur / 2 + gap)
                clear = (cm[b] - cm[a]) == 0
            ok &= clear
        qr = q_ref(dur, cad, period)
        out_noise[s] = robust_std(d[ok] * np.sqrt(qr / q[ok])) if ok.sum() >= 20 else np.nan
    return out_noise, out_cad


def stack(ser, Pg, tg, dur, noise, cad, need=0.5, keep=False, period=None):
    """Stacked depth at every grid point. Pg, tg arrays (G,). noise/cad: per-sector dicts.
    Returns d (G,), e (G,), ntr (G,) [, per-transit table for keep]."""
    Pg = np.atleast_1d(Pg).astype(float); tg = np.atleast_1d(tg).astype(float)
    if period is None:
        period = float(np.median(Pg))
    tmin, tmax = ser.t.min(), ser.t.max()
    nlo = int(np.floor(np.min((tmin - tg - dur) / Pg))); nhi = int(np.ceil(np.max((tmax - tg + dur) / Pg)))
    G = len(Pg)
    D = np.zeros(G); W = np.zeros(G); K = np.zeros(G, int)
    rows = []
    nall = np.arange(nlo, nhi + 1)
    sec_ids = np.array(sorted(noise))
    nz = np.array([noise[s] for s in sec_ids]); cz = np.array([cad[s] for s in sec_ids])
    lut_n = np.full(ser.sec.max() + 1 if ser.sec.size else 1, np.nan); lut_c = lut_n.copy()
    lut_n[sec_ids] = nz; lut_c[sec_ids] = cz
    tmid = 0.5 * (tg.min() + tg.max()); pmid = 0.5 * (Pg.min() + Pg.max())
    tcn = tmid + nall * pmid
    spread = np.abs(nall) * (Pg.max() - Pg.min()) / 2 + (tg.max() - tg.min()) / 2 + dur
    a = np.searchsorted(ser.t, tcn - spread); b = np.searchsorted(ser.t, tcn + spread)
    nall = nall[b > a]
    step = max(1, int(2e6 // max(G, 1)))
    for j in range(0, len(nall), step):
        n = nall[j:j + step]
        tc = tg[:, None] + n[None, :] * Pg[:, None]
        d, k, no, ai, same, q = measure(ser, tc, dur, period)
        sidx = ser.sec[np.clip(ai, 0, len(ser.t) - 1)]
        cads = lut_c[sidx]; sb = lut_n[sidx]
        with np.errstate(invalid='ignore', divide='ignore'):
            nexp = dur / cads
            ok = same & (k >= need * nexp) & (no >= 10) & np.isfinite(d) & np.isfinite(sb)
            e = sb * np.sqrt(q / q_ref(dur, cads, period))
            w = np.where(ok, 1 / e ** 2, 0.0)
        D += np.sum(np.where(ok, d, 0.0) * w, axis=1); W += w.sum(1); K += ok.sum(1)
        if keep:
            for gi in range(G):
                for c in np.where(ok[gi])[0]:
                    rows.append(dict(g=gi, n=int(n[c]), tc=float(tc[gi, c]), depth=float(d[gi, c]), err=float(e[gi, c]),
                                     sector=int(sidx[gi, c]), n_in=int(k[gi, c])))
    with np.errstate(invalid='ignore', divide='ignore'):
        dd = np.where(W > 0, D / W, np.nan); ee = np.where(W > 0, 1 / np.sqrt(W), np.inf)
    return (dd, ee, K, rows) if keep else (dd, ee, K)


def log_bf(d, e, w, depth):
    """log of the prior-weighted Bayes factor of depth `depth` over no transit (Gaussian likelihood of the stacked
    depth at each grid point; grid points with no data contribute lnLR = 0)."""
    with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
        l = np.where(np.isfinite(e) & np.isfinite(d), (2 * d * depth - depth ** 2) / (2 * e ** 2), 0.0)
    m = l.max()
    return float(m + math.log(np.sum(w * np.exp(l - m))))


def depth_limit(d, e, w, lo=1e-6, hi=0.5, n=241):
    """Smallest depth D such that every depth in [D, hi] has log BF <= -ln 100 (scanned on a log grid, since a
    prior-weighted BF need not fall monotonically with depth). NaN if even `hi` is not ruled out."""
    ds = np.geomspace(lo, hi, n)
    out = np.array([log_bf(d, e, w, x) <= -LN100 for x in ds])
    if not out[-1]:
        return float('nan')
    bad = np.where(~out)[0]
    return float(ds[0] if bad.size == 0 else ds[bad[-1] + 1])


def verdict(r):
    """r: dict with n_cov, snr_exp, inj_rec, lbf, fap, depth_ratio. Returns (label, note)."""
    if r['n_cov'] == 0:
        return "can't test", 'no predicted transit falls in TESS data'
    if not np.isfinite(r['snr_exp']) or r['snr_exp'] < 3:
        return "can't test", f"expected TESS SNR {r['snr_exp']:.1f}"
    if r['inj_rec'] < 0.5 and not (r['lbf'] >= LN100 and r['fap'] <= 0.02):
        return "can't test", f"injected copies recovered {r['inj_rec']:.0%} of the time"
    if r['lbf'] >= LN100 and r['fap'] <= 0.02:
        if 0.4 <= r['depth_ratio'] <= 2.5:
            return 'backs', f"log10 BF {r['lbf']/math.log(10):.1f}, FAP {r['fap']:.2f}, TESS/Kepler depth {r['depth_ratio']:.2f}"
        return 'mixed', f"dip at the predicted times but TESS/Kepler depth {r['depth_ratio']:.2f}"
    if r['lbf'] <= -LN100 and r['inj_rec'] >= 0.8:
        return 'rules out', f"log10 BF {r['lbf']/math.log(10):.1f}, injections recovered {r['inj_rec']:.0%}"
    return 'mixed', f"log10 BF {r['lbf']/math.log(10):.1f}, FAP {r['fap']:.2f}, injections {r['inj_rec']:.0%}"


def inject(ser, P, tref, dur, depth):
    """Copy of the series with a box transit added (residual + depth in transit)."""
    ph = ((ser.t - tref) / P + 0.5) % 1.0 - 0.5
    r = ser.r + np.where(np.abs(ph * P) < dur / 2, depth, 0.0)
    return Series(ser.t, r, ser.sec)


def analyse_periodic(ser, prior, dur, depth, noise, cad, rng, n_inj=20, n_null=99, prepare=None):
    """Everything after the TESS series is built. prior: gaussian_prior_grid dict (+ P0, t0, lost).
    TESS processing is phase-blind (nothing protected, long trend window), so the real stack, the nulls and the
    noise estimate all see identical processing. Injections go into the raw flux before detrending
    (prepare(event=(P, tref)) -> (series, noise, cad); without it, tests add a box to the built series) and
    measure how much of a transit the processing keeps; the Bayes factor then tests the depth TESS would really
    show (Kepler depth x attenuation). Nulls: the same search at phase offsets on the series with the real
    windows cut out; their scatter at the nominal ephemeris calibrates an error inflation factor (>= 1), and
    they give a Monte Carlo p-value (1 + exceed)/(1 + n). No p-value when the phase is lost at TESS."""
    Pg, tg, w = prior['P'], prior['t'], prior['w']
    P, t0 = prior['P0'], prior['t0']
    d, e, k = stack(ser, Pg, tg, dur, noise, cad, period=P)
    has = k > 0
    out = dict(n_cov=int(round(float(np.sum(w * k)))), n_cov_max=int(k.max()) if k.size else 0,
               frac_prior_covered=float(np.sum(w[has])))
    # injections (kept for the recovery test after calibration) and attenuation
    runs, atts = [], []
    for _ in range(n_inj):
        gi = int(rng.choice(len(w), p=w))
        if prepare is None:
            s2, ni, ci = inject(ser, Pg[gi], tg[gi], dur, depth), noise, cad
        else:
            s2, ni, ci = prepare(event=(Pg[gi], tg[gi]))
        if s2 is None:
            runs.append(None); continue
        di, ei, ki = stack(s2, Pg, tg, dur, ni, ci, period=P)
        runs.append((di, ei, ki))
        if ki[gi] > 0 and has[gi]:
            atts.append((di[gi] - d[gi]) / depth)
    att = float(np.clip(np.median(atts), 0.2, 1.0)) if len(atts) >= 3 else 1.0
    deff = depth * att
    out['attenuation'] = att; out['depth_tess_expected'] = deff
    # nulls
    kk = prior.get('k', 3.5)
    sep = 2 * kk * prior.get('sig_T_max', 0.0) + 1.5 * dur
    lost = bool(prior.get('lost', False) or sep >= P / 2)
    nulls, z = [], []
    if not lost and has.any():
        n = np.round((ser.t - t0) / P)
        var = prior.get('sig_t', 0.0) ** 2 + (n * prior.get('sig_P', 0.0)) ** 2 + 2 * n * prior.get('cov_tp', 0.0)
        cut = np.abs(ser.t - (t0 + n * P)) < kk * np.sqrt(np.maximum(var, 0.0)) + dur
        sn = Series(ser.t[~cut], ser.r[~cut], ser.sec[~cut])
        for _ in range(n_null):
            u = rng.uniform(sep, P - sep)
            dn, en, kn = stack(sn, Pg, tg + u, dur, noise, cad, period=P)
            if not (kn > 0).any():
                continue
            nulls.append((dn, en))
            d0, e0, k0 = stack(sn, [P], [t0 + u], dur, noise, cad, period=P)
            if k0[0] > 0:
                z.append(d0[0] / e0[0])
    z = np.array(z)
    infl = max(1.0, robust_std(z)) if z.size >= 20 else 1.0
    out['error_inflation'] = float(infl); out['n_null_used'] = len(nulls); out['phase_lost'] = lost
    e = e * infl
    ew = e[has]
    e_typ = float(np.exp(np.sum(w[has] * np.log(ew)) / max(np.sum(w[has]), 1e-300))) if has.any() else np.inf
    out['e_typ'] = e_typ
    out['snr_exp'] = float(deff / e_typ) if np.isfinite(e_typ) else 0.0
    out['lbf'] = log_bf(d, e, w, deff) if has.any() else 0.0
    i = int(np.argmax(np.where(has, d / e, -np.inf))) if has.any() else 0
    out['best'] = dict(P=float(Pg[i]), t=float(tg[i]), depth=float(d[i]) if has.any() else float('nan'),
                       err=float(e[i]), n=int(k[i]))
    # depth averaged over the prior (posterior-weighted with free depth would favour noise peaks)
    if has.any():
        ww = w[has] / e[has] ** 2
        out['depth_prior_mean'] = float(np.sum(ww * d[has]) / ww.sum())
        out['depth_prior_err'] = float(1 / math.sqrt(np.sum(w[has] / np.sum(w[has]) / e[has] ** 2)))
    else:
        out['depth_prior_mean'] = out['depth_prior_err'] = float('nan')
    out['depth_ratio'] = out['best']['depth'] / deff if deff > 0 else float('nan')
    # limit on the processed depth, converted to a true (Kepler-scale) depth
    out['depth_limit'] = depth_limit(d, e, w) / att if has.any() else float('nan')
    nl = np.array([log_bf(dn, en * infl, w, deff) for dn, en in nulls])
    out['null_lbf'] = nl.tolist()
    out['null_exceed'] = int(np.sum(nl >= out['lbf']))
    out['fap'] = float((1 + out['null_exceed']) / (1 + len(nl))) if len(nl) else float('nan')
    inj = [0.0 if r is None else (log_bf(r[0], r[1] * infl, w, deff) if (r[2] > 0).any() else 0.0) for r in runs]
    out['inj_lbf'] = inj
    out['inj_rec'] = float(np.mean(np.array(inj) >= LN100)) if inj else float('nan')
    out['label'], out['note'] = verdict(out)
    return out


def _ranges(Ps, m, max_n=200):
    """Contiguous runs of trial periods where m is True, as [lo, hi] pairs (at most max_n, the longest kept)."""
    m = np.asarray(m, bool)
    if not m.any():
        return []
    d = np.diff(np.concatenate([[0], m.astype(int), [0]]))
    a, b = np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1
    if len(a) > max_n:
        keep = np.sort(np.argsort(b - a)[::-1][:max_n]); a, b = a[keep], b[keep]
    return [[round(float(Ps[i]), 3), round(float(Ps[j]), 3)] for i, j in zip(a, b)]


def analyse_single(ser, kser, t1, dur, depth, pmin, pmax, noise, cad, ksig, kdepth=None):
    """Single-transit candidate: per trial period, Kepler exclusion and TESS Bayes factor."""
    nmax_t = max(1.0, (ser.t.max() - t1) / pmin) if ser.t.size else 1.0
    step = dur / 4 / nmax_t
    Ps = np.arange(pmin, pmax, step)
    res = np.zeros(len(Ps), int)   # 0 open, 1 Kepler-excluded, 2 TESS-excluded, 3 TESS-supported
    # Kepler: a period is excluded when Kepler measured another predicted time and found it at least 5 sigma
    # shallower than the event (a measurement, not just coverage, so a real second dip keeps the period open)
    kex = np.zeros(len(Ps), bool)
    cad_k = 29.4244 / 1440
    kd = depth if kdepth is None else kdepth
    for c in range(1, int((kser.t.max() - kser.t.min()) / pmin) + 2):
        for sgn in (1, -1):
            tc = t1 + sgn * c * Ps
            d, k, no, _, _, q = measure(kser, tc, dur)
            with np.errstate(invalid='ignore'):
                e = ksig * np.sqrt(q)
                kex |= (k >= 0.5 * dur / cad_k) & (no >= 10) & np.isfinite(d) & ((kd - d) / e >= 5)
    lbf = np.zeros(len(Ps)); n_cov = np.zeros(len(Ps), int)
    if ser.t.size:
        chunk = 20000
        for j in range(0, len(Ps), chunk):
            d, e, k = stack(ser, Ps[j:j + chunk], np.full(len(Ps[j:j + chunk]), t1), dur, noise, cad)
            with np.errstate(invalid='ignore', divide='ignore'):
                lbf[j:j + chunk] = np.where(k > 0, (2 * d * depth - depth ** 2) / (2 * e ** 2), 0.0)
            n_cov[j:j + chunk] = k
    res[kex] = 1
    res[(~kex) & (lbf <= -LN100)] = 2
    res[(~kex) & (lbf >= LN100)] = 3
    allowed = ~kex
    frac = lambda m: float(m.sum() / max(allowed.sum(), 1))  # noqa: E731
    out = dict(n_trial=int(len(Ps)), frac_kepler_excluded=float(kex.mean()), frac_tess_excluded=frac(res == 2),
               frac_tess_supported=frac(res == 3), frac_tess_covered=frac(allowed & (n_cov > 0)),
               supported_periods=[round(float(p), 3) for p in Ps[res == 3][:50]],
               supported_ranges=_ranges(Ps, res == 3), excluded_ranges=_ranges(Ps, res == 2, max_n=400))
    if out['frac_tess_supported'] > 0:
        out['label'], out['note'] = 'mixed', f"TESS dips at {int((res == 3).sum())} trial periods; look by eye"
    elif out['frac_tess_excluded'] > 0.05:
        out['label'], out['note'] = "can't test", f"TESS rules out {out['frac_tess_excluded']:.0%} of the allowed periods"
    else:
        out['label'], out['note'] = "can't test", (f"TESS covers {out['frac_tess_covered']:.0%} of allowed periods but "
                                                   f"excludes {out['frac_tess_excluded']:.1%}")
    return out, Ps, res, lbf


# ------------------------------------------------------------------ detrending
def running_median(t, f, use, w, step=None):
    """Local trend: on a coarse grid, a quadratic fitted to f[use] within +-w/2 (one 4-sigma clip), evaluated at
    the grid point and interpolated. A quadratic, not a median, so curved variability is followed across
    protected windows instead of leaving a bump there (a median of the window edges is biased by the
    curvature exactly where the transits are)."""
    step = step or max(w / 10, 0.02)
    g = np.arange(t.min(), t.max() + step, step)
    tu, fu = t[use], f[use]
    a = np.searchsorted(tu, g - w / 2); b = np.searchsorted(tu, g + w / 2)
    m = np.full(len(g), np.nan)
    for i, (x, y) in enumerate(zip(a, b)):
        if y - x < 10:
            continue
        dt = (tu[x:y] - g[i]) / w; ff = fu[x:y]
        left, right = np.sum(dt < 0), np.sum(dt > 0)
        deg = 2 if min(left, right) >= 5 else (1 if min(left, right) >= 2 else 0)
        keep = np.ones(len(dt), bool)
        for _ in range(2):
            if keep.sum() < deg + 5:
                break
            c = np.polyfit(dt[keep], ff[keep], deg)
            res = ff - np.polyval(c, dt)
            sd = robust_std(res[keep])
            if not np.isfinite(sd) or sd == 0:
                break
            keep = np.abs(res) < 4 * sd
        m[i] = c[-1] if keep.sum() >= deg + 5 else np.median(ff)
    ok = np.isfinite(m)
    if ok.sum() < 2:
        return np.full_like(f, np.nanmedian(fu) if fu.size else 1.0)
    return np.interp(t, g[ok], m[ok])


def segments(t, gap=0.5):
    cut = np.where(np.diff(t) > gap)[0] + 1
    return list(zip(np.r_[0, cut], np.r_[cut, len(t)]))


def detrend(t, f, mask, dur, regs=None, w=None):
    """Per segment: optional linear regression of f on regressors (unmasked points), then a running local
    quadratic (window w, default max(3 dur, 0.75 d)) ignoring masked points. Returns normalised flux."""
    out = np.full_like(f, np.nan)
    w = max(3 * dur, 0.75) if w is None else w
    for a, b in segments(t):
        tt, ff, mm = t[a:b], f[a:b].copy(), mask[a:b]
        if b - a < 30:
            continue
        use = ~mm if (~mm).sum() > 0.3 * (b - a) else np.ones(b - a, bool)
        if regs is not None:
            X = np.column_stack([np.ones(b - a)] + [r[a:b] for r in regs])
            X[:, 1:] -= X[use, 1:].mean(0)
            sd = X[use, 1:].std(0); sd[sd == 0] = 1; X[:, 1:] /= sd
            try:
                c, *_ = np.linalg.lstsq(X[use], ff[use], rcond=None)
                model = X @ c
                if np.all(model > 0):
                    ff = ff / model * np.median(ff[use])
            except np.linalg.LinAlgError:
                pass
        # the trend window must reach well past a protected window on both sides
        ww = w
        if mm.any() and (~mm).any():
            edges = np.flatnonzero(np.diff(np.r_[0, mm.astype(int), 0]))
            runs = tt[np.minimum(edges[1::2], len(tt) - 1)] - tt[edges[::2]]
            ww = max(w, float(runs.max()) + 2 * max(dur, 0.25))
        out[a:b] = ff / running_median(tt, ff, use, ww)
    return out


def clip_mask(f, max_depth):
    sig = robust_std(f)
    return np.isfinite(f) & (f < 1 + 5 * sig) & (f > 1 - max(8 * sig, 5 * max_depth))


def prf_fraction(x0, y0, pix, sigma=0.7):
    """Fraction of a Gaussian PRF centred (x0, y0) falling in the pixel list pix [(x, y), ...]."""
    from math import erf, sqrt
    def cdf(z):
        return 0.5 * (1 + erf(z / (sigma * sqrt(2))))
    return sum((cdf(x + 0.5 - x0) - cdf(x - 0.5 - x0)) * (cdf(y + 0.5 - y0) - cdf(y - 0.5 - y0)) for x, y in pix)


# ------------------------------------------------------------------ network parts (GitHub runner)
TESSCUT = 'https://mast.stsci.edu/tesscut/api/v0.1'


def _get(url, tries=6):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from vet_events import _get as g
    return g(url, tries)


def tic_info(kic):
    """TIC id, ra, dec, Tmag of the KIC star, and the TIC neighbours within 3 arcmin (ra, dec, Tmag)."""
    from astroquery.mast import Catalogs
    t = Catalogs.query_criteria(catalog='Tic', KIC=int(kic))
    if not len(t):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from tess_single import radec_from_kepler
        ra, dec = radec_from_kepler(kic, 'lc_cache')
        t = Catalogs.query_object(f'{ra} {dec}', radius=3 / 3600, catalog='TIC')
        t.sort('dstArcSec')
    r = t[0]
    ra, dec = float(r['ra']), float(r['dec'])
    nb = Catalogs.query_object(f'{ra} {dec}', radius=3 / 60, catalog='TIC')
    neigh = [(float(x['ra']), float(x['dec']), float(x['Tmag'])) for x in nb
             if str(x['ID']) != str(r['ID']) and np.isfinite(float(x['Tmag'] or np.nan))]
    return str(r['ID']), ra, dec, float(r['Tmag']), neigh


def tess_sectors(ra, dec):
    q = urllib.parse.urlencode(dict(ra=ra, dec=dec, radius='0m'))
    return sorted({int(r['sector']) for r in json.loads(_get(f'{TESSCUT}/sector?{q}'))['results']})


def cutout(ra, dec, sector, size, cache):
    p = os.path.join(cache, f'tc_{ra:.5f}_{dec:.5f}_{sector}_{size}.fits')
    if not os.path.exists(p):
        q = urllib.parse.urlencode(dict(ra=ra, dec=dec, x=size, y=size, sector=sector))
        z = zipfile.ZipFile(io.BytesIO(_get(f'{TESSCUT}/astrocut?{q}')))
        names = [n for n in z.namelist() if n.endswith('.fits')]
        if not names:
            raise IOError(f'no cutout for sector {sector}')
        open(p + '.part', 'wb').write(z.read(names[0])); os.replace(p + '.part', p)
    return p


def ffi_options(path, ra, dec, tmag, neigh):
    """Aperture photometry options from a TESScut cutout: list of (name, t_mjd, flux, regressors, dilution)."""
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(path) as h:
        d = h[1].data
        t, F, q = np.asarray(d['TIME'], float), np.asarray(d['FLUX'], float), np.asarray(d['QUALITY'], int)
        wcs = WCS(h[2].header)
    x0, y0 = (float(v) for v in wcs.world_to_pixel_values(ra, dec))
    ny, nx = F.shape[1:]
    yy, xx = np.indices((ny, nx))
    r = np.hypot(xx - x0, yy - y0)
    med = np.nanmedian(F, axis=0)
    bk = (r > 4) & (med < np.nanpercentile(med, 60))
    bkg = np.nanmedian(F[:, bk], axis=1)
    good = (q == 0) & np.isfinite(t) & np.isfinite(bkg)
    nbp = []
    if neigh:
        nx_, ny_ = wcs.world_to_pixel_values(np.array([n[0] for n in neigh]), np.array([n[1] for n in neigh]))
        nbp = [(float(a), float(b), n[2]) for a, b, n in zip(nx_, ny_, neigh)]
    opts = []
    for rad in (1.0, 1.5, 2.0, 2.5):
        ap = r <= rad
        if ap.sum() < 1:
            continue
        fl = np.nansum(F[:, ap], axis=1) - ap.sum() * bkg
        Fa = F[:, ap] - bkg[:, None]
        tot = np.nansum(Fa, axis=1)
        with np.errstate(invalid='ignore', divide='ignore'):
            cx = np.nansum(Fa * xx[ap], axis=1) / tot; cy = np.nansum(Fa * yy[ap], axis=1) / tot
        pix = list(zip(xx[ap], yy[ap]))
        ft = prf_fraction(x0, y0, pix)
        fo = sum(10 ** (-0.4 * (m - tmag)) * prf_fraction(a, b, pix) for a, b, m in nbp
                 if abs(a - x0) < rad + 3 and abs(b - y0) < rad + 3)
        dil = ft / (ft + fo) if ft + fo > 0 else 1.0
        ok = good & np.isfinite(fl) & (fl > 0) & np.isfinite(cx) & np.isfinite(cy)
        if ok.sum() < 200:
            continue
        opts.append((f'FFI r{rad}', t[ok] + BTJD_TO_MJD, fl[ok] / np.median(fl[ok]), [bkg[ok], cx[ok], cy[ok], cx[ok] ** 2, cy[ok] ** 2],
                     dil))
    return opts


def spoc_options(tic, cache):
    """SPOC (2-min/20-s) and TESS-SPOC PDCSAP curves by sector: {sector: [(name, t, f, None, 1.0), ...]}."""
    import lightkurve as lk
    out = {}
    try:
        sr = lk.search_lightcurve(f'TIC {tic}', mission='TESS')
    except Exception as e:  # noqa: BLE001
        print(f'  lightkurve search failed: {e}', flush=True); return out
    for i in range(len(sr)):
        au = str(sr.table['author'][i])
        if au not in ('SPOC', 'TESS-SPOC'):
            continue
        try:
            lc = sr[i].download(download_dir=cache, quality_bitmask='default', flux_column='pdcsap_flux')
            lc = lc.remove_nans().normalize()
            sec = int(lc.meta.get('SECTOR'))
            t = np.asarray(lc.time.value, float) + BTJD_TO_MJD; f = np.asarray(lc.flux.value, float)
            ex = float(sr.table['exptime'][i])
            if ex < 60:   # 20-s: bin to 2 min to keep arrays small
                k = len(t) // 6 * 6
                t, f = t[:k].reshape(-1, 6).mean(1), f[:k].reshape(-1, 6).mean(1)
            out.setdefault(sec, []).append((f'{au} {int(ex)}s', t, f, None, 1.0))
        except Exception as e:  # noqa: BLE001
            print(f'  skip {au} row {i}: {e}', flush=True)
    return out


def kepler_series(kic, cache, P0, t00, dur):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from vet_events import fetch, load
    t, pdc, sap, q, qt = load(fetch(int(kic), cache))
    ok = (q == 0) & np.isfinite(t) & np.isfinite(pdc)
    t, f, qt = t[ok], pdc[ok], qt[ok]
    mask = np.zeros(len(t), bool)
    if P0 and P0 > 0:
        ph = ((t - t00) / P0 + 0.5) % 1 - 0.5
        mask = np.abs(ph * P0) < 1.0 * dur
    else:
        mask = np.abs(t - t00) < 1.0 * dur
    fn = np.full_like(f, np.nan)
    for qq in np.unique(qt):
        m = qt == qq
        fn[m] = detrend(t[m], f[m] / np.nanmedian(f[m]), mask[m], dur)
    ok = np.isfinite(fn)
    ok &= clip_mask(fn, 0.05) | mask
    return Series(t[ok], 1 - fn[ok])


def windows_mask(t, P, tref, sig_P, sig_t, dur, k=3.5, cov_tp=0.0):
    """Points within (k-sigma timing spread + dur) of any predicted transit. Where the windows would cover
    nearly the whole cycle (phase lost) nothing is protected and processing is phase-blind."""
    if not P:
        return np.zeros(len(t), bool)
    n = np.round((t - tref) / P)
    tc = tref + n * P
    var = sig_t ** 2 + (n * sig_P) ** 2 + 2 * n * cov_tp
    spread = k * np.sqrt(np.maximum(var, 0.0)) + dur
    protect = spread + dur < P / 2
    return protect & (np.abs(t - tc) < spread)


def tess_products(tic, ra, dec, tmag, neigh, cache, log):
    """All usable products per sector, loaded once: {sector: [(name, t, flux, regressors, dilution), ...]}."""
    secs = tess_sectors(ra, dec)
    log(f'  TESS sectors {secs}')
    spoc = spoc_options(tic, cache)
    products = {}
    for s in secs:
        opts = []
        try:
            opts += ffi_options(cutout(ra, dec, s, 13, cache), ra, dec, tmag, neigh)
        except Exception as e:  # noqa: BLE001
            log(f'  S{s} cutout failed: {e}')
        opts += spoc.get(s, [])
        srt = []
        for name, t, f, regs, dil in opts:
            o = np.argsort(t)
            srt.append((name, t[o], f[o], None if regs is None else [r[o] for r in regs], dil))
        products[s] = srt
    return products


def tess_window(dur):
    """Trend window for TESS: long (nothing is protected), so a transit loses only a little depth; injections
    measure how much. Local box baselines (+-0.75 d) take out what the trend leaves."""
    return max(8 * dur, 2.0)


def box_fraction(t, P, tref, dur, exposure):
    """Fraction of each exposure (centred on t) inside a box transit; P None = single event at tref."""
    dt = np.abs(t - tref) if not P else np.abs(((t - tref + P / 2) % P) - P / 2)
    return np.clip((dur / 2 - dt) / exposure + 0.5, 0.0, min(1.0, dur / exposure))


def build_tess(products, mask_fn, dur, depth, rng, log, period=None, event=None, choice=None):
    """Per sector, detrend each product (protecting mask_fn windows) and keep the one with the lowest undiluted
    box noise; with `choice` (sector -> product name) only that product is used, so nulls and injections reuse
    the real run's choice. event=(P, tref) injects a box of `depth` (diluted as the product is) into the raw
    flux first. Returns Series of undiluted residuals, per-sector table, choice."""
    T, R, S, table, chosen = [], [], [], [], {}
    for s, opts in products.items():
        best = None
        for name, t, f, regs, dil in opts:
            if choice is not None and choice.get(s) != name:
                continue
            if event is not None:
                ex = float(np.median(np.diff(t)))
                f = f * (1.0 - depth * dil * box_fraction(t, event[0], event[1], dur, ex))
            m = mask_fn(t)
            fn = detrend(t, f, m, dur, regs, w=tess_window(dur))
            ok = np.isfinite(fn)
            ok &= clip_mask(fn, depth * dil) | m
            if ok.sum() < 200:
                continue
            r = (1 - fn[ok]) / dil
            ser = Series(t[ok], r, np.full(ok.sum(), s))
            nz, cz = sector_noise(ser, dur, m[ok], rng, n=300, period=period)
            sb = nz.get(s, np.nan)
            row = dict(sector=s, product=name, n=int(ok.sum()), cadence_min=round(cz.get(s, np.nan) * 1440, 2),
                       dilution=round(dil, 3), box_noise_ppm=round(sb * 1e6, 1) if np.isfinite(sb) else None)
            if log:
                log(f'  S{s} {name}: box noise {row["box_noise_ppm"]} ppm, dilution {dil:.3f}')
            if np.isfinite(sb) and (best is None or sb < best[0]):
                best = (sb, ser, row)
        if best:
            T.append(best[1].t); R.append(best[1].r); S.append(best[1].sec); table.append(best[2])
            chosen[s] = best[2]['product']
        else:
            table.append(dict(sector=s, product='none'))
    if not T:
        return None, table, chosen
    return Series(np.concatenate(T), np.concatenate(R), np.concatenate(S)), table, chosen


def run_one(c, cache, n_inj, n_null, outdir, log):
    kic = int(c['kic']); kind = (c.get('kind') or 'periodic').strip()
    tag = (c.get('name') or '').strip() or (f"{float(c['period_d']):.3f}d" if kind != 'single' else 'single')
    tag = tag.replace(' ', '_').replace('/', '_')
    P0 = float(c['period_d'] or 0) if kind != 'single' else 0.0
    t00 = float(c['epoch_mjd']); dur = float(c['duration_h']) / 24; dep_in = float(c.get('depth_ppm') or 0) * 1e-6
    rng = np.random.default_rng(kic % 2 ** 32)
    res = dict(kic=kic, name=tag, kind=kind, period_in=P0, epoch_in=t00, duration_h=dur * 24, depth_in_ppm=dep_in * 1e6)
    tic, ra, dec, tmag, neigh = tic_info(kic)
    res.update(tic=tic, ra=ra, dec=dec, tmag=tmag, n_neighbours=len(neigh))
    kser = kepler_series(kic, cache, P0, t00, dur)
    ksig = robust_std(kser.r)
    if kind != 'single':
        post = kepler_posterior(kser, P0, t00, dur, ksig)
        res['kepler'] = {k: v for k, v in post.items() if k != 'grid'}
        depth = post['depth'] if post['snr'] >= 5 else dep_in
        res['depth_used_ppm'] = depth * 1e6
        log(f"  Kepler refit: P {post['P']:.6f} +- {post['sig_P']:.2e}, tref {post['tref']:.4f} +- {post['sig_t']*24:.2f} h, "
            f"depth {post['depth']*1e6:.0f} ppm, SNR {post['snr']:.1f}, chi2r {post['chi2r']:.2f}")
        P, tref, sP, st = post['P'], post['tref'], post['sig_P'], post['sig_t']
    else:
        # single: refine the time and depth of the one event
        dts = np.linspace(-dur, dur, 201)
        s_, n_, _ = kser.box(t00 + dts - dur / 2, t00 + dts + dur / 2)
        j = int(np.argmax(np.where(n_ > 0, s_ / np.sqrt(np.maximum(n_, 1)), -np.inf)))
        t1 = t00 + dts[j]; depth = float(s_[j] / n_[j]) if n_[j] else dep_in
        res['kepler'] = dict(t1=t1, depth=depth, snr=float(depth / (ksig / math.sqrt(max(n_[j], 1)))))
        res['depth_used_ppm'] = depth * 1e6
    period = P if kind != 'single' else None
    products = tess_products(tic, ra, dec, tmag, neigh, cache, log)
    blind = lambda t: np.zeros(len(t), bool)  # noqa: E731  (TESS processing is phase-blind)
    tser, table, choice = build_tess(products, blind, dur, depth, rng, log, period=period)

    def prepare(event=None):
        ts, _, _ = build_tess(products, blind, dur, depth, rng, None, period=period, event=event, choice=choice)
        if ts is None:
            return None, {}, {}
        nz, cz = sector_noise(ts, dur, None, rng, period=period)
        return ts, nz, cz
    res['sectors'] = table
    res['n_sectors_total'] = len(table)
    res['n_sectors_used'] = sum(1 for r in table if r.get('product') not in (None, 'none'))
    if tser is None:
        res.update(label="can't test", note='no usable TESS data')
        return res, None
    noise, cad = sector_noise(tser, dur, None, rng, period=period)
    if kind != 'single':
        tmid_tess = float(np.median(tser.t))
        n_cyc = (tmid_tess - tref) / P
        sig_T = math.sqrt(st ** 2 + (n_cyc * sP) ** 2 + 2 * n_cyc * post['cov_tp'])
        res['timing_sigma_tess_h'] = sig_T * 24
        n_cyc_max = max(abs(tser.t.max() - tref), abs(tser.t.min() - tref)) / P
        prior = gaussian_prior_grid(P, tref, sP, st, post['cov_tp'], n_cyc_max, dur)
        prior.update(P0=P, t0=tref, sig_P=sP, lost=bool(sig_T > P / 4))
        res['ephemeris_lost'] = prior['lost']; res['grid_coarse'] = prior['coarse']; res['grid_shape'] = prior['shape']
        a = analyse_periodic(tser, prior, dur, depth, noise, cad, rng, n_inj, n_null, prepare=prepare)
        res.update({k: v for k, v in a.items()})
        if res['label'] in ('backs', 'rules out') and (post['prior_suspect'] or prior['coarse']):
            res['note'] = (f"would be '{res['label']}' ({res['note']}), but the Kepler ephemeris is not well "
                           "summarised or the TESS grid is under-resolved")
            res['label'] = "can't test"
        plot_periodic(outdir, kic, tag, tser, kser, P, tref, dur, depth, prior, noise, cad, res)
    else:
        pmin = float(c.get('pmin') or 100); pmax = float(c.get('pmax') or 3000)
        # attenuation of a single event by the TESS processing, from injections at random covered times
        atts = []
        for ti in rng.choice(tser.t, size=min(8, tser.t.size), replace=False):
            s2, _, _ = prepare(event=(0.0, float(ti)))
            if s2 is None:
                continue
            d1 = measure(s2, np.array([ti]), dur)[0][0]; d0 = measure(tser, np.array([ti]), dur)[0][0]
            if np.isfinite(d1) and np.isfinite(d0):
                atts.append((d1 - d0) / depth)
        att = float(np.clip(np.median(atts), 0.2, 1.0)) if len(atts) >= 3 else 1.0
        res['attenuation'] = att
        a, Ps, cls, lbf = analyse_single(tser, kser, res['kepler']['t1'], dur, depth * att, pmin, pmax, noise, cad,
                                         ksig, kdepth=depth)
        res.update(a); res['pmin'] = pmin; res['pmax'] = pmax
        plot_single(outdir, kic, tag, tser, res['kepler']['t1'], dur, depth, Ps, cls, lbf)
    return res, tser


# ------------------------------------------------------------------ plots
def plot_periodic(outdir, kic, tag, tser, kser, P, tref, dur, depth, prior, noise, cad, res):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(10, 9))
    for a_, ser, lab in ((ax[0], kser, 'Kepler'), (ax[1], tser, 'TESS (undiluted)')):
        ph = (((ser.t - tref) / P + 0.5) % 1 - 0.5) * P * 24
        m = np.abs(ph) < 4 * dur * 24
        b = np.linspace(-4 * dur * 24, 4 * dur * 24, 49)
        idx = np.digitize(ph[m], b)
        mb = [np.mean(ser.r[m][idx == i]) if np.sum(idx == i) > 3 else np.nan for i in range(1, len(b))]
        eb = [np.std(ser.r[m][idx == i]) / math.sqrt(np.sum(idx == i)) if np.sum(idx == i) > 3 else np.nan for i in range(1, len(b))]
        a_.errorbar(0.5 * (b[1:] + b[:-1]), -np.array(mb) * 1e6, yerr=np.array(eb) * 1e6, fmt='o', ms=3)
        a_.plot([-dur * 12, -dur * 12, dur * 12, dur * 12], [0, -depth * 1e6, -depth * 1e6, 0], 'r-', lw=1)
        a_.axhline(0, color='0.6', lw=0.5)
        a_.set_ylabel(f'{lab} ppm'); a_.set_xlabel('hours from predicted mid-transit (nominal ephemeris)')
    d, e, k, rows = stack(tser, np.array([P]), np.array([tref]), dur, noise, cad, keep=True)
    if rows:
        tt = np.array([r['tc'] for r in rows]); dd = np.array([r['depth'] for r in rows]); ee = np.array([r['err'] for r in rows])
        ax[2].errorbar(tt, dd * 1e6, yerr=ee * 1e6, fmt='o', ms=3)
    ax[2].axhline(depth * 1e6, color='r', lw=1); ax[2].axhline(0, color='0.6', lw=0.5)
    ax[2].set_ylabel('per-transit depth ppm'); ax[2].set_xlabel('MJD')
    ax[0].set_title(f"KIC {kic} {tag}: {res.get('label')} ({res.get('note')})\nTESS timing 1-sigma "
                    f"{res.get('timing_sigma_tess_h', float('nan')):.2f} h; red = Kepler depth", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f'{kic}_{tag}.png'), dpi=80); plt.close(fig)


def plot_single(outdir, kic, tag, tser, t1, dur, depth, Ps, cls, lbf):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(10, 6))
    ax[0].plot(Ps, lbf / math.log(10), ',', color='0.5')
    for v, col in ((1, 'k'), (2, 'r'), (3, 'g')):
        m = cls == v
        ax[0].plot(Ps[m], lbf[m] / math.log(10), ',', color=col)
    ax[0].axhline(2, color='g', lw=0.5); ax[0].axhline(-2, color='r', lw=0.5)
    ax[0].set_ylabel('log10 BF (TESS)'); ax[0].set_xlabel('trial period d (black: excluded by Kepler)')
    ax[1].plot(tser.t, -tser.r * 1e6, ',', color='0.5'); ax[1].set_ylim(-4 * depth * 1e6, 3 * depth * 1e6)
    ax[1].set_xlabel('MJD'); ax[1].set_ylabel('TESS ppm (undiluted)')
    ax[0].set_title(f'KIC {kic} single at MJD {t1:.3f}, {depth*1e6:.0f} ppm, {dur*24:.1f} h', fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f'{kic}_{tag}.png'), dpi=80); plt.close(fig)


SUMMARY = ['kic', 'name', 'kind', 'label', 'note', 'period_in', 'P_kep', 'sig_P', 'timing_sigma_tess_h', 'ephemeris_lost',
           'depth_used_ppm', 'kep_snr', 'kep_depth_chi2r', 'kep_n_timed', 'kep_timing_chi2r', 'tmag', 'n_sectors_total', 'n_sectors_used', 'n_cov', 'snr_exp', 'log10_bf', 'fap',
           'inj_rec', 'tess_depth_ppm', 'tess_depth_err_ppm', 'depth_limit_ppm', 'frac_tess_excluded', 'frac_tess_covered']


def summary_row(r):
    k = r.get('kepler') or {}
    g = lambda x, s=1.0, nd=2: (round(r[x] * s, nd) if isinstance(r.get(x), (int, float)) and np.isfinite(r[x]) else '')  # noqa: E731
    return dict(kic=r['kic'], name=r['name'], kind=r['kind'], label=r.get('label'), note=r.get('note'),
                period_in=r.get('period_in'), P_kep=round(k.get('P', float('nan')), 7) if 'P' in k else '',
                sig_P=f"{k['sig_P']:.2e}" if 'sig_P' in k else '', timing_sigma_tess_h=g('timing_sigma_tess_h'),
                ephemeris_lost=r.get('ephemeris_lost', ''), depth_used_ppm=g('depth_used_ppm', 1, 1),
                kep_snr=round(k.get('snr', float('nan')), 1) if 'snr' in k else '', tmag=g('tmag'),
                kep_depth_chi2r=round(k['chi2r'], 2) if 'chi2r' in k else '',
                kep_n_timed=(k.get('timing') or {}).get('n_timed', ''),
                kep_timing_chi2r=round((k.get('timing') or {}).get('chi2r_timing', float('nan')), 2) if (k.get('timing') or {}).get('chi2r_timing') is not None else '',
                n_sectors_total=r.get('n_sectors_total', ''), n_sectors_used=r.get('n_sectors_used', ''),
                n_cov=r.get('n_cov', ''), snr_exp=g('snr_exp'), log10_bf=g('lbf', 1 / math.log(10)), fap=g('fap', 1, 3),
                inj_rec=g('inj_rec'), tess_depth_ppm=g('depth_prior_mean', 1e6, 1), tess_depth_err_ppm=g('depth_prior_err', 1e6, 1),
                depth_limit_ppm=g('depth_limit', 1e6, 1), frac_tess_excluded=g('frac_tess_excluded', 1, 4),
                frac_tess_covered=g('frac_tess_covered', 1, 4))


def _json(o):
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--in', dest='inp', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--shard', default='0/1'); ap.add_argument('--cache', default='tess_cache')
    ap.add_argument('--inj', type=int, default=20); ap.add_argument("--nulls", type=int, default=99)
    a = ap.parse_args()
    i, n = map(int, a.shard.split('/'))
    rows = [r for k, r in enumerate(csv.DictReader(open(a.inp, newline=''))) if k % n == i]
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.cache, exist_ok=True)
    log = lambda s: print(s, flush=True)  # noqa: E731
    sp = os.path.join(a.out, f'summary_{i}.csv')
    with open(sp, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY, extrasaction='ignore'); w.writeheader()
        for c in rows:
            t1 = time.time()
            log(f"== KIC {c['kic']} {c.get('name') or ''} P={c.get('period_d')} ({c.get('kind')})")
            try:
                r, _ = run_one(c, a.cache, a.inj, a.nulls, a.out, log)
            except Exception as e:  # noqa: BLE001
                import traceback; traceback.print_exc()
                r = dict(kic=int(c['kic']), name=(c.get('name') or c.get('period_d')), kind=c.get('kind'), label='error', note=str(e)[:200])
            r['runtime_s'] = round(time.time() - t1, 1)
            json.dump(r, open(os.path.join(a.out, f"{r['kic']}_{r['name']}.json"), 'w'), indent=1, default=_json)
            w.writerow(summary_row(r)); fh.flush()
            log(f"-> {r.get('label')}: {r.get('note')} ({r['runtime_s']} s)")


if __name__ == '__main__':
    main()
