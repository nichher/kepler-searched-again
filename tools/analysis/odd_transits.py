#!/usr/bin/env python3
"""Odd-transit pilot (stretch goal: planets that don't follow the solar system's tidy pattern).

NASA's search (and ours) folds each light curve on a strictly periodic ephemeris with box-shaped
dips. Three kinds of real transits break that assumption:

  ttv   transits whose times wobble (planets tugging each other); the fold smears them.
  cbp   planets around two stars (circumbinary); transit times and durations change from one
        transit to the next by days and hours, and the eclipses of the two stars dominate the curve.
  comet lopsided dips: a sharp ingress and a slow, tail-like egress (exocomets, disintegrating
        planets).

Shared machinery on a uniform 29.4-minute grid (gaps are NaN):
  load()      PDCSAP long-cadence flux, quality 0 only, per-quarter normalised; --invert flips the
              flux (dips become bumps) for the false-alarm control used throughout this project.
  detrend()   running median (window W days) per continuous segment, masked cadences excluded.
  ses()       single-event statistic of a template (box or comet) at every cadence: depth estimate
              divided by the local robust scatter of that depth estimate (+-3 d), so red noise at the
              template's own time scale is in the denominator.
  qats()      quasi-periodic search (after Carter & Agol 2013, QATS): the best chain of events whose
              consecutive spacings lie in [P - dP, P + dP], found by dynamic programming; a strictly
              periodic fold is the special case dP = 0. Chains may run through data gaps (those slots
              add nothing). Statistic: sum of SES on the chain / sqrt(number of chain events with data).
  fold_mes()  the ordinary strictly periodic fold (best epoch, fine period search near a given P),
              as the baseline the odd searches are compared with.

This is a pilot tool: everything here is measured against known systems and flipped/control stars
before any claim. Subcommands write JSON lines; see tools/analysis/odd_pilot.py for the scoring.
"""
import glob, json, math, os, sys
import numpy as np
from scipy.ndimage import maximum_filter1d

CAD = 29.4243814 / 1440.0


def load(kic, cache, invert=False):
    from astropy.io import fits
    d = os.path.join(cache, f'{kic:09d}')
    T, F = [], []
    for p in sorted(glob.glob(os.path.join(d, f'kplr{kic:09d}-*_llc.fits'))):
        with fits.open(p) as h:
            t = np.asarray(h[1].data['TIME'], float)
            f = np.asarray(h[1].data['PDCSAP_FLUX'], float)
            q = np.asarray(h[1].data['SAP_QUALITY'], int)
        ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
        if ok.sum() < 100:
            continue
        f = f[ok] / np.nanmedian(f[ok])
        T.append(t[ok]); F.append(f)
    if not T:
        raise IOError(f'no light curve for {kic}')
    t = np.concatenate(T); f = np.concatenate(F)
    o = np.argsort(t); t, f = t[o], f[o]
    if invert:
        f = 2.0 - f
    return t, f


def to_grid(t, f):
    t0 = t[0]
    i = np.round((t - t0) / CAD).astype(int)
    n = i[-1] + 1
    g = np.full(n, np.nan)
    g[i] = f
    return t0 + np.arange(n) * CAD, g


def detrend(tg, fg, window=2.0, mask=None, node=0.25, clip_sign=1):
    """Running median per continuous segment (gaps > 1 d split segments). mask: True = exclude from
    the trend (e.g. eclipses), those cadences are set NaN in the output.
    clip_sign: +1 clips cadences more than 5 sigma ABOVE the trend (flares, cosmic rays in a real light curve);
    -1 clips those more than 5 sigma BELOW it, which is the same cut mirrored for a flipped (f -> 2 - f) light
    curve, so that a flipped control is processed exactly as the mirror image of the real one."""
    f = fg.copy()
    if mask is not None:
        f[mask] = np.nan
    out = np.full_like(f, np.nan)
    good = np.isfinite(f)
    idx = np.flatnonzero(good)
    if idx.size == 0:
        return out
    br = np.flatnonzero(np.diff(tg[idx]) > 1.0)
    for seg in np.split(idx, br + 1):
        ts, fs = tg[seg], f[seg]
        if ts[-1] - ts[0] < 0.5:
            continue
        nodes = np.arange(ts[0], ts[-1] + node, node)
        med = np.full(nodes.size, np.nan)
        lo = np.searchsorted(ts, nodes - window / 2); hi = np.searchsorted(ts, nodes + window / 2)
        for k in range(nodes.size):
            if hi[k] - lo[k] >= 10:
                med[k] = np.median(fs[lo[k]:hi[k]])
        ok = np.isfinite(med)
        if ok.sum() < 2:
            continue
        trend = np.interp(ts, nodes[ok], med[ok])
        out[seg] = fs / trend - 1.0
    # clip outliers above the trend (flares, cosmic rays) only; dips are the signal. For a flipped light curve
    # the flares lie below the trend, so the mirrored cut (clip_sign=-1) is applied instead.
    r = out[np.isfinite(out)]
    if r.size:
        s = 1.4826 * np.median(np.abs(r - np.median(r)))
        out[clip_sign * out > 5 * s] = np.nan
    return out


def comet_kernel(tau_d, nmax=None):
    """Sharp ingress, exponential egress (Rappaport-style exocomet / dust-tail profile), unit peak,
    truncated at 4 tau. Returned left-to-right in time."""
    n = int(math.ceil(4 * tau_d / CAD)) + 1
    k = np.exp(-np.arange(n) * CAD / tau_d)
    return k


def ses(r, kernel, block=1.0, halfwin=3.0, minfrac=0.75):
    """Matched-filter depth estimate of a unit-depth template `kernel` (positive = dip) centred
    on each cadence of residual series r (NaN = no data), divided by the local robust scatter of
    that depth series. Returns (ses, depth)."""
    k = np.asarray(kernel, float)
    n = k.size
    x = np.where(np.isfinite(r), -r, 0.0)
    v = np.isfinite(r).astype(float)
    num = np.convolve(x, k[::-1], mode='full')[: x.size + n - 1]
    den = np.convolve(v, (k * k)[::-1], mode='full')[: x.size + n - 1]
    cov = np.convolve(v, k[::-1] * 0 + 1, mode='full')[: x.size + n - 1]
    # template starting at cadence j: entries j..j+n-1 -> full-conv index j+n-1; centre at j + n//2
    j = np.arange(x.size) - n // 2
    jj = j + n - 1
    okj = (j >= 0) & (jj < num.size)
    dep = np.full(x.size, np.nan)
    good = np.zeros(x.size, bool)
    good[okj] = (cov[jj[okj]] >= minfrac * n) & (den[jj[okj]] > 0)
    dep[good] = num[jj[good]] / den[jj[good]]
    # local robust scatter of the depth series
    nb = int(round(block / CAD)); hw = int(round(halfwin / block))
    # the scatter needs several kernel lengths of depth samples: widen the window for long kernels (a template
    # longer than ~2.3 d, e.g. a comet tail with tau >= 0.5 d, would otherwise never get a scatter estimate)
    hw = max(hw, int(math.ceil((3 * n / nb - 1) / 2)))
    nblk = int(math.ceil(x.size / nb))
    sig = np.full(nblk, np.nan)
    for b in range(nblk):
        lo = max(0, (b - hw) * nb); hi = min(x.size, (b + hw + 1) * nb)
        d = dep[lo:hi]; d = d[np.isfinite(d)]
        if d.size >= 3 * n and d.size >= 20:
            sig[b] = 1.4826 * np.median(np.abs(d - np.median(d)))
    okb = np.isfinite(sig) & (sig > 0)
    if okb.sum() == 0:
        return np.full(x.size, np.nan), dep
    sig = np.interp(np.arange(nblk), np.flatnonzero(okb), sig[okb])
    s = dep / np.repeat(sig, nb)[: x.size]
    return s, dep


def trailing_max(a, w):
    """m[i] = max(a[max(0, i-w+1) : i+1])."""
    if w <= 1:
        return a.copy()
    pad = np.concatenate([np.full(w - 1, -np.inf), a])
    m = maximum_filter1d(pad, size=w, origin=(w - 1) // 2 if w % 2 else w // 2 - 1 + 0, mode='nearest')
    # maximum_filter1d with origin o centres the window at i+o; we want window [i-w+1, i]
    return m[w - 1:]


def _trailing_max_checked(a, w):
    m = trailing_max(a, w)
    return m


def qats(s, lmin, lmax, return_chain=False):
    """Best chain sum: S[j] = s[j] + max(S[k], k in [j-lmax, j-lmin]); chains start in [0, lmax)
    and end in [N-lmax, N). s must have NaN replaced by 0 (gaps). Returns (best_sum, end, S)."""
    N = s.size
    S = s.copy()
    w = lmax - lmin + 1
    b = lmin
    while b < N:
        e = min(b + lmin, N)
        lo = max(0, b - lmax)
        seg = S[lo:b]
        tm = trailing_max(seg, w)
        # for j in [b, e): window end = j - lmin -> index (j - lmin - lo) in seg
        ends = np.arange(b, e) - lmin - lo
        prev = tm[ends]
        js = np.arange(b, e)
        start_ok = js < lmax
        prev = np.where(start_ok, np.maximum(prev, 0.0), prev)
        S[b:e] = s[b:e] + prev
        b = e
    tail = S[max(0, N - lmax):]
    end = max(0, N - lmax) + int(np.argmax(tail))
    return float(S[end]), end, S


def backtrack(S, s, end, lmin, lmax):
    chain = [end]
    j = end
    while j >= lmax or (j >= lmin and S[j] - s[j] > 1e-12):
        lo = max(0, j - lmax); hi = j - lmin + 1
        if hi <= lo:
            break
        k = lo + int(np.argmax(S[lo:hi]))
        if j < lmax and S[k] <= 0:
            break
        chain.append(k); j = k
    return chain[::-1]


def qats_spectrum(s, valid, pmin, pmax, frac, dur_d):
    """Quasi-periodic search over mean spacing P: windows [P-dP, P+dP], dP = max(frac*P, dur),
    P stepping by dP. Returns list of (P, mes, n_valid, chain)."""
    s0 = np.where(np.isfinite(s), s, 0.0)
    out = []
    P = pmin
    span = s.size * CAD
    while P <= pmax and span / P >= 2.0:
        dP = max(frac * P, dur_d)
        lmin = max(1, int(math.floor((P - dP) / CAD))); lmax = int(math.ceil((P + dP) / CAD))
        best, end, S = qats(s0, lmin, lmax)
        ch = backtrack(S, s0, end, lmin, lmax)
        nv = int(sum(valid[c] for c in ch))
        if nv >= 2:
            mes = float(sum(s0[c] for c in ch)) / math.sqrt(nv)
            out.append((P, mes, nv, ch))
        P += dP
    return out


def fold_mes(s, valid, period, rel=0.003, t_span=None, dur_d=0.1):
    """Strictly periodic fold: best (MES, period, epoch index) for periods within period*(1 +- rel),
    period step small enough that the phase drifts < dur/2 over the data."""
    s0 = np.where(np.isfinite(s), s, 0.0)
    v = valid.astype(float)
    N = s.size
    T = N * CAD
    step = max(period * dur_d / (2 * T), 1e-6)
    best = (-np.inf, period, 0)
    i = np.arange(N)
    for P in np.arange(period * (1 - rel), period * (1 + rel) + step, step):
        nb = int(math.ceil(P / CAD))
        ph = np.floor(((i * CAD) % P) / CAD).astype(int)
        ph[ph >= nb] = nb - 1
        num = np.bincount(ph, weights=s0, minlength=nb)
        cnt = np.bincount(ph, weights=v, minlength=nb)
        with np.errstate(invalid='ignore', divide='ignore'):
            mes = np.where(cnt >= 2, num / np.sqrt(np.maximum(cnt, 1)), -np.inf)
        k = int(np.argmax(mes))
        if mes[k] > best[0]:
            best = (float(mes[k]), float(P), k)
    return best


def fold_spectrum(s, valid, pmin, pmax, dstep, tol_cad=0):
    """Fold MES over periods pmin..pmax with phase drift <= dstep/2 over the data. tol_cad > 0 first
    replaces each SES by its max over +-tol_cad cadences: a 'TTV-tolerant fold' that lets every
    transit sit anywhere within +-tol of a linear ephemeris (noise floor rises accordingly; the
    spectrum is normalised per star by zspec). Returns (P array, MES array)."""
    s0 = np.where(np.isfinite(s), s, -np.inf if tol_cad else 0.0)
    if tol_cad:
        s0 = maximum_filter1d(s0, size=2 * tol_cad + 1, mode='constant', cval=-np.inf)
        s0 = np.where(np.isfinite(s0), s0, 0.0)
        v = (maximum_filter1d(valid.astype(np.int8), size=2 * tol_cad + 1) > 0).astype(float)
    else:
        v = valid.astype(float)
    N = s0.size; T = N * CAD
    i = np.arange(N) * CAD
    Ps, Ms = [], []
    P = pmin
    while P <= pmax:
        nb = int(math.ceil(P / CAD))
        ph = np.minimum((np.mod(i, P) / CAD).astype(np.int64), nb - 1)
        num = np.bincount(ph, weights=s0, minlength=nb)
        cnt = np.bincount(ph, weights=v, minlength=nb)
        mes = np.where(cnt >= 2, num / np.sqrt(np.maximum(cnt, 1)), -np.inf)
        Ps.append(P); Ms.append(float(mes.max()))
        P += max(P * dstep / (2 * T), 1e-5)
    return np.array(Ps), np.array(Ms)
