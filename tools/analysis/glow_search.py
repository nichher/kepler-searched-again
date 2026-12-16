#!/usr/bin/env python3
"""Glow search: non-transiting companions seen by their own light (BEER: Beaming, Ellipsoidal, Reflection)
in Kepler long-cadence PDCSAP light curves. Plan and thresholds: docs/glow_search_plan.md.

Per star:
  1. Load every quarter (quality == 0, finite PDCSAP), normalise each quarter by its median (relative flux).
  2. Mask known transits and their phase-0.5 occultations (--known CSV: kic, period_d, epoch_mjd, duration_h)
     over +-(0.75 duration + 1 cadence).
  3. Detrend each segment (quarter, split at gaps > 1 d) with a Legendre polynomial of degree
     floor(length / --trend-scale), default 15 d: a 90-d quarter gets degree 6. Sinusoid amplitude kept on
     Kepler-like sampling: > 99 % for P <= 5 d, 97 % at 10 d, 93 % at 15 d (unit test checks 10 d). 5-sigma clip, refit once. Per-quarter robust noise gives the weights.
  4. Periodogram: two-harmonic (P and P/2) least squares on a frequency grid 1/pmax..1/pmin (oversampling 5 over
     the baseline: ~14,000 grid frequencies, ~2,800 independent for 0.5-10 d and 1,470 d), astropy LombScargle
     nterms=2 'fastchi2'. dchi2 = chi2(constant) - chi2(model); z = dchi2 scaled so that its running median over
     +-0.05 c/d equals the chi2_4 median (3.357): red noise is absorbed locally, white noise gives z ~ chi2 with 4
     degrees of freedom. The 4 x top + 4 highest maxima (the grid's two ends included, each at least 2/T from a
     higher one) are re-scored with the red-noise factor of the residual periodogram (fit at the peak subtracted,
     2-h bins, +-0.05 c/d), so a strong signal's own sidelobes do not inflate its noise; half and a third of each
     peak's frequency and the frequencies of known ephemerides are scored too. Peaks related to a stronger one (a
     frequency ratio n/d, n <= 6, d <= 3, or within 0.05 c/d) are merged into the member with the largest dchi2
     unless they keep z >= zmin, or half their dchi2, after that member's harmonics 1-3 are subtracted
     (`survives`): harmonics, transit-mask aliases and window sidelobes go, independent signals at simple ratios
     (and unrelated noise peaks nearby) stay.
  5. The --top highest separated z peaks are refit with harmonics 1, 2, 3 jointly with the detrending polynomials
     (`joint_fit`: amplitudes and covariance include what the trend absorbs) and the subharmonic (P/2 frequency,
     3/2 frequency); errors scaled by the local red-noise factor sqrt(median dchi2 / 3.357). Least squares check
     their conditioning (`solve_ls`: SVD when poorly conditioned, NaN when degenerate).
  6. BEER decomposition, blind (phase zero from the ellipsoidal minimum, the half-period ambiguity resolved by a
     positive reflection), and in the transit convention when a known ephemeris sits at the period:
        flux = -A_refl cos(phi) + A_beam sin(phi) - A_ellip cos(2 phi),  phi = 2 pi (t - T0) / P.
     Errors by propagation of the full covariance of both harmonics, including the blind phase zero's own
     uncertainty (it moves reflection into beaming) and the Lambert-corrected ellipsoidal amplitude (`beer_errors`).
  7. Discriminators (each failure named in `fails`):
        weak           z < --zmin (30), or, with --fap-table from null light curves (glow_fap.py), a per-star
                       false-alarm probability above --fap-max. z >= 30 is NOT a calibrated false-alarm level: white
                       chi2_4 noise alone gives P(z >= 30) = 4.9e-6 per independent frequency, ~1.4 % per star over
                       ~2,800 of them, and red noise more; only nulls calibrate it.
        incoherent     per-quarter complex amplitude of the dominant harmonic inconsistent with one constant:
                       reduced chi2 > 3 and not (amplitude CV <= 0.3 and phase circular std <= 30 deg); the same for
                       the other harmonic when it is significant (>= 5 sigma over the mission)
        half-mission   first vs second half of the mission: dominant (or significant other) harmonic's complex
                       amplitude differs by > 5 sigma and by > 30 % of the amplitude
        harmonic3      third harmonic > 0.35 of the larger of the first two (spots: sawtooth-like shapes)
        subharmonic    power at half the frequency > 0.35 (the true period is 2P: rotation or an EB)
        one-harmonic   the first (P) or second (P/2) harmonic below 3 sigma: a single sinusoid, which any coherent
                       pulsation or rotation also gives (a sinusoid at Ps shows up as an "ellipsoidal-only" signal
                       at 2 Ps); BEER needs both, with the phases checked by beaming-sign
        beaming-sign   blind beaming < -3 sigma (wrong side of the orbit for the ellipsoidal/reflection phases)
        mass           ellipsoidal or beaming mass >= 80 MJ (a star, not a planet or brown dwarf), or both
                       significant (> 3 sigma) and off by more than a factor 10 from each other (ellipsoidal
                       corrected for the Lambertian reflection's second harmonic)
        reflection     reflection amplitude above geometric albedo 1 for a 2 RJ planet at that period
        rotation       P, P/2 or 2P within 5 % of a rotation period: the catalogue's (--prot-csv, e.g. McQuillan,
                       Mazeh & Aigrain 2014 or Santos et al. 2019/2021), or this code's stand-in, the strongest
                       0.25-25 d Lomb-Scargle period of the detrended flux after the fitted P harmonics are subtracted, when
                       its amplitude is at least half the fitted one (a spot signal that evolves leaves power beside
                       P; a coherent one does not)
     pass = no failure. A pass is a candidate for vetting (glow_vet.py: CROWDSAP, SAP vs PDC, centroids, a
     pre-subtraction spot check) and then RVs, never a planet: a stable coherent spot and a diluted background
     binary pass every test here. Column `companion`: min-mass<13MJ / min-mass13-80MJ / min-mass>=80MJ from the
     ellipsoidal M sin^2 i when it is > 3 sigma: a minimum mass (inclination; a blend's dilution lowers it further).

Usage: glow_search.py --list KICS.txt --cache DIR --out candidates.csv [--known data/known/dr25_koi_ephem.csv]
                      [--prot-csv kic,prot.csv] [--workers 4] [--pmin 0.5 --pmax 10] [--top 3]
                      [--fap-table fap_table.csv --fap-max 1e-3]
"""
import argparse, csv, math, os, sys
import numpy as np

CAD = 29.4243814 / 1440                 # long cadence (d)
BKJD_TO_MJD = 2454833.0 - 2400000.5
CHI2_4_MED = 3.356694                   # median of chi2 with 4 degrees of freedom
MJ_MSUN = 9.5458e-4
RJ_KM, RSUN_KM, AU_KM = 71492.0, 695700.0, 1.495979e8
DEFAULTS = dict(zmin=30.0, coh_chi2r=3.0, coh_cv=0.3, coh_phase_deg=30.0, half_sig=5.0, half_frac=0.3,
                h3=0.35, sub=0.35, beam_sig=3.0, mass_max_mj=80.0, mass_ratio=10.0, rot_tol=0.05,
                coh_o_sig=5.0, fap_max=1e-3)
FIELDS = ['kic', 'rank', 'period_d', 'z', 'dchi2', 'red', 'n_pts', 'baseline_d',
          'a1', 'b1', 'a2', 'b2', 'amp1_ppm', 'amp2_ppm', 'amp3_ppm', 'amp_sub_ppm', 'e_amp1', 'e_amp2',
          'h3_ratio', 'sub_ratio',
          'A_refl_ppm', 'A_beam_ppm', 'A_ellip_ppm', 'A_ellip_lambert_ppm', 'e_refl', 'e_beam', 'e_ellip',
          'e_ellip_lambert', 'phi0_bkjd',
          'eph_A_refl', 'eph_A_beam', 'eph_A_ellip', 'eph_cos2', 'eph_name',
          'm_beam_mj', 'm_ellip_mj', 'companion', 'refl_max_ppm', 'mstar', 'rstar', 'teff', 'logg', 'kepmag',
          'n_q', 'coh_chi2r', 'coh_cv', 'coh_phase_deg', 'half_sig', 'half_frac',
          'coh_sig_o', 'coh_chi2r_o', 'coh_cv_o', 'coh_phase_deg_o', 'half_sig_o', 'half_frac_o', 'fap', 'fap_any',
          'prot_ls', 'rot_amp_ppm', 'prot_cat', 'rot_match', 'fails', 'pass']


# ----------------------------------------------------------------------------------------------- loading
def load_lc(files):
    """Quality-0 finite PDCSAP of every quarter, normalised per quarter: dict t (BKJD), y (relative flux),
    q (quarter) and the KIC stellar header values."""
    from astropy.io import fits
    T, Y, Q = [], [], []
    hdr = {}
    for fn in sorted(files):
        with fits.open(fn) as h:
            d = h[1].data
            qn = int(h[0].header.get('QUARTER', -1))
            for k in ('TEFF', 'LOGG', 'RADIUS', 'KEPMAG'):
                v = h[0].header.get(k)
                if isinstance(v, (int, float)) and k not in hdr:
                    hdr[k] = float(v)
            t = np.asarray(d['TIME'], float); f = np.asarray(d['PDCSAP_FLUX'], float)
            qual = np.asarray(d['SAP_QUALITY'], int)
        ok = np.isfinite(t) & np.isfinite(f) & (qual == 0)
        if ok.sum() < 100:
            continue
        m = np.median(f[ok])
        T.append(t[ok]); Y.append(f[ok] / m - 1.0); Q.append(np.full(ok.sum(), qn))
    if not T:
        return None
    t, y, q = np.concatenate(T), np.concatenate(Y), np.concatenate(Q)
    o = np.argsort(t, kind='stable')
    return dict(t=t[o], y=y[o], q=q[o], hdr=hdr)


def star_mass_radius(hdr):
    """KIC logg and radius -> mass (Msun): M = g R^2 / g_sun. NaN when missing."""
    lg, r = hdr.get('LOGG', np.nan), hdr.get('RADIUS', np.nan)
    if not (np.isfinite(lg) and np.isfinite(r) and r > 0):
        return np.nan, np.nan
    return 10 ** (lg - 4.438) * r * r, r


def known_mask(t, ephems, extra_cad=1.0):
    """True where a cadence is inside a known transit or its phase-0.5 occultation."""
    m = np.zeros(t.size, bool)
    for P, ep_bkjd, dur_h in ephems:
        if not (P > 0 and np.isfinite(ep_bkjd)):
            continue
        hw = 0.75 * (dur_h if np.isfinite(dur_h) and dur_h > 0 else 6.0) / 24 + extra_cad * CAD
        for off in (0.0, 0.5):
            ph = ((t - ep_bkjd) / P - off + 0.5) % 1.0 - 0.5
            m |= np.abs(ph) * P < hw
    return m


def segments(t, q, gap=1.0):
    """Segment id: a new segment at every quarter change and every gap > `gap` days."""
    brk = np.r_[True, (np.diff(t) > gap) | (np.diff(q) != 0)]
    return np.cumsum(brk) - 1


def detrend(t, y, seg, scale=15.0, max_deg=12, clip=5.0):
    """Subtract a Legendre polynomial of degree floor(L/scale) per segment (fit, clip, refit).
    Returns residual and a keep mask (clipped points False)."""
    res = np.empty_like(y); keep = np.ones(y.size, bool)
    for s in np.unique(seg):
        i = np.flatnonzero(seg == s)
        L = t[i[-1]] - t[i[0]]
        deg = int(min(max_deg, max(0, math.floor(L / scale))))
        if i.size <= deg + 3:
            res[i] = y[i] - np.median(y[i]); continue
        x = 2 * (t[i] - t[i[0]]) / max(L, 1e-9) - 1
        V = np.polynomial.legendre.legvander(x, deg)
        k = np.ones(i.size, bool)
        for _ in range(2):
            c, *_ = np.linalg.lstsq(V[k], y[i][k], rcond=None)
            r = y[i] - V @ c
            s_ = 1.4826 * np.median(np.abs(r[k] - np.median(r[k])))
            k = np.abs(r) < clip * s_ if s_ > 0 else np.ones(i.size, bool)
        res[i] = r; keep[i] = k
    return res, keep


def quarter_noise(y, q):
    """Robust per-quarter standard deviation, per point."""
    dy = np.empty_like(y)
    for qq in np.unique(q):
        i = q == qq
        dy[i] = 1.4826 * np.median(np.abs(y[i] - np.median(y[i])))
    return np.where(dy > 0, dy, np.nanmedian(dy[dy > 0]) if np.any(dy > 0) else 1.0)


# ----------------------------------------------------------------------------------------------- periodogram
def periodogram(t, y, dy, pmin=0.5, pmax=10.0, oversample=5, win=0.05):
    from astropy.timeseries import LombScargle
    T = t.max() - t.min()
    df = 1.0 / (oversample * T)
    f = np.arange(1.0 / pmax, 1.0 / pmin + df, df)
    ls = LombScargle(t, y, dy, nterms=2, normalization='psd')
    dchi2 = 2.0 * ls.power(f, method='fastchi2')
    w = max(3, int(round(win / df)))
    med = running_median(dchi2, w)
    red = np.maximum(med / CHI2_4_MED, 1.0)
    return f, dchi2, dchi2 / red, red


def running_median(x, half):
    """Median over +-half samples (decimated for speed, then interpolated)."""
    n = x.size
    step = max(1, half // 8)
    idx = np.arange(0, n, step)
    m = np.array([np.median(x[max(0, i - half): i + half + 1]) for i in idx])
    return np.interp(np.arange(n), idx, m)


HARM_RATIOS = sorted({n / d for n in range(1, 7) for d in range(1, 4)})


def local_maxima(f, z, k=10, sep=0):
    """Indices of the k highest local maxima of z, the two ends of the grid included (a peak at pmin or pmax, or
    a z that keeps rising into an end, is a maximum there too), each at least `sep` grid steps from every
    higher one kept (so the k slots are not spent on one peak's own wiggles and first sidelobes)."""
    n = z.size
    if n < 2:
        return list(range(n))
    i = np.flatnonzero((z[1:-1] >= z[:-2]) & (z[1:-1] >= z[2:])) + 1
    ends = [j for j, nb in ((0, 1), (n - 1, n - 2)) if z[j] >= z[nb]]
    i = np.r_[np.array(ends, int), i]
    out = []
    for j in i[np.argsort(z[i], kind='stable')[::-1]]:
        if all(abs(int(j) - o) > sep for o in out):
            out.append(int(j))
            if len(out) == k:
                break
    return out


def same_family(fa, fb, tol=0.002, abs_tol=0.0):
    """fa is a simple ratio n/d (n <= 6, d <= 3) of fb: possibly a harmonic of the same signal, or an alias of it
    through the window of a periodic transit/occultation mask (which repeats at P/2). Only a pre-selection: whether
    the weaker member really is the same signal is decided by `survives` (its power after the stronger member's
    fit is subtracted)."""
    return any(abs(fa - r * fb) < max(tol * fa, abs_tol) for r in HARM_RATIOS)


def harmonic_model(t, c, P, nh):
    """sum_{h=1..nh} a_h cos(h w t) + b_h sin(h w t) from coefficients [c0, a1, b1, ...] (c0 not added)."""
    w = 2 * np.pi / P
    return sum(c[1 + 2 * j] * np.cos((j + 1) * w * t) + c[2 + 2 * j] * np.sin((j + 1) * w * t) for j in range(nh))


def survives(t, y, dy, f_rep, f_m, red_m, zmin, dc_m=np.inf, keep_frac=0.5):
    """True when a family member at f_m keeps z >= zmin, or at least keep_frac of its own dchi2 dc_m, after the
    representative's harmonics 1-3 (fitted at f_rep) are subtracted: an independent signal at a simple frequency
    ratio (2:1, 3:2, 4:3 ...) or an unrelated noise peak nearby survives, a harmonic, subharmonic, sidelobe or mask
    alias of the representative does not (subtracting the signal at the sampled times also removes every alias of
    it through the sampling window)."""
    c, _, _ = harmonic_fit(t, y, dy, 1.0 / f_rep, (1, 2, 3))
    if not np.all(np.isfinite(c)):
        return False
    res = y - harmonic_model(t, c, 1.0 / f_rep, 3)
    dc = harmonic_fit(t, res, dy, 1.0 / f_m, (1, 2))[2]
    return bool(np.isfinite(dc) and (dc / red_m >= zmin or dc >= keep_frac * dc_m))


def segment_degrees(t, seg, scale=15.0, max_deg=12):
    """Legendre degree per segment as in `detrend` (floor(length / scale), capped; 0 for very short ones)."""
    out = {}
    for s in np.unique(seg):
        i = np.flatnonzero(seg == s)
        L = t[i[-1]] - t[i[0]]
        deg = int(min(max_deg, max(0, math.floor(L / scale))))
        out[s] = deg if i.size > deg + 3 else 0
    return out


def joint_fit(t, y, dy, seg, P, harms=(1, 2, 3), scale=15.0, max_deg=12):
    """Harmonics fitted jointly with the per-segment Legendre trends (the detrending), on the un-detrended relative
    flux y, so that the harmonic coefficients and their covariance include what the trend polynomials absorb.
    Frisch-Waugh-Lovell: within each segment the weighted harmonic columns and data are projected off the
    segment's weighted Legendre basis (QR), then the harmonics are solved alone; coefficients and covariance are
    those of the full joint least squares. Returns [0, a_h1, b_h1, ...], covariance (row/column 0 zero), dchi2 of
    the harmonics over trends alone."""
    w = 2 * np.pi / P
    cols = []
    for h in harms:
        cols += [np.cos(h * w * t), np.sin(h * w * t)]
    X = np.vstack(cols).T / dy[:, None]
    b = y / dy
    for s, deg in segment_degrees(t, seg, scale, max_deg).items():
        i = np.flatnonzero(seg == s)
        L = t[i[-1]] - t[i[0]]
        x = 2 * (t[i] - t[i[0]]) / max(L, 1e-9) - 1
        V = np.polynomial.legendre.legvander(x, deg) / dy[i, None]
        Q, _ = np.linalg.qr(V)
        X[i] -= Q @ (Q.T @ X[i])
        b[i] -= Q @ (Q.T @ b[i])
    c, cov = solve_ls(X, b)
    dc = float(np.sum(b ** 2) - np.sum((b - X @ c) ** 2))
    n = X.shape[1] + 1
    C = np.zeros((n, n)); C[1:, 1:] = cov
    return np.r_[0.0, c], C, dc


def bin_lc(t, y, dy, width=2.0 / 24):
    """Inverse-variance weighted bins of `width` days (empty bins dropped)."""
    k = np.floor((t - t.min()) / width).astype(int)
    w = 1.0 / dy ** 2
    sw = np.bincount(k, w); ok = sw > 0
    tb = np.bincount(k, w * t)[ok] / sw[ok]; yb = np.bincount(k, w * y)[ok] / sw[ok]
    return tb, yb, 1.0 / np.sqrt(sw[ok])


def residual_red(t, y, dy, f0, win=0.05, nprobe=48):
    """Red-noise factor at f0 and the peak's z: dchi2 at f0 divided by red = max(1, median dchi2 / 3.357) of the
    residual (the two-harmonic fit at f0 subtracted, then binned to 2 h) at nprobe frequencies within +-win c/d,
    outside +-3/T of f0. Using the residual keeps a strong signal's own window sidelobes out of its noise."""
    c, _, dc = harmonic_fit(t, y, dy, 1.0 / f0, (1, 2))
    w = 2 * np.pi * f0
    res = y - (c[1] * np.cos(w * t) + c[2] * np.sin(w * t) + c[3] * np.cos(2 * w * t) + c[4] * np.sin(2 * w * t))
    tb, yb, db = bin_lc(t, res, dy)
    T = t.max() - t.min()
    lo, hi = max(f0 - win, 1.0 / T), f0 + win
    fl = np.linspace(lo, hi, nprobe)
    fl = fl[np.abs(fl - f0) > 3.0 / T]
    p = np.array([harmonic_fit(tb, yb, db, 1.0 / fr, (1, 2))[2] for fr in fl])
    red = max(1.0, float(np.nanmedian(p)) / CHI2_4_MED) if np.any(np.isfinite(p)) else np.nan
    return red, dc / red, dc


def refine_frequency(t, y, dy, f0, df, flo=-np.inf, fhi=np.inf, n=11):
    """Dense local grid (+-df, n points, kept inside [flo, fhi]) of the 2-harmonic dchi2 around f0."""
    fs = np.clip(np.linspace(f0 - df, f0 + df, n), max(flo, 1e-6), fhi)
    d = np.array([np.nan_to_num(harmonic_fit(t, y, dy, 1.0 / fr, (1, 2))[2], nan=-np.inf) for fr in fs])
    j = int(np.argmax(d))
    best = fs[j]
    # parabola through the best grid point and its neighbours: a strong signal's frequency is known far better
    # than the grid step (and must be, for its harmonics to be subtracted cleanly, see `survives`)
    if 0 < j < n - 1 and np.all(np.isfinite(d[j - 1:j + 2])):
        h = fs[1] - fs[0]
        den = d[j - 1] - 2 * d[j] + d[j + 1]
        if den < 0:
            best = float(np.clip(fs[j] + 0.5 * h * (d[j - 1] - d[j + 1]) / den, fs[j] - h, fs[j] + h))
    return best


# ----------------------------------------------------------------------------------------------- fits
COND_FAST, COND_MAX = 1e7, 1e12          # normal-equation condition numbers: switch to SVD / give up


def solve_ls(A, b):
    """Weighted least squares on the (already weighted) design A: coefficients and covariance.
    Fast path: normal equations, when the column-scaled A^T A is well conditioned (cond < COND_FAST, i.e. cond(A)
    < ~3e3, losing < 7 digits). Otherwise SVD of A itself (no squaring of the condition number); when even
    cond(A)^2 > COND_MAX (degenerate harmonics: too few points, a gap at the period, a column of zeros), every
    coefficient and covariance entry is NaN so that nothing downstream passes on a meaningless fit."""
    AtA = A.T @ A
    d = np.sqrt(np.diag(AtA))
    if not np.all(d > 0):
        n = A.shape[1]
        return np.full(n, np.nan), np.full((n, n), np.nan)
    S = AtA / np.outer(d, d)                 # unit diagonal: the condition number of the scaled problem
    ev = np.linalg.eigvalsh(S)
    cond = ev[-1] / ev[0] if ev[0] > 0 else np.inf
    if cond < COND_FAST:
        c = np.linalg.solve(AtA, A.T @ b)
        return c, np.linalg.inv(AtA)
    if not cond < COND_MAX:
        n = A.shape[1]
        return np.full(n, np.nan), np.full((n, n), np.nan)
    U, sv, Vt = np.linalg.svd(A / d, full_matrices=False)
    c = (Vt.T @ ((U.T @ b) / sv)) / d
    cov = (Vt.T / sv ** 2) @ Vt / np.outer(d, d)
    return c, cov


def harmonic_fit(t, y, dy, P, harms=(1, 2), t0=0.0):
    """Weighted LS: y = c0 + sum_h [a_h cos(h w (t-t0)) + b_h sin(h w (t-t0))], w = 2 pi / P.
    Returns coefficients [c0, a_h1, b_h1, ...], covariance, dchi2 vs constant."""
    w = 2 * np.pi / P
    cols = [np.ones_like(t)]
    for h in harms:
        cols += [np.cos(h * w * (t - t0)), np.sin(h * w * (t - t0))]
    A = np.vstack(cols).T / dy[:, None]
    b = y / dy
    c, cov = solve_ls(A, b)
    chi_model = np.sum((b - A @ c) ** 2)
    yb = np.sum(y / dy ** 2) / np.sum(1 / dy ** 2)
    chi_const = np.sum(((y - yb) / dy) ** 2)
    return c, cov, chi_const - chi_model


def beer_from_coeffs(a1, b1, a2, b2, phi0_rad=None):
    """BEER amplitudes from first/second harmonic coefficients (time origin t=0).
    Model: -Ar cos(x) + Ab sin(x) - Ae cos(2x), x = w t - phi0.
    phi0 None: blind; the ellipsoidal minimum fixes phi0 modulo pi and Ar >= 0 picks the branch.
    Returns Ar, Ab, Ae, phi0 (rad)."""
    if phi0_rad is None:
        # second harmonic: a2 cos 2wt + b2 sin 2wt = -Ae cos(2wt - 2 phi0)  ->  2 phi0 = atan2(-b2, -a2)
        phi0 = 0.5 * math.atan2(-b2, -a2)
        Ar, Ab, Ae, p = beer_from_coeffs(a1, b1, a2, b2, phi0)
        if Ar < 0:
            Ar, Ab, Ae, p = beer_from_coeffs(a1, b1, a2, b2, phi0 + math.pi)
        return Ar, Ab, Ae, p
    c, s = math.cos(phi0_rad), math.sin(phi0_rad)
    # first harmonic: a1 cos wt + b1 sin wt = -Ar cos(wt - p) + Ab sin(wt - p)
    #   = (-Ar c - Ab s) cos wt + (-Ar s + Ab c) sin wt
    Ar = -(a1 * c + b1 * s)
    Ab = -a1 * s + b1 * c
    c2, s2 = math.cos(2 * phi0_rad), math.sin(2 * phi0_rad)
    Ae = -(a2 * c2 + b2 * s2)
    return Ar, Ab, Ae, phi0_rad


LAMBERT_H2 = 0.18                         # a Lambertian reflection adds +0.18 A_refl to the cos(2 phi) term


def beer_errors(coef4, cov4, red, phi0_rad=None):
    """1-sigma of the blind (or fixed-phase) BEER amplitudes Ar, Ab, Ae and of the Lambert-corrected
    ellipsoidal Ae_l = Ae + 0.18 Ar, by linear propagation of the full 4x4 covariance of (a1, b1, a2, b2)
    (cross-harmonic terms included), scaled by the red-noise factor.
    Blind (phi0_rad None): phase zero is itself a function of (a2, b2), phi0 = atan2(-b2, -a2) / 2 (+ pi), so its
    uncertainty enters Ar and Ab: dAr/dphi0 = -Ab, dAb/dphi0 = Ar (a strong reflection makes the beaming error
    grow by Ar * sigma(phi0)); dAe/dphi0 = 0 at the ellipsoidal minimum. The max(Ar, 0) of the Lambert correction
    is taken as Ar (the blind branch makes Ar >= 0). Returns e_Ar, e_Ab, e_Ae, e_Ae_l."""
    a1, b1, a2, b2 = coef4
    Ar, Ab, Ae, phi0 = beer_from_coeffs(a1, b1, a2, b2, phi0_rad)
    c, s_ = math.cos(phi0), math.sin(phi0)
    c2, s2 = math.cos(2 * phi0), math.sin(2 * phi0)
    J = np.array([[-c, -s_, 0.0, 0.0],              # Ar
                  [-s_, c, 0.0, 0.0],               # Ab
                  [0.0, 0.0, -c2, -s2]])            # Ae
    if phi0_rad is None:
        r2 = a2 * a2 + b2 * b2
        if r2 > 0:
            dphi = np.array([0.0, 0.0, -0.5 * b2 / r2, 0.5 * a2 / r2])     # d phi0 / d(a1, b1, a2, b2)
            dAe_dphi = 2 * (a2 * s2 - b2 * c2)                               # 0 at the blind phase
            J += np.outer([-Ab, Ar, dAe_dphi], dphi)
    J = np.vstack([J, J[2] + LAMBERT_H2 * J[0]])                              # Ae_l
    C = J @ np.asarray(cov4) @ J.T * red
    return tuple(float(math.sqrt(max(v, 0.0))) for v in np.diag(C))


def amp_error(a, b, cov2, red):
    """1-sigma of hypot(a, b) from the 2x2 covariance (projected on the amplitude direction)."""
    A = math.hypot(a, b)
    if A == 0:
        return math.sqrt(0.5 * (cov2[0, 0] + cov2[1, 1]) * red)
    u = np.array([a, b]) / A
    return float(math.sqrt(max(u @ np.asarray(cov2) @ u, 0.0) * red))


def companion_masses(Ab, Ae, P, mstar, rstar, teff):
    """Minimum masses (MJ, sin i = 1) from beaming and ellipsoidal amplitudes, Faigler & Mazeh (2011) eqs. 2-3:
    A_ellip = a_e 13 ppm (R*/Rsun)^3 (M*/Msun)^-2 (Mp/MJ) (P/d)^-2,  a_e ~ 0.15 (15+u)(1+g)/(3-u) ~ 1.2
    A_beam  = a_b 2.7 ppm (M*/Msun)^-2/3 (Mp/MJ) (P/d)^-1/3,        a_b ~ 1 (0.7 for hot, 1.3 for cool stars
    in the Kepler band; linear in Teff between 4000 and 7000 K here, an approximation)."""
    if not (np.isfinite(mstar) and mstar > 0):
        return np.nan, np.nan
    tf = teff if np.isfinite(teff) else 5800.0
    a_b = float(np.clip(1.3 - 0.6 * (tf - 4000) / 3000, 0.6, 1.4))
    a_e = 1.2
    mb = Ab / (a_b * 2.7 * mstar ** (-2 / 3) * P ** (-1 / 3)) if np.isfinite(Ab) else np.nan
    me = Ae / (a_e * 13.0 * rstar ** 3 * mstar ** -2 * P ** -2) if np.isfinite(rstar) and rstar > 0 else np.nan
    return mb, me


def reflection_max(P, mstar, rp_rj=2.0, albedo=1.0):
    """Largest plausible reflection semi-amplitude (ppm): albedo (Rp/a)^2 for a 2 RJ planet (thermal emission of
    the hottest Kepler planets stays inside this at a/R* > 3)."""
    if not (np.isfinite(mstar) and mstar > 0):
        mstar = 1.0
    a_au = (mstar * (P / 365.25) ** 2) ** (1 / 3)
    return albedo * (rp_rj * RJ_KM / (a_au * AU_KM)) ** 2 * 1e6


def coherence(t, y, dy, q, P, h, red, min_pts=500):
    """Per-quarter complex amplitude of harmonic h at period P (other harmonic fitted alongside).
    Returns n_q, reduced chi2 about the weighted mean, amplitude CV, circular phase std (deg),
    and the first-half vs second-half difference (sigma, fraction of the amplitude)."""
    harms = (1, 2)
    j = 1 + 2 * harms.index(h)
    C, E, TM = [], [], []
    for qq in np.unique(q):
        i = q == qq
        if i.sum() < min_pts:
            continue
        c, cov, _ = harmonic_fit(t[i], y[i], dy[i], P, harms)
        C.append(complex(c[j], c[j + 1])); E.append(math.sqrt(0.5 * (cov[j, j] + cov[j + 1, j + 1]) * red))
        TM.append(np.median(t[i]))
    n = len(C)
    if n < 3:
        return n, np.nan, np.nan, np.nan, np.nan, np.nan
    C, E, TM = np.array(C), np.array(E), np.array(TM)
    w = 1 / E ** 2
    cm = np.sum(w * C) / np.sum(w)
    chi = np.sum(np.abs(C - cm) ** 2 * w) / (2 * (n - 1))   # complex: 2 real dof per quarter
    amps = np.abs(C)
    cv = float(np.std(amps) / np.mean(amps)) if np.mean(amps) > 0 else np.nan
    ph = np.angle(C * np.conj(cm))
    R = np.abs(np.mean(np.exp(1j * ph)))
    pstd = math.degrees(math.sqrt(-2 * math.log(max(R, 1e-12))))
    mid = np.median(t)
    halves = []
    for sel in (TM < mid, TM >= mid):
        if sel.sum() == 0:
            return n, chi, cv, pstd, np.nan, np.nan
        ww = w[sel]
        halves.append((np.sum(ww * C[sel]) / np.sum(ww), 1 / math.sqrt(np.sum(ww))))
    d = abs(halves[0][0] - halves[1][0])
    hs = d / math.hypot(halves[0][1], halves[1][1])
    hf = d / abs(cm) if abs(cm) > 0 else np.nan
    return n, float(chi), cv, pstd, float(hs), float(hf)


def rotation_estimate(t, y, q, pmin=0.25, pmax=25.0):
    """Stand-in for a rotation catalogue: peak of a 1-term Lomb-Scargle of the detrended flux (the 15-d-scale
    polynomials keep periods up to ~20 d), 0.25-25 d, on bins of pmin / 2.5 (0.1 d; 6-h bins, as before the review
    fixes, put 0.25-0.5 d above their Nyquist period, where a 3-d signal's alias at 4 - 1/3 c/d could win the
    argmax); amplitude of that sinusoid (ppm). Detrended flux, because slow PDC residuals alias through a periodic
    transit mask onto twice the orbital frequency."""
    from astropy.timeseries import LombScargle
    b = np.floor((t - t.min()) / (pmin / 2.5)).astype(int)
    cnt = np.bincount(b)
    ok = cnt > 2
    tb = (np.bincount(b, t) [ok] / cnt[ok]); yb = (np.bincount(b, y)[ok] / cnt[ok])
    if tb.size < 50:
        return np.nan, np.nan
    T = tb.max() - tb.min()
    f = np.arange(1 / pmax, 1 / pmin, 1 / (5 * T))
    ls = LombScargle(tb, yb)
    p = ls.power(f, method='fast')
    fb = f[np.argmax(p)]
    c = ls.model_parameters(fb)
    return 1 / fb, math.hypot(c[1], c[2]) * 1e6


# ----------------------------------------------------------------------------------------------- per star
def search_peaks(t, r, dy, f, z, ephems, top, zmin, near=0.05):
    """Candidate frequencies of one star, re-scored, one entry per signal family: list of (z, f, red, dchi2) sorted
    by z, at most `top`. Raw maxima: the 4 top + 4 highest maxima of the grid z, ends included, separated by 2/T
    (the main lobe and first sidelobes of a peak are one maximum); each also tried at 1/2 and 1/3 of its frequency
    (the peak may be a harmonic), plus every known ephemeris (a periodic transit mask aliases a strong known signal
    to n/d of its frequency). Family members (simple ratios, or within `near` c/d) are merged into the one with the
    largest dchi2 unless they keep z >= zmin once that one's harmonics are subtracted (independent signals at 2:1,
    3:2 ... survive; harmonics, mask aliases and window sidelobes do not)."""
    df = f[1] - f[0]
    T = t.max() - t.min()
    sep = max(1, int(round(2.0 / T / df)))
    trial = []
    for i in local_maxima(f, z, 4 * top + 4, sep):
        fr = refine_frequency(t, r, dy, f[i], df, f[0], f[-1])
        trial += [(fr, False), (fr / 2, True), (fr / 3, True)]
    trial += [(1.0 / P_, False) for P_, _, _ in ephems]
    cands = []
    for fr, derived in trial:
        if not (f[0] - 0.5 * df <= fr <= f[-1] + 0.5 * df) or any(abs(fr - c_[1]) < 2 * df for c_ in cands):
            continue
        if derived:     # already within ~0.1 grid step: a short local search to the dchi2 maximum
            fr = refine_frequency(t, r, dy, fr, 0.5 * df, f[0], f[-1], n=5)
        rd, zz, dc = residual_red(t, r, dy, fr)
        if np.isfinite(zz):
            cands.append((zz, fr, rd, dc))
    cands.sort(reverse=True)
    picked = []
    for cd in cands:
        # related: a simple frequency ratio (harmonic / mask alias), or within the red-noise window of a stronger
        # one (a strong signal's window sidelobes); either is kept only if it survives the subtraction
        fam = [j for j, p_ in enumerate(picked) if same_family(cd[1], p_[1], abs_tol=3.0 / T)
               or same_family(p_[1], cd[1], abs_tol=3.0 / T) or abs(cd[1] - p_[1]) < near]
        if not fam:
            picked.append(cd)
            continue
        group = [picked[j] for j in fam] + [cd]
        rep = max(group, key=lambda g: g[3])
        keep = [g for g in group if g is not rep and survives(t, r, dy, rep[1], g[1], g[2], zmin, g[3])]
        picked = [p_ for j, p_ in enumerate(picked) if j not in fam] + [rep] + keep
    return sorted(picked, reverse=True)[:top]


def analyse(kic, lc, ephems=(), prot_cat=np.nan, pmin=0.5, pmax=10.0, top=3, trend_scale=15.0, cuts=None,
            eph_names=(), fap_table=None):
    """All of the above for one star's loaded light curve. ephems: (P, epoch_bkjd, dur_h). Returns rows."""
    cu = dict(DEFAULTS, **(cuts or {}))
    t, y, q, hdr = lc['t'], lc['y'], lc['q'], lc.get('hdr', {})
    keep = ~known_mask(t, ephems) if len(ephems) else np.ones(t.size, bool)
    t, y, q = t[keep], y[keep], q[keep]
    if t.size < 1000:
        return []
    seg = segments(t, q)
    r, k = detrend(t, y, seg, trend_scale)
    t, r, q, y, seg = t[k], r[k], q[k], y[k], seg[k]
    dy = quarter_noise(r, q)
    f, dchi2, z, red = periodogram(t, r, dy, pmin, pmax)
    mstar, rstar = star_mass_radius(hdr)
    teff = hdr.get('TEFF', np.nan)
    rows = []
    picked = search_peaks(t, r, dy, f, z, ephems, top, cu['zmin'])
    for rank, (zz, fr, rd, _) in enumerate(picked):
        P = 1.0 / fr
        # final amplitudes and covariance: harmonics fitted jointly with the detrending polynomials
        c, cov, dc = joint_fit(t, y, dy, seg, P, (1, 2, 3), trend_scale)
        if not np.all(np.isfinite(c)):
            continue
        a1, b1, a2, b2, a3, b3 = c[1:7]
        amp1, amp2, amp3 = math.hypot(a1, b1), math.hypot(a2, b2), math.hypot(a3, b3)
        ea1, ea2 = amp_error(a1, b1, cov[1:3, 1:3], rd), amp_error(a2, b2, cov[3:5, 3:5], rd)
        cs, _, _ = harmonic_fit(t, r, dy, 2 * P, (1, 3))            # frequencies f/2 and 3f/2
        amp_sub = max(math.hypot(cs[1], cs[2]), math.hypot(cs[3], cs[4]))
        big = max(amp1, amp2)
        Ar, Ab, Ae, phi0 = beer_from_coeffs(a1, b1, a2, b2)
        er, eb, ee, eel = beer_errors((a1, b1, a2, b2), cov[1:5, 1:5], rd)
        # transit-convention amplitudes for a known ephemeris at this period
        eph = dict(eph_A_refl=np.nan, eph_A_beam=np.nan, eph_A_ellip=np.nan, eph_cos2=np.nan, eph_name='')
        for (Pk, epk, _), nm in zip(ephems, list(eph_names) + [''] * len(ephems)):
            if abs(P / Pk - 1) < 0.005:
                ck, _, _ = joint_fit(t - epk, y, dy, seg, Pk, (1, 2), trend_scale)
                ar, ab, ae, _ = beer_from_coeffs(ck[1], ck[2], ck[3], ck[4], 0.0)
                eph = dict(eph_A_refl=ar * 1e6, eph_A_beam=ab * 1e6, eph_A_ellip=ae * 1e6,
                           eph_cos2=ck[3] * 1e6, eph_name=nm)
                break
        # a Lambertian reflection phase function adds +0.18 A_refl to the cos(2 phi) term (Esteves et al. 2013
        # phase function: first harmonic -A_p/2, second +0.090 A_p); undo that before the ellipsoidal mass
        Ae_l = Ae + LAMBERT_H2 * max(Ar, 0.0)
        mb, me = companion_masses(Ab * 1e6, Ae_l * 1e6, P, mstar, rstar, teff)
        # companion class from the ellipsoidal mass. It is M sin^2 i (and M sin i for beaming) for the light of the
        # target alone: a lower limit (inclination), and a further underestimate when the signal comes from a
        # diluted background or bound binary (see glow_vet.py: CROWDSAP, SAP/PDC, centroid). So the labels name a
        # minimum mass, never a planet.
        cls = ('' if not (np.isfinite(me) and Ae_l > 3 * eel) else
               'min-mass<13MJ' if me < 13 else 'min-mass13-80MJ' if me < 80 else 'min-mass>=80MJ')
        rmax = reflection_max(P, mstar)
        h = 1 if amp1 >= amp2 else 2
        nq, chi, cv, pstd, hs, hf = coherence(t, r, dy, q, P, h, rd)
        # the other harmonic too: spots can keep a stable fundamental while the P/2 term drifts, or the reverse
        _, chi_o, cv_o, pstd_o, hs_o, hf_o = coherence(t, r, dy, q, P, 3 - h, rd)
        sig_o = (amp2 / ea2 if h == 1 else amp1 / ea1) if (ea1 > 0 and ea2 > 0) else np.nan
        # rotation stand-in: strongest 0.25-25 d period of the detrended flux after the coherent fit at P is
        # subtracted; an evolving spot signal leaves power next to P, a coherent one does not (a coherent spot is
        # caught only by the vetting step, glow_vet.py)
        cr, _, _ = harmonic_fit(t, r, dy, P, (1, 2, 3))
        prot, rot_amp = rotation_estimate(t, r - harmonic_model(t, cr, P, 3), q)
        pc = prot_cat if np.isfinite(prot_cat) else np.nan
        rot_match = ''
        for name, pr in (('ls', prot), ('cat', pc)):
            # the stand-in counts only when the left-over signal is comparable with the fitted one
            if not np.isfinite(pr) or (name == 'ls' and not rot_amp >= 0.5 * max(amp1, amp2) * 1e6):
                continue
            for mult, lab in ((1.0, 'P'), (0.5, 'P/2'), (2.0, '2P')):
                if abs(P * mult / pr - 1) < cu['rot_tol']:
                    rot_match += f'{name}:{lab} '
        row = dict(kic=kic, rank=rank, period_d=round(P, 6), z=round(float(zz), 2), dchi2=round(float(dc), 1),
                   red=round(rd, 3), n_pts=int(t.size), baseline_d=round(float(t.max() - t.min()), 1),
                   a1=a1 * 1e6, b1=b1 * 1e6, a2=a2 * 1e6, b2=b2 * 1e6,
                   amp1_ppm=amp1 * 1e6, amp2_ppm=amp2 * 1e6, amp3_ppm=amp3 * 1e6, amp_sub_ppm=amp_sub * 1e6,
                   e_amp1=ea1 * 1e6, e_amp2=ea2 * 1e6,
                   h3_ratio=amp3 / big if big > 0 else np.nan, sub_ratio=amp_sub / big if big > 0 else np.nan,
                   A_refl_ppm=Ar * 1e6, A_beam_ppm=Ab * 1e6, A_ellip_ppm=Ae * 1e6, A_ellip_lambert_ppm=Ae_l * 1e6,
                   e_refl=er * 1e6, e_beam=eb * 1e6, e_ellip=ee * 1e6, e_ellip_lambert=eel * 1e6,
                   phi0_bkjd=phi0 / (2 * np.pi) * P,
                   m_beam_mj=mb, m_ellip_mj=me, companion=cls, refl_max_ppm=rmax, mstar=mstar, rstar=rstar, teff=teff,
                   logg=hdr.get('LOGG', np.nan), kepmag=hdr.get('KEPMAG', np.nan),
                   n_q=nq, coh_chi2r=chi, coh_cv=cv, coh_phase_deg=pstd, half_sig=hs, half_frac=hf,
                   coh_sig_o=sig_o, coh_chi2r_o=chi_o, coh_cv_o=cv_o, coh_phase_deg_o=pstd_o, half_sig_o=hs_o,
                   half_frac_o=hf_o,
                   prot_ls=prot, rot_amp_ppm=rot_amp, prot_cat=pc, rot_match=rot_match.strip(), **eph)
        if fap_table is not None:
            row['fap'], row['fap_any'] = fap_lookup(fap_table, zz)
        verdict(row, cu)
        rows.append(row)
    return rows


def verdict(o, cu=None):
    cu = dict(DEFAULTS, **(cu or {}))
    g = lambda k: o.get(k, np.nan)
    f = []
    if 'fap' in o and np.isfinite(g('fap')):
        if not g('fap') <= cu['fap_max']:
            f.append('weak')
    elif not g('z') >= cu['zmin']:
        f.append('weak')
    coh_ok = g('coh_chi2r') <= cu['coh_chi2r'] or (g('coh_cv') <= cu['coh_cv'] and g('coh_phase_deg') <= cu['coh_phase_deg'])
    if g('coh_sig_o') >= cu['coh_o_sig']:
        coh_ok = coh_ok and (g('coh_chi2r_o') <= cu['coh_chi2r'] or not np.isfinite(g('coh_chi2r_o')) or
                             (g('coh_cv_o') <= cu['coh_cv'] and g('coh_phase_deg_o') <= cu['coh_phase_deg']))
    if not coh_ok:
        f.append('incoherent')
    if (g('half_sig') > cu['half_sig'] and g('half_frac') > cu['half_frac']) or (
            g('coh_sig_o') >= cu['coh_o_sig'] and g('half_sig_o') > cu['half_sig'] and g('half_frac_o') > cu['half_frac']):
        f.append('half-mission')
    if g('h3_ratio') > cu['h3']:
        f.append('harmonic3')
    if g('sub_ratio') > cu['sub']:
        f.append('subharmonic')
    e1 = g('e_amp1') if np.isfinite(g('e_amp1')) else g('e_refl')       # rows from before the review fixes
    e2 = g('e_amp2') if np.isfinite(g('e_amp2')) else g('e_ellip')
    if g('amp1_ppm') < 3 * e1 or g('amp2_ppm') < 3 * e2:
        f.append('one-harmonic')
    if g('A_beam_ppm') < -cu['beam_sig'] * g('e_beam'):
        f.append('beaming-sign')
    mb, me = g('m_beam_mj'), g('m_ellip_mj')
    eel = g('e_ellip_lambert') if np.isfinite(g('e_ellip_lambert')) else g('e_ellip')
    sb = g('A_beam_ppm') > 3 * g('e_beam'); se = g('A_ellip_lambert_ppm') > 3 * eel
    if (sb and mb >= cu['mass_max_mj']) or (se and me >= cu['mass_max_mj']):
        f.append('mass')
    elif sb and se and mb > 0 and me > 0 and not (1 / cu['mass_ratio'] < me / mb < cu['mass_ratio']):
        f.append('mass')
    if g('A_refl_ppm') > g('refl_max_ppm'):
        f.append('reflection')
    if o.get('rot_match'):
        f.append('rotation')
    o['fails'] = ' '.join(f); o['pass'] = int(not f)
    return o


# ----------------------------------------------------------------------------------------------- false alarms
def null_lc(lc, ephems=(), kind='roll', rng=None, trend_scale=15.0, subtract=None):
    """A null (signal-free in the sense of coherence) version of a star's light curve for calibrating z.
    The known transits are removed and each segment detrended as in `analyse`; the detrended residual is then
    scrambled per segment and the segment's trend added back, so `analyse` sees the same trends, gaps, cadence,
    noise level and (except for 'shuffle') the same short-time red noise:
      roll     circular shift of the residual by a random lag inside each segment (quarters shuffled in time):
               within-segment structure, spots and red noise kept, phase coherence across segments destroyed;
      phase    Fourier phases of each segment's residual randomised (sample index as time): its power spectrum
               kept, every phase relation destroyed;
      shuffle  random permutation inside each segment: white noise with the same distribution (a lower bound).
    subtract: optional list of (P, coefficients [c0, a1, b1, ...]) harmonic models removed before scrambling (e.g.
    the star's own rows with z above some level), so that a strong real signal does not leak into its null.
    A coherent signal left in the data becomes incoherent but keeps power (roll/phase), so nulls from stars with
    strong variability are conservative; calibrate on many stars, most of them quiet."""
    rng = np.random.default_rng() if rng is None else rng
    t, y, q = lc['t'], lc['y'], lc['q']
    keep = ~known_mask(t, ephems) if len(ephems) else np.ones(t.size, bool)
    t, y, q = t[keep], y[keep], q[keep]
    seg = segments(t, q)
    r, _ = detrend(t, y, seg, trend_scale)
    trend = y - r
    for P, c in (subtract or ()):
        r = r - harmonic_model(t, c, P, (len(c) - 1) // 2)
    out = np.empty_like(r)
    for s_ in np.unique(seg):
        i = np.flatnonzero(seg == s_)
        x = r[i]
        if kind == 'roll':
            x = np.roll(x, int(rng.integers(1, max(2, x.size))))
        elif kind == 'shuffle':
            x = rng.permutation(x)
        elif kind == 'phase':
            F = np.fft.rfft(x - x.mean())
            ph = np.exp(2j * np.pi * rng.random(F.size)); ph[0] = 1.0
            if x.size % 2 == 0:
                ph[-1] = 1.0
            x = np.fft.irfft(F * ph, x.size) + x.mean()
        else:
            raise ValueError(f'unknown null kind {kind}')
        out[i] = x
    return dict(t=t, y=trend + out, q=q, hdr=lc.get('hdr', {}))


def null_stats(rows):
    """What one null realisation contributes: the largest z of any row, and the largest z of a row that passes
    every test except `weak` (the whole pipeline's false-alarm statistic: no independence of the tests assumed)."""
    zs = [r['z'] for r in rows]
    zp = [r['z'] for r in rows if r['pass'] or r['fails'] == 'weak']
    return (max(zs) if zs else -np.inf), (max(zp) if zp else -np.inf)


def fap_from_nulls(zmax, zgrid, tail_frac=0.1, min_tail=20):
    """Per-star false-alarm probability P(null statistic >= z) on zgrid, from the null statistics `zmax` (one per
    null light curve; -inf where a null gave no row). Empirical survival function inside the sample; beyond the
    (1 - tail_frac) quantile an exponential tail fitted by maximum likelihood to the values above it (S ~ exp(-z/s),
    chi2_4-like noise gives s ~ 2, red noise larger), so FAPs far below 1/n_nulls are an extrapolation: use at
    least ~10 / target-FAP nulls for the threshold actually adopted."""
    v = np.sort(np.asarray(zmax, float))
    n = v.size
    fin = v[np.isfinite(v)]
    out = np.empty(len(zgrid))
    if fin.size < min_tail:
        # too few finite values for a tail: empirical inside the sample, unknown (NaN) beyond its largest value
        # (zero there would claim a FAP far below the 1 / n_nulls that the sample can show)
        top = fin.max() if fin.size else -np.inf
        for j, zz in enumerate(zgrid):
            out[j] = np.sum(v >= zz) / n if zz <= top else np.nan
        return out
    ntail = max(min_tail, int(math.ceil(tail_frac * fin.size)))
    ntail = min(ntail, fin.size)
    zq = fin[-ntail]
    scale = max(float(np.mean(fin[-ntail:] - zq)), 1e-9)
    for j, zz in enumerate(zgrid):
        if zz <= zq:
            out[j] = np.sum(v >= zz) / n
        else:
            out[j] = (ntail / n) * math.exp(-(zz - zq) / scale)
    return out


def read_fap_table(path):
    """z, fap (passing-row statistic), fap_any (any-row statistic) columns, as written by glow_fap.py table."""
    z, fp, fa = [], [], []
    with open(path) as fh:
        for r in csv.DictReader(fh):
            z.append(float(r['z'])); fp.append(float(r['fap'])); fa.append(float(r['fap_any']))
    o = np.argsort(z)
    return np.array(z)[o], np.array(fp)[o], np.array(fa)[o]


def fap_lookup(table, z):
    """Per-star FAPs at z by log-linear interpolation in the table (clamped at its ends)."""
    zt, fp, fa = table
    def li(v):
        ok = np.isfinite(v)
        if not ok.any() or z > zt[ok].max():
            return np.nan                      # beyond what the nulls can tell: `weak` falls back to zmin
        lv = np.log(np.clip(v[ok], 1e-300, None))
        return float(np.exp(np.interp(z, zt[ok], lv)))
    return li(fp), li(fa)


# ----------------------------------------------------------------------------------------------- CLI
def read_known(path):
    """kic -> [(P, epoch_bkjd, dur_h, name)] from a CSV with kic, period_d, epoch_mjd (or epoch_bkjd), duration_h."""
    out = {}
    if not path:
        return out
    with open(path) as fh:
        for r in csv.DictReader(fh):
            try:
                kic = int(r.get('kic') or r.get('kepid')); P = float(r['period_d'])
                if 'epoch_mjd' in r and r['epoch_mjd']:
                    ep = float(r['epoch_mjd']) - BKJD_TO_MJD
                else:
                    ep = float(r['epoch_bkjd'])
                dur = float(r.get('duration_h') or 'nan')
            except (KeyError, TypeError, ValueError):
                continue
            if P > 0 and math.isfinite(ep):
                out.setdefault(kic, []).append((P, ep, dur, r.get('name') or r.get('label') or ''))
    return out


def read_prot(path):
    out = {}
    if not path:
        return out
    with open(path) as fh:
        for r in csv.DictReader(fh):
            try:
                out[int(r.get('kic') or r.get('KIC') or r.get('kepid'))] = float(r.get('prot') or r.get('Prot'))
            except (TypeError, ValueError):
                pass
    return out


def run_one(args):
    kic, cache, known, prot, opts = args
    try:
        if os.path.isdir(os.path.join(cache, f'{kic:09d}')) and os.path.exists(os.path.join(cache, f'{kic:09d}', 'MANIFEST')):
            d = os.path.join(cache, f'{kic:09d}')
            files = [os.path.join(d, n) for n in open(os.path.join(d, 'MANIFEST')).read().split()]
        else:
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            from vet_events import fetch
            files = fetch(kic, cache)
        lc = load_lc(files)
        if lc is None:
            return kic, [], 'no-data'
        eph = [(P, ep, dur) for P, ep, dur, _ in known]
        names = [nm for *_, nm in known]
        return kic, analyse(kic, lc, eph, prot, eph_names=names, **opts), 'ok'
    except Exception as e:  # noqa: BLE001 - one bad star must not stop a batch
        return kic, [], f'error: {type(e).__name__}: {e}'[:200]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', required=True, help='file of KIC IDs')
    ap.add_argument('--cache', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--known', help='CSV of known transits to mask (data/known/dr25_koi_ephem.csv)')
    ap.add_argument('--prot-csv', help='CSV kic,prot of catalogued rotation periods')
    ap.add_argument('--pmin', type=float, default=0.5); ap.add_argument('--pmax', type=float, default=10.0)
    ap.add_argument('--top', type=int, default=3); ap.add_argument('--trend-scale', type=float, default=15.0)
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--fap-table', help='z -> false-alarm table from glow_fap.py: adds fap columns, and `weak` '
                    'then means fap > --fap-max instead of z < 30')
    ap.add_argument('--fap-max', type=float, default=DEFAULTS['fap_max'])
    a = ap.parse_args(argv)
    if not (0 < a.pmin < a.pmax) or a.trend_scale <= 0 or a.top < 1:
        ap.error('need 0 < pmin < pmax, trend-scale > 0, top >= 1')
    ids = [int(x) for x in open(a.list).read().split() if x.strip().isdigit()]
    known, prot = read_known(a.known), read_prot(a.prot_csv)
    opts = dict(pmin=a.pmin, pmax=a.pmax, top=a.top, trend_scale=a.trend_scale, cuts=dict(fap_max=a.fap_max),
                fap_table=read_fap_table(a.fap_table) if a.fap_table else None)
    jobs = [(k, a.cache, known.get(k, []), prot.get(k, np.nan), opts) for k in ids]
    status = []
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction='ignore')
        w.writeheader()
        if a.workers > 1:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(a.workers) as ex:
                it = ex.map(run_one, jobs, chunksize=1)
                for kic, rows, st in it:
                    for r in rows:
                        w.writerow(fmt(r))
                    fh.flush(); status.append((kic, st))
        else:
            for j in jobs:
                kic, rows, st = run_one(j)
                for r in rows:
                    w.writerow(fmt(r))
                status.append((kic, st))
    with open(a.out + '.status', 'w') as fh:
        for kic, st in status:
            fh.write(f'{kic} {st}\n')
    bad = sum(st != 'ok' for _, st in status)
    print(f'{len(status)} stars, {bad} not analysed', file=sys.stderr)
    return 0


def fmt(r):
    out = {}
    for k, v in r.items():
        if isinstance(v, float):
            out[k] = '' if not np.isfinite(v) else (f'{v:.6g}' if k != 'period_d' else f'{v:.6f}')
        else:
            out[k] = v
    return out


if __name__ == '__main__':
    sys.exit(main())
