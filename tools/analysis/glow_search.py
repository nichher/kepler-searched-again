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
     the baseline), astropy LombScargle nterms=2 'fastchi2'. dchi2 = chi2(constant) - chi2(model); z = dchi2
     scaled so that its running median over +-0.05 c/d equals the chi2_4 median (3.357): red noise is absorbed
     locally, white noise gives z ~ chi2 with 4 degrees of freedom. The 2 x top + 2 highest maxima are re-scored
     with the red-noise factor of the residual periodogram (fit at the peak subtracted, 2-h bins, +-0.05 c/d), so a strong
     signal's own sidelobes do not inflate its noise; members of a stronger peak's harmonic/alias family
     (frequency ratios n/d, n <= 6, d <= 3) are merged, keeping the member with the largest dchi2. Half and a
     third of each peak's frequency and the frequencies of known ephemerides are scored too.
  5. The --top highest separated z peaks are refit with harmonics 1, 2, 3 and the subharmonic (P/2 frequency,
     3/2 frequency); errors scaled by the local red-noise factor sqrt(median dchi2 / 3.357).
  6. BEER decomposition, blind (phase zero from the ellipsoidal minimum, the half-period ambiguity resolved by a
     positive reflection), and in the transit convention when a known ephemeris sits at the period:
        flux = -A_refl cos(phi) + A_beam sin(phi) - A_ellip cos(2 phi),  phi = 2 pi (t - T0) / P.
  7. Discriminators (each failure named in `fails`):
        weak           z < --zmin (30: about 1e-3 false alarms per star for ~10^4 independent frequencies)
        incoherent     per-quarter complex amplitude of the dominant harmonic inconsistent with one constant:
                       reduced chi2 > 3 and not (amplitude CV <= 0.3 and phase circular std <= 30 deg)
        half-mission   first vs second half of the mission: dominant complex amplitude differs by > 5 sigma
                       and by > 30 % of the amplitude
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
     pass = no failure. A pass is a candidate for a human look (and RVs), not a planet. Column `companion`: planet /
     brown-dwarf-or-star / star from the ellipsoidal mass M sin^2 i (< 13 MJ, 13-80, >= 80) when it is > 3 sigma.

Usage: glow_search.py --list KICS.txt --cache DIR --out candidates.csv [--known data/known/dr25_koi_ephem.csv]
                      [--prot-csv kic,prot.csv] [--workers 4] [--pmin 0.5 --pmax 10] [--top 3]
"""
import argparse, csv, math, os, sys
import numpy as np

CAD = 29.4243814 / 1440                 # long cadence (d)
BKJD_TO_MJD = 2454833.0 - 2400000.5
CHI2_4_MED = 3.356694                   # median of chi2 with 4 degrees of freedom
MJ_MSUN = 9.5458e-4
RJ_KM, RSUN_KM, AU_KM = 71492.0, 695700.0, 1.495979e8
DEFAULTS = dict(zmin=30.0, coh_chi2r=3.0, coh_cv=0.3, coh_phase_deg=30.0, half_sig=5.0, half_frac=0.3,
                h3=0.35, sub=0.35, beam_sig=3.0, mass_max_mj=80.0, mass_ratio=10.0, rot_tol=0.05)
FIELDS = ['kic', 'rank', 'period_d', 'z', 'dchi2', 'red', 'n_pts', 'baseline_d',
          'a1', 'b1', 'a2', 'b2', 'amp1_ppm', 'amp2_ppm', 'amp3_ppm', 'amp_sub_ppm', 'h3_ratio', 'sub_ratio',
          'A_refl_ppm', 'A_beam_ppm', 'A_ellip_ppm', 'A_ellip_lambert_ppm', 'e_refl', 'e_beam', 'e_ellip', 'phi0_bkjd',
          'eph_A_refl', 'eph_A_beam', 'eph_A_ellip', 'eph_cos2', 'eph_name',
          'm_beam_mj', 'm_ellip_mj', 'companion', 'refl_max_ppm', 'mstar', 'rstar', 'teff', 'logg', 'kepmag',
          'n_q', 'coh_chi2r', 'coh_cv', 'coh_phase_deg', 'half_sig', 'half_frac',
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


def local_maxima(f, z, k=10):
    """Indices of the k highest local maxima of z."""
    i = np.flatnonzero((z[1:-1] >= z[:-2]) & (z[1:-1] >= z[2:])) + 1
    return list(i[np.argsort(z[i])[::-1][:k]])


def same_family(fa, fb, tol=0.002):
    """fa is a simple ratio n/d (n <= 6, d <= 3) of fb: a harmonic of the same signal, or an alias of it through
    the window of a periodic transit/occultation mask (which repeats at P/2)."""
    return any(abs(fa - r * fb) < tol * fa for r in HARM_RATIOS)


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
    red = max(1.0, float(np.median(p)) / CHI2_4_MED)
    return red, dc / red, dc


def refine_frequency(t, y, dy, f0, df):
    """Golden-section-free refinement: dense local grid of the 2-harmonic chi2 around f0."""
    fs = np.linspace(f0 - df, f0 + df, 11)
    best = max(fs, key=lambda fr: harmonic_fit(t, y, dy, 1.0 / fr, (1, 2))[2])
    return best


# ----------------------------------------------------------------------------------------------- fits
def harmonic_fit(t, y, dy, P, harms=(1, 2), t0=0.0):
    """Weighted LS: y = c0 + sum_h [a_h cos(h w (t-t0)) + b_h sin(h w (t-t0))], w = 2 pi / P.
    Returns coefficients [c0, a_h1, b_h1, ...], covariance, dchi2 vs constant."""
    w = 2 * np.pi / P
    cols = [np.ones_like(t)]
    for h in harms:
        cols += [np.cos(h * w * (t - t0)), np.sin(h * w * (t - t0))]
    A = np.vstack(cols).T / dy[:, None]
    b = y / dy
    AtA = A.T @ A
    c = np.linalg.solve(AtA, A.T @ b)
    cov = np.linalg.inv(AtA)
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


def beer_errors(cov4, red):
    """1-sigma of Ar/Ab (first harmonic) and Ae: rotation-invariant for isotropic covariances; use the mean
    variance of each pair, scaled by the red-noise factor."""
    e1 = math.sqrt(0.5 * (cov4[0, 0] + cov4[1, 1]) * red)
    e2 = math.sqrt(0.5 * (cov4[2, 2] + cov4[3, 3]) * red)
    return e1, e1, e2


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
    polynomials keep periods up to ~20 d), 0.25-25 d, on 6-h bins; amplitude of that sinusoid (ppm). Detrended
    flux, because slow PDC residuals alias through a periodic transit mask onto twice the orbital frequency."""
    from astropy.timeseries import LombScargle
    b = np.floor((t - t.min()) / 0.25).astype(int)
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
def analyse(kic, lc, ephems=(), prot_cat=np.nan, pmin=0.5, pmax=10.0, top=3, trend_scale=15.0, cuts=None,
            eph_names=()):
    """All of the above for one star's loaded light curve. ephems: (P, epoch_bkjd, dur_h). Returns rows."""
    cu = dict(DEFAULTS, **(cuts or {}))
    t, y, q, hdr = lc['t'], lc['y'], lc['q'], lc.get('hdr', {})
    keep = ~known_mask(t, ephems) if len(ephems) else np.ones(t.size, bool)
    t, y, q = t[keep], y[keep], q[keep]
    if t.size < 1000:
        return []
    seg = segments(t, q)
    r, k = detrend(t, y, seg, trend_scale)
    t, r, q, y = t[k], r[k], q[k], y[k]
    dy = quarter_noise(r, q)
    f, dchi2, z, red = periodogram(t, r, dy, pmin, pmax)
    mstar, rstar = star_mass_radius(hdr)
    teff = hdr.get('TEFF', np.nan)
    rows = []
    df = f[1] - f[0]
    # candidate frequencies: the highest local maxima, their 1/2 and 1/3 (the peak may be a harmonic), and every
    # known ephemeris in range (a periodic transit mask aliases a strong known signal to n/d of its frequency)
    trial = []
    for i in local_maxima(f, z, 2 * top + 2):
        fr = refine_frequency(t, r, dy, f[i], df)
        trial += [fr, fr / 2, fr / 3]
    trial += [1.0 / P_ for P_, _, _ in ephems]
    cands = []
    for fr in trial:
        if not (f[0] <= fr <= f[-1]) or any(abs(fr - c_[1]) < 2 * df for c_ in cands):
            continue
        if fr not in [1.0 / P_ for P_, _, _ in ephems]:
            fr = refine_frequency(t, r, dy, fr, df)
        rd, zz, dc = residual_red(t, r, dy, fr)
        cands.append((zz, fr, rd, dc))
    cands.sort(reverse=True)
    # one entry per harmonic/alias family: the member that explains the most variance (largest dchi2)
    picked = []
    for cd in cands:
        fam = [j for j, p_ in enumerate(picked) if same_family(cd[1], p_[1]) or same_family(p_[1], cd[1])]
        if not fam:
            picked.append(cd)
        elif all(cd[3] > picked[j][3] for j in fam):
            picked = [p_ for j, p_ in enumerate(picked) if j not in fam] + [cd]
    picked = sorted(picked, reverse=True)[:top]
    for rank, (zz, fr, rd, _) in enumerate(picked):
        P = 1.0 / fr
        c, cov, dc = harmonic_fit(t, r, dy, P, (1, 2, 3))
        a1, b1, a2, b2, a3, b3 = c[1:7]
        amp1, amp2, amp3 = math.hypot(a1, b1), math.hypot(a2, b2), math.hypot(a3, b3)
        cs, _, _ = harmonic_fit(t, r, dy, 2 * P, (1, 3))            # frequencies f/2 and 3f/2
        amp_sub = max(math.hypot(cs[1], cs[2]), math.hypot(cs[3], cs[4]))
        big = max(amp1, amp2)
        Ar, Ab, Ae, phi0 = beer_from_coeffs(a1, b1, a2, b2)
        er, eb, ee = beer_errors(cov[1:5, 1:5], rd)
        # transit-convention amplitudes for a known ephemeris at this period
        eph = dict(eph_A_refl=np.nan, eph_A_beam=np.nan, eph_A_ellip=np.nan, eph_cos2=np.nan, eph_name='')
        for (Pk, epk, _), nm in zip(ephems, list(eph_names) + [''] * len(ephems)):
            if abs(P / Pk - 1) < 0.005:
                ck, _, _ = harmonic_fit(t, r, dy, Pk, (1, 2), t0=epk)
                ar, ab, ae, _ = beer_from_coeffs(ck[1], ck[2], ck[3], ck[4], 0.0)
                eph = dict(eph_A_refl=ar * 1e6, eph_A_beam=ab * 1e6, eph_A_ellip=ae * 1e6,
                           eph_cos2=ck[3] * 1e6, eph_name=nm)
                break
        # a Lambertian reflection phase function adds +0.18 A_refl to the cos(2 phi) term (Esteves et al. 2013
        # phase function: first harmonic -A_p/2, second +0.090 A_p); undo that before the ellipsoidal mass
        Ae_l = Ae + 0.18 * max(Ar, 0.0)
        mb, me = companion_masses(Ab * 1e6, Ae_l * 1e6, P, mstar, rstar, teff)
        # companion class from the ellipsoidal mass (M sin^2 i, a lower limit on M): it matched the published masses
        # of HAT-P-7 b and Kepler-76 b within 25 %, while the beaming mass came out 4-6 x too high (hot-spot offset)
        cls = ('' if not (np.isfinite(me) and Ae_l > 3 * ee) else
               'planet' if me < 13 else 'brown-dwarf-or-star' if me < 80 else 'star')
        rmax = reflection_max(P, mstar)
        h = 1 if amp1 >= amp2 else 2
        nq, chi, cv, pstd, hs, hf = coherence(t, r, dy, q, P, h, rd)
        # rotation stand-in: strongest 0.25-25 d period of the detrended flux after the coherent fit at P is
        # subtracted; an evolving spot signal leaves power next to P, a coherent companion signal does not
        w_ = 2 * np.pi / P
        model = sum(c[1 + 2 * j] * np.cos((j + 1) * w_ * t) + c[2 + 2 * j] * np.sin((j + 1) * w_ * t) for j in range(3))
        prot, rot_amp = rotation_estimate(t, r - model, q)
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
                   h3_ratio=amp3 / big if big > 0 else np.nan, sub_ratio=amp_sub / big if big > 0 else np.nan,
                   A_refl_ppm=Ar * 1e6, A_beam_ppm=Ab * 1e6, A_ellip_ppm=Ae * 1e6, A_ellip_lambert_ppm=Ae_l * 1e6,
                   e_refl=er * 1e6, e_beam=eb * 1e6, e_ellip=ee * 1e6, phi0_bkjd=phi0 / (2 * np.pi) * P,
                   m_beam_mj=mb, m_ellip_mj=me, companion=cls, refl_max_ppm=rmax, mstar=mstar, rstar=rstar, teff=teff,
                   logg=hdr.get('LOGG', np.nan), kepmag=hdr.get('KEPMAG', np.nan),
                   n_q=nq, coh_chi2r=chi, coh_cv=cv, coh_phase_deg=pstd, half_sig=hs, half_frac=hf,
                   prot_ls=prot, rot_amp_ppm=rot_amp, prot_cat=pc, rot_match=rot_match.strip(), **eph)
        verdict(row, cu)
        rows.append(row)
    return rows


def verdict(o, cu=None):
    cu = dict(DEFAULTS, **(cu or {}))
    g = lambda k: o.get(k, np.nan)
    f = []
    if not g('z') >= cu['zmin']:
        f.append('weak')
    coh_ok = g('coh_chi2r') <= cu['coh_chi2r'] or (g('coh_cv') <= cu['coh_cv'] and g('coh_phase_deg') <= cu['coh_phase_deg'])
    if not coh_ok:
        f.append('incoherent')
    if g('half_sig') > cu['half_sig'] and g('half_frac') > cu['half_frac']:
        f.append('half-mission')
    if g('h3_ratio') > cu['h3']:
        f.append('harmonic3')
    if g('sub_ratio') > cu['sub']:
        f.append('subharmonic')
    if g('amp1_ppm') < 3 * g('e_refl') or g('amp2_ppm') < 3 * g('e_ellip'):
        f.append('one-harmonic')
    if g('A_beam_ppm') < -cu['beam_sig'] * g('e_beam'):
        f.append('beaming-sign')
    mb, me = g('m_beam_mj'), g('m_ellip_mj')
    sb = g('A_beam_ppm') > 3 * g('e_beam'); se = g('A_ellip_lambert_ppm') > 3 * g('e_ellip')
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
    a = ap.parse_args(argv)
    if not (0 < a.pmin < a.pmax) or a.trend_scale <= 0 or a.top < 1:
        ap.error('need 0 < pmin < pmax, trend-scale > 0, top >= 1')
    ids = [int(x) for x in open(a.list).read().split() if x.strip().isdigit()]
    known, prot = read_known(a.known), read_prot(a.prot_csv)
    opts = dict(pmin=a.pmin, pmax=a.pmax, top=a.top, trend_scale=a.trend_scale)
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
