"""Transit search for Roman bulge light curves, reusing the repo's TPS fold.

Per star and trial duration D (L cadences on a uniform grid of `cad` days):
  single-event statistic   SES(i) = C(i) / sqrt(N(i)),   C = sum_box w d / beta(L),  N = sum_box w
  with d = 1 - f (flux deficit), w = 1/sigma^2 (0 in gaps), beta(L) the correlated-noise factor of lc.py.
  This is TPS's correlation / normalisation pair for a box pulse (no wavelet whitening: the light curves are
  detrended and their red noise is carried by beta, measured per star on the duration's own time scale).
  The fold (multiple-event statistic) is src/kfold.c's kf_fold_periods (NASA fold semantics, validated in
  gates 1-3), loaded with ctypes from libkfold.so (`make roman-kfold-lib`); on GPU machines the same inputs go
  to kfold_cuda. Without the library a numpy fold with the same semantics is used (tests, small runs).
Flipped control: the fold returns the minimum MES too; -min MES is exactly the MES of the flipped light curve
2 - f (d -> -d), searched with the same grid, durations and weights, so real and flipped are symmetric.
"""
import ctypes
import os

import numpy as np

KF_SHIFT = 40
_LIB = None


def _lib():
    global _LIB
    if _LIB is not None:
        return _LIB or None
    here = os.path.dirname(os.path.abspath(__file__))
    cands = [os.environ.get('ROMAN_KFOLD_LIB', ''), os.path.join(here, '..', '..', '..', 'build', 'libkfold.so')]
    for p in cands:
        if p and os.path.exists(p):
            L = ctypes.CDLL(os.path.abspath(p))
            f = L.kf_fold_periods
            P = np.ctypeslib.ndpointer
            f.argtypes = [P(np.float32, flags='C'), P(np.float32, flags='C'), ctypes.c_int32,
                          P(np.int64, flags='C'), ctypes.c_int32, ctypes.c_int64, ctypes.c_int32,
                          P(np.float32, flags='C'), P(np.int64, flags='C'), P(np.float32, flags='C'),
                          P(np.int64, flags='C'), P(np.float32, flags='C'), P(np.float32, flags='C'),
                          ctypes.c_void_p, ctypes.c_void_p]
            f.restype = ctypes.c_int
            _LIB = L
            return L
    _LIB = False
    return None


def backend():
    return 'kfold' if _lib() else 'numpy'


def to_q(x):
    return np.int64(np.rint(np.asarray(x, np.float64) * (1 << KF_SHIFT)))


def to_grid(t, f, sig, cad):
    """Place a light curve on a uniform grid of spacing cad (days). Returns t0, grid times, deficit d and
    weights w (0 = no data). Several points in one cell are combined with inverse-variance weights."""
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(sig) & (sig > 0)
    t, f, sig = t[ok], f[ok], sig[ok]
    t0 = t.min()
    k = np.rint((t - t0) / cad).astype(np.int64)
    n = int(k.max()) + 1
    wi = 1 / sig ** 2
    w = np.bincount(k, wi, n)
    d = np.bincount(k, wi * (1 - f), n)
    d = np.where(w > 0, d / np.where(w > 0, w, 1), 0.0)
    return t0, t0 + cad * np.arange(n), d, w


MIN_COVER, MIN_PTS = 0.5, 3


def box_stats(d, w, L, beta=1.0, min_cover=None, min_pts=None):
    """corr, norm2 (float32) of a centred L-sample box at every grid position (TPS pair for a box pulse).
    A position counts when the box holds >= max(min_pts, min_cover * L) samples with data (module defaults
    MIN_COVER, MIN_PTS; bursty commissioning cadences set MIN_COVER = 0)."""
    min_cover = MIN_COVER if min_cover is None else min_cover
    min_pts = MIN_PTS if min_pts is None else min_pts
    k = np.ones(int(L))
    C = np.convolve(w * d, k, mode='same') / beta
    N = np.convolve(w, k, mode='same')
    # partial boxes at gap edges are noisy: require coverage
    cnt = np.convolve((w > 0).astype(float), k, mode='same')
    good = cnt >= max(min_pts, min_cover * L, 1)
    C = np.where(good, C, 0.0)
    N = np.where(good, N, 0.0)
    return C.astype(np.float32), N.astype(np.float32)


def period_grid(span, pmin, pmax, dur, q=0.25):
    """Geometric period grid: the transit phase drifts by at most q*dur over the baseline between periods."""
    pmax = min(pmax, span)  # at least two transits possible
    if pmax <= pmin:
        return np.array([])
    r = 1 + q * dur / span
    n = int(np.log(pmax / pmin) / np.log(r)) + 1
    return pmin * r ** np.arange(n)


def fold_numpy(corr, norm2, periods_cad, step_cad, min_ses):
    """Same semantics and the same int64 fixed-point positions as kf_fold_periods: lags i*step for
    i < ceil(P/step), positions lag + j P while <= n-1, sample = (pos + 1/2) >> SHIFT, a sample counts when
    norm2 > 0, MES = 0 when fewer than min_ses samples count."""
    n = len(corr)
    one, half = np.int64(1) << KF_SHIFT, np.int64(1) << (KF_SHIFT - 1)
    last = np.int64(n - 1) << KF_SHIFT
    sq = to_q(step_cad)
    out = np.zeros((len(periods_cad), 4))
    for i, P in enumerate(periods_cad):
        pq = to_q(P)
        nph = int((pq + sq - 1) // sq)
        lags = np.arange(nph, dtype=np.int64) * sq
        jmax = int((last - 0) // pq) + 1
        pos = lags[:, None] + pq * np.arange(jmax, dtype=np.int64)[None]
        inb = pos <= last
        idx = np.where(inb, (pos + half) >> KF_SHIFT, 0)
        c = np.where(inb, corr[idx], 0.0).sum(1)
        nn = np.where(inb, norm2[idx], 0.0)
        ns = (nn > 0).sum(1)
        den = nn.sum(1)
        mes = np.where((ns >= min_ses) & (den > 0), c / np.sqrt(np.maximum(den, 1e-300)), 0.0)
        a, b = int(np.argmax(mes)), int(np.argmin(mes))
        out[i] = (mes[a], lags[a] / float(one), mes[b], lags[b] / float(one))
    return out


def fold(corr, norm2, periods_cad, step_cad, min_ses=2):
    """Returns (n_periods, 4): max MES, its lag (cadences), min MES, its lag."""
    L = _lib()
    if L is None:
        return fold_numpy(corr.astype(np.float64), norm2.astype(np.float64), periods_cad, step_cad, min_ses)
    n = len(corr)
    npd = len(periods_cad)
    q = to_q(periods_cad)
    mx = np.zeros(npd, np.float32); mn = np.zeros(npd, np.float32)
    ml = np.zeros(npd, np.int64); nl = np.zeros(npd, np.int64)
    me = np.zeros(npd, np.float32); vf = np.zeros(npd, np.float32)
    rc = L.kf_fold_periods(np.ascontiguousarray(corr, np.float32), np.ascontiguousarray(norm2, np.float32), n, q, npd,
                           int(to_q(step_cad)), int(min_ses), mx, ml, mn, nl, me, vf, None, None)
    if rc != 0:
        raise RuntimeError('kf_fold_periods failed')
    return np.c_[mx, ml / float(1 << KF_SHIFT), mn, nl / float(1 << KF_SHIFT)]


def transit_positions(n, P, lag):
    pos = lag + P * np.arange(int(np.floor((n - 1 - lag) / P)) + 1)
    return np.floor(pos + 0.5).astype(np.int64)


def search_star(t, f, sig, beta_of_L, durs_h, cad_min, pmin=0.5, pmax=None, min_tr=2, q=0.25):
    """Search one light curve. beta_of_L: callable L -> correlated-noise factor (>= 1).
    Returns dict with the best periodic (MES) and single-event (SES) detections, real and flipped."""
    cad = cad_min / 1440.0
    t0, tg, d, w = to_grid(t, f, sig, cad)
    span = tg[-1] - tg[0]
    res = dict(n_grid=len(tg), span=span)
    best = dict(mes=0.0, mes_f=0.0, ses=0.0, ses_f=0.0)
    for Dh in durs_h:
        L = max(1, int(round(Dh / 24 / cad)))
        b = float(beta_of_L(L))
        C, N = box_stats(d, w, L, b)
        s = np.where(N > 0, C / np.sqrt(np.maximum(N, 1e-30)), 0.0)
        i, j = int(np.argmax(s)), int(np.argmin(s))
        if s[i] > best['ses']:
            best.update(ses=float(s[i]), ses_t0=float(tg[i]), ses_D=Dh, ses_dep=float(C[i] * b / N[i]))
        if -s[j] > best['ses_f']:
            best.update(ses_f=float(-s[j]), ses_t0_f=float(tg[j]), ses_D_f=Dh, ses_dep_f=float(-C[j] * b / N[j]))
        if pmax is None or span < 2 * pmin:
            continue
        P = period_grid(span, pmin, pmax, Dh / 24, q)
        if not len(P):
            continue
        step = max(L / 4.0, 0.5)
        out = fold(C, N, P / cad, step, min_tr)
        a, c = int(np.argmax(out[:, 0])), int(np.argmin(out[:, 2]))
        if out[a, 0] > best['mes']:
            idx = transit_positions(len(C), P[a] / cad, out[a, 1])
            best.update(mes=float(out[a, 0]), P=float(P[a]), t0=float(t0 + out[a, 1] * cad), D=Dh,
                        dep=float(C[idx].sum() * b / max(N[idx].sum(), 1e-30)), n_tr=int((N[idx] > 0).sum()),
                        ses_max_in=float(np.max(np.where(N[idx] > 0, C[idx] / np.sqrt(np.maximum(N[idx], 1e-30)), -np.inf))))
        if -out[c, 2] > best['mes_f']:
            idx = transit_positions(len(C), P[c] / cad, out[c, 3])
            best.update(mes_f=float(-out[c, 2]), P_f=float(P[c]), t0_f=float(t0 + out[c, 3] * cad), D_f=Dh,
                        dep_f=float(-C[idx].sum() * b / max(N[idx].sum(), 1e-30)), n_tr_f=int((N[idx] > 0).sum()),
                        ses_max_in_f=float(np.max(np.where(N[idx] > 0, -C[idx] / np.sqrt(np.maximum(N[idx], 1e-30)), -np.inf))))
    res.update(best)
    return res


def mes_at(t, f, sig, beta_of_L, P, t_c, Dh, cad_min, flip=False):
    """MES of a light curve at a given ephemeris with the search's own estimator (grid, box, beta, weights).
    Used for both the measured and the expected (noise-free model) SNR of injections, so completeness is
    binned on the statistic the search actually thresholds (MAI-2 job 19 finding 5)."""
    cad = cad_min / 1440.0
    t0, tg, d, w = to_grid(t, f, sig, cad)
    if flip:
        d = -d
    L = max(1, int(round(Dh / 24 / cad)))
    C, N = box_stats(d, w, L, float(beta_of_L(L)))
    if P is None or not np.isfinite(P):
        i = int(np.argmin(np.abs(tg - t_c)))
        return float(C[i] / np.sqrt(N[i])) if N[i] > 0 else 0.0, int(N[i] > 0)
    lag = ((t_c - t0) / cad) % (P / cad)
    idx = transit_positions(len(C), P / cad, lag)
    m = N[idx] > 0
    if not m.any():
        return 0.0, 0
    return float(C[idx][m].sum() / np.sqrt(N[idx][m].sum())), int(m.sum())
