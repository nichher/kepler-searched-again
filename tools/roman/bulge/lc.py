"""Light-curve cleaning and empirical noise for the Roman bulge pipeline.

  normalise   flux / per-star median
  ensemble    per-frame common mode = median of the normalised fluxes of the quieter half of the stars
              (zero point / transparency / PSF-model residual shared by all stars); divided out
  detrend     per star, running median over `win` days (default 1 d, > 2x the longest trial duration) inside
              each segment (gap > `gap` d); segments shorter than `win` get a robust straight line instead
  noise       sigma_i = robust rms of the residuals (per star, scaled frame-by-frame by the formal error's
              variation); never the formal error itself (MAI-2 job 19 finding 4: the formal errors were 3-6x
              too small on the 1054 cutout)
  beta(L)     correlated-noise factor on the time scale of L cadences: robust rms of L-point bin means
              divided by sigma / sqrt(L) (Pont et al. 2006 time-averaging), floor 1; bins must be full
"""
import numpy as np


def rsd(x, axis=None):
    med = np.nanmedian(x, axis=axis, keepdims=axis is not None)
    return 1.4826 * np.nanmedian(np.abs(x - med), axis=axis)


def ensemble(f, frac=0.5):
    """f: (nstar, nframe) normalised fluxes. Returns the common mode (nframe,)."""
    s = rsd(f, 1)
    q = np.isfinite(s) & (np.isfinite(f).mean(1) > 0.8)
    if q.sum() >= 10:
        q &= s <= np.nanpercentile(s[q], 100 * frac)
    return np.nanmedian(f[q], 0) if q.any() else np.ones(f.shape[1])


def segments(t, gap):
    o = np.argsort(t)
    br = np.nonzero(np.diff(t[o]) > gap)[0]
    lab = np.zeros(len(t), int)
    lab[o] = np.r_[0, np.cumsum(np.isin(np.arange(len(t) - 1), br))]
    return lab


def detrend(t, y, win=1.0, gap=0.5, line=True):
    """Running median (window win days) per segment; robust line for short segments. Returns the trend."""
    tr = np.full_like(y, np.nan)
    for s in np.unique(segments(t, gap)):
        m = np.nonzero(segments(t, gap) == s)[0]
        tt, yy = t[m], y[m]
        ok = np.isfinite(yy)
        if ok.sum() < 3:
            continue
        if not line and tt.max() - tt.min() < win:
            tr[m] = np.nanmedian(yy)
        elif tt.max() - tt.min() < win:
            # robust straight line (two iterations of 3-sigma clipping)
            k = ok.copy()
            for _ in range(3):
                c = np.polyfit(tt[k] - tt.mean(), yy[k], 1)
                r = yy - np.polyval(c, tt - tt.mean())
                k = ok & (np.abs(r) < 3 * max(rsd(r[ok]), 1e-12))
            tr[m] = np.polyval(c, tt - tt.mean())
        else:
            lo = np.searchsorted(tt, tt - win / 2)
            hi = np.searchsorted(tt, tt + win / 2)
            for i in range(len(tt)):
                v = yy[lo[i]:hi[i]]
                tr[m[i]] = np.nanmedian(v)
    return tr


def beta(res, L, min_bins=4):
    """Correlated-noise factor of a residual series on an L-sample scale (consecutive samples, gaps removed)."""
    r = res[np.isfinite(res)]
    s = rsd(r)
    if L <= 1 or not np.isfinite(s) or s <= 0:
        return 1.0
    nb = len(r) // L
    if nb < min_bins:
        return 1.0
    b = r[:nb * L].reshape(nb, L).mean(1)
    return float(max(1.0, rsd(b) / (s / np.sqrt(L))))


def beta_func(res, t=None, cad=None, max_gap=1.5):
    """Callable L -> beta, using only runs of consecutive cadences (no gap > max_gap cadences inside a bin)."""
    if t is not None and cad:
        o = np.argsort(t)
        br = np.r_[0, np.nonzero(np.diff(t[o]) > max_gap * cad)[0] + 1, len(t)]
        runs = [res[o][a:b] for a, b in zip(br[:-1], br[1:])]
    else:
        runs = [res]
    cache = {}

    def f(L):
        if L not in cache:
            vals = []
            pieces = [r for r in runs if len(r) >= L]
            if pieces and L > 1:
                b = np.concatenate([r[:len(r) // L * L].reshape(-1, L).mean(1) for r in pieces])
                s = rsd(np.concatenate(runs))
                if len(b) >= 4 and s > 0:
                    vals.append(rsd(b) / (s / np.sqrt(L)))
            if vals:
                cache[L] = float(max(1.0, vals[0]))
            else:
                # not measurable on this scale (bursty cadence, short runs): use the largest measurable
                # scale below L (beta grows with L for red noise, so this is a lower bound; flagged)
                Lm = max([len(r) for r in runs] + [1])
                cache[L] = f(min(Lm, L - 1)) if 1 < min(Lm, L - 1) < L else 1.0
        return cache[L]
    return f


def clean(t, F, eF, win=1.0, gap=0.5, line=True):
    """F, eF: (nstar, nframe) fluxes and formal errors. Returns dict with f (detrended, normalised), sig
    (empirical per-point sigma), rms, common mode."""
    med = np.nanmedian(F, 1)
    f = F / med[:, None]
    cm = ensemble(f)
    f = f / cm[None]
    ef = eF / np.abs(med[:, None]) / np.abs(cm[None])
    out = np.full_like(f, np.nan)
    for i in range(len(f)):
        tr = detrend(t, f[i], win, gap, line)
        out[i] = f[i] / tr
    rms = rsd(out - 1, 1)
    scale = ef / np.nanmedian(ef, 1)[:, None]
    sig = rms[:, None] * np.where(np.isfinite(scale), scale, np.nan)
    return dict(f=out, sig=sig, rms=rms, common_mode=cm, formal_over_empirical=np.nanmedian(ef, 1) / rms)
