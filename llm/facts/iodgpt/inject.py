"""Injection tests: make spectra with a known velocity, run the normal pipeline, compare.

synthetic(): model spectra from the star's stitched template x the atlas with a chosen, smoothly varying LSF, on the
  wavelength solution and flux level of a real observation, with photon noise.
real(): an observed iodine-free spectrum, shifted, times an observed iodine spectrum of a featureless B star.
  Independent of our atlas and of any LSF model; not exact, because a product of two blurred spectra is not a blurred
  product, and the pixels are interpolated once."""
import numpy as np
from . import core, data
CL = data.CL


def doppler(v):
    b = v / CL; return np.sqrt((1 + b) / (1 - b))


def window_mean(atlas, p, npix=80, pad=10, osample=4):
    """Mean of the atlas over the window that the model normalises by (smooth mode, see atlas_window in iodc.c), per chunk."""
    half = (npix + 2 * pad) // 2; m = osample // 2 / osample; x = np.array([-half - m, half - 1 + m]); w, f = atlas; out = []
    for q in p:
        a, b = q[core.W0] + x * (q[core.W1] + x * q[core.W2]); i, j = np.searchsorted(w, [a - .15, b + .15], 'right') - 1; out.append(f[max(i, 0):min(j + 1, len(w) - 1) + 1].mean())
    return np.array(out)


def stitch(tem):
    """{template order: (wave, flux)}: chunk templates of one order joined on a uniform grid, continuum near 1."""
    out = {}
    for o in np.unique(tem.order):
        s = [i for i in np.flatnonzero(tem.order == o) if tem.ok[i]]; h = np.median([np.median(np.diff(tem.wave[i])) for i in s])
        a, b = min(tem.wave[i][0] for i in s), max(tem.wave[i][-1] for i in s); w = np.arange(a, b, h); num, den = np.zeros_like(w), np.zeros_like(w)
        for i in s:
            W, F = tem.wave[i], tem.flux[i]; t = np.minimum(np.arange(len(W)), np.arange(len(W))[::-1]) / 100.0; k = np.clip(t, 0, 1) ** 2 + 1e-6
            j = slice(*np.searchsorted(w, [W[0], W[-1]])); num[j] += np.interp(w[j], W, F * k); den[j] += np.interp(w[j], W, k)
        out[int(o)] = (w, np.where(den > 0, num / np.maximum(den, 1e-30), 1.0))
    return out


def smooth_lsf(order, x, seed=0, night=0.0):
    """A plausible HIRES-like LSF field: Hermite (sigma, h3, h4) varying smoothly along and across orders. `night` scales
    an extra night-dependent offset."""
    r = np.random.default_rng(seed); u, t = (order - 7) / 7.0, (x - 2038) / 2038.0; n = r.normal(0, 1, 3) * night
    return np.stack([1.65 + .10 * t ** 2 + .05 * u + .05 * n[0], .02 * t + .015 * u + .02 * n[1], .012 - .01 * t ** 2 + .008 * n[2]], -1)


def synthetic(obs, tem, atlas, v, dv, snr, seed=0, lsf_seed=0, night=0.0, stitched=None, iod_depth=1.0, width=80):
    """Observation with total Doppler velocity dv + v relative to the template. snr per pixel at the continuum (None: no noise)."""
    st = stitched or stitch(tem); oc = data.order_correction(obs, tem); model = core.Model(*atlas, ('hermite', 3))
    no, npx = obs.wave.shape; F = np.full((no, npx), np.nan); D = doppler(v + dv); x = np.arange(width) - width // 2.0; pad = 10
    C, P, TW, TF, idx = [], [], [], [], []; nt = 1100
    for o, (w, f) in st.items():
        q = o + oc
        for s in range(pad, npx - width - pad, width):
            c = np.polynomial.polynomial.polyfit(x, obs.wave[q, s:s + width], 2); a, b = (c[0] + (x[0] - 12) * c[1]) / D, (c[0] + (x[-1] + 12) * c[1]) / D
            if a < w[0] or b > w[-1] or c[0] < atlas[0][0] + 3 or c[0] > atlas[0][-1] - 3: continue
            g = np.linspace(a, b, nt); tf = np.interp(g, w, f); tw = g
            P.append(np.r_[v + dv, tf.mean() * 0 + 1, iod_depth, c, 1, 0, 0, smooth_lsf(q, s + width / 2, lsf_seed, night)]); TW.append(tw); TF.append(tf); idx.append((q, s))
    P = np.array(P); cs = core.ChunkSet(model, np.ones((len(P), width)), None, np.array(TW), np.array(TF), pad=pad); m, bad = cs.eval(P)
    # undo the per-block normalisation of template and iodine so that neighbouring blocks join
    if iod_depth != 1: raise NotImplementedError('joining blocks needs iod_depth = 1')
    am = window_mean(atlas, P, width, pad)
    for k, (q, s) in enumerate(idx):
        F[q, s:s + width] = m[k] * np.mean(TF[k]) * am[k] if bad[k] == 0 else np.nan
    cont = obs.cont / np.nanmedian(obs.cont); rng = np.random.default_rng(seed)
    if snr:
        n = snr ** 2 * cont; fl = F * n; er = np.sqrt(np.maximum(fl, 1) + 9); fl = fl + rng.normal(0, 1, fl.shape) * er
    else:
        fl, er = F * 1e6 * cont, np.full(F.shape, 1e3)
    miss = ~np.isfinite(fl); fl[miss] = np.nan; er[miss] = np.nan
    r = data.Obs.from_arrays(np.where(miss, 0, fl), np.where(miss, 1, er), obs.wave.copy(), obs.jd, tem.bvc - dv); r.vtrue = v
    return r


def real(star, bstar, v, dv, bvc_tem, snr=None, seed=0):
    """star, bstar: Obs of the same set-up (iodine-free star; B star through iodine)."""
    F = np.full_like(star.flux, np.nan); from scipy.interpolate import CubicSpline
    D = doppler(v + dv); n = star.flux / star.cont
    for o in range(len(F)):
        F[o] = CubicSpline(star.wave[o] * D, n[o], extrapolate=False)(star.wave[o])
        F[o] *= np.interp(star.wave[o], bstar.wave[o], bstar.flux[o] / bstar.cont[o])
    cont = star.cont / np.median(star.cont); s = snr or 1000.; fl = F * s ** 2 * cont; er = np.sqrt(np.maximum(fl, 1)); rng = np.random.default_rng(seed)
    if snr: fl = fl + rng.normal(0, 1, fl.shape) * er
    miss = ~np.isfinite(fl); r = data.Obs.from_arrays(np.where(miss, 0, fl), np.where(miss, 1, er), star.wave.copy(), star.jd, bvc_tem - dv); r.vtrue = v
    return r


def recovered(R, comb=None):
    """Combined velocities of fits R minus the placement velocity."""
    from . import combine
    V = np.array([r['vel'] - r['dv'] for r in R]); return combine.chunk_series(V, None, **(comb or {}))[:2]


def slope(vt, vm):
    A = np.stack([vt - vt.mean(), np.ones_like(vt)], 1); c, *_ = np.linalg.lstsq(A, vm, rcond=None); r = vm - A @ c
    return c[0], np.sqrt(r @ r / max(len(vt) - 2, 1) / (A[:, 0] @ A[:, 0])), r
