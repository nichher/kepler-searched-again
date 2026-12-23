"""The star's own spectrum without the instrument blur ("template"), from exposures without iodine.

Usual recipe of the iodine method (Butler et al. 1996; pyodine, Heeren et al. 2023):
 1. a hot, fast-rotating star seen through the iodine cell the same night has no sharp lines of its own, so the fit gives the
    instrument profile (LSF) and the wavelengths of every piece of spectrum;
 2. the star's exposure without iodine is sharpened with that profile (Jansson's method, with pyodine's settings).
The template is improved later from the star's own iodine nights (iodc/template.py)."""
import numpy as np
from . import core, data, pipeline

ORDERS, WIDTH, NCHUNK, FIRST, OS, HALF = range(1, 14), 80, 48, 118, 10, 10      # 13 orders of 48 pieces; 10 template points per pixel; LSF half-width 10 px


def layout(wave, bvc, voff):
    """An empty (flux = 1) template on the pixel grid of an exposure."""
    o = np.repeat(np.array(list(ORDERS)), NCHUNK); p0 = np.tile(FIRST + WIDTH * np.arange(NCHUNK), len(ORDERS)); fine = np.arange(-(WIDTH // 2 + 9.5), WIDTH // 2 + 9.5 + .05, 1 / OS)
    x = p0[:, None] + WIDTH // 2 + fine; px = np.arange(wave.shape[1]); w = np.array([np.interp(a, px, wave[k]) for a, k in zip(x, o)]); mid = p0 + WIDTH // 2
    return data.Template(w0=wave[o, mid], w1=wave[o, mid + 1] - wave[o, mid], order=o, pix0=p0, bvc=float(bvc), voff=float(voff), wave=w, flux=np.ones_like(w)), x, fine


def hot_star_fit(obs, atlas, opt=None):
    """LSF parameters and wavelength line of every piece from a hot star seen through iodine. Uses the same model and limits as the velocity fit."""
    o = {**pipeline.DEFAULT, **(opt or {})}; tem = layout(obs.wave, 0, 0)[0]; ch = data.Chunks(obs, tem, dv=0.0); flux = ch.flux; med = np.median(flux, 1); cp = data.polyfit_rows(ch.pix, ch.cont); out = None
    m0, m1 = core.Model(*atlas, ('gauss',), osample=o['osample']), core.Model(*atlas, tuple(o['lsf']), osample=o['osample']); wv = data.polyfit_rows(ch.pix, ch.wave); fw = 4.0
    for m in (m0, m1):
        n = len(flux); p = np.zeros((n, m.np)); p[:, core.TEM] = 0; p[:, core.IOD] = 1; p[:, core.W0:core.W2] = wv; p[:, core.C0] = med; p[:, core.C1] = cp[:, 1] / cp[:, 0] * med
        ls = np.array([fw]) if m is m0 else pipeline.lsf_start(m, fw); p[:, core.LSF:] = ls; vary = np.ones(p.shape, bool); vary[:, [core.VEL, core.TEM, core.W2, core.C2]] = False
        lo, hi = np.full(p.shape, -np.inf), np.full(p.shape, np.inf); lo[:, core.IOD] = .1
        if m is m0: lo[:, core.LSF], hi[:, core.LSF] = 1.5, 8
        else: lo[:, core.LSF:], hi[:, core.LSF:] = ls - abs(ls) - .3, ls + abs(ls) + .3
        cs = core.ChunkSet(m, flux, np.sqrt(ch.good.astype(float)), tem.wave, tem.flux); r = pipeline._fit(cs, p, vary, lo, hi, flux, True, maxiter=200, ftol=1e-9)
        wv = np.stack([data.smooth_over_orders(r['p'][:, j], ch.order, ch.mid, 3) for j in (core.W0, core.W1)], 1); fw = float(np.nanmedian(r['p'][:, core.LSF])) if m is m0 else fw
    return dict(p=r['p'], wave=wv, model=m1, rms=np.nanstd(np.where(cs.sw > 0, r['model'] / flux - 1, np.nan), 1), iod=r['p'][:, core.IOD], fwhm=fw)


def lsf_curves(fit, x, smooth=5):
    """Normalised LSF of every piece on the grid x (pixels), averaged over neighbouring pieces of the order (running median, then mean)."""
    m = fit['model']; L = np.array([np.interp(x, m.x, m.lsf_eval(q[core.LSF:])) if np.isfinite(q).all() else np.full(len(x), np.nan) for q in fit['p']]); out = np.empty_like(L); n = NCHUNK
    for a in range(0, len(L), n):
        B = L[a:a + n]
        for i in range(n):
            s = B[max(0, i - smooth):i + smooth + 1]; out[a + i] = np.nanmedian(s, 0)
    out = np.clip(out, 0, None); return out / out.sum(1, keepdims=True)


def jansson(y, L, niter=1200, a=0.0, b=1.02, delta=0.2, tol=1e-6):
    """Row-by-row Jansson deconvolution with the re-blurred form and step used by pyodine."""
    n = y.shape[1]; h = L.shape[1] // 2; N = int(2 ** np.ceil(np.log2(n + 2 * h + 1))); K = np.fft.rfft(np.pad(L, ((0, 0), (0, N - L.shape[1]))), axis=1)
    conv = lambda z: np.fft.irfft(np.fft.rfft(z, N, axis=1) * K, N, axis=1)[:, h:h + n]
    y1 = conv(y); T = y1.copy(); live = np.arange(len(y)); chi = np.ones(len(y))
    for _ in range(niter):
        t = T + delta * (1 - np.abs(T - (a + b) / 2) * 2 / (b - a)) * (y1 - conv(conv(T))); c = np.std((y - t) ** 2, axis=1); T = t
        if (np.abs(chi / c - 1) < tol).all(): break
        chi = c
    return T


def make(hot, star, atlas, voff, opt=None):
    """hot: Obs of the hot star through iodine; star: Obs of the star without iodine, same night and set-up. Returns template, diagnostics."""
    fit = hot_star_fit(hot, atlas, opt); T, x, fine = layout(hot.wave, star.bvc, voff); pad = np.arange(-(HALF + 0.0), HALF + .05, 1 / OS)
    X = np.concatenate([x[:, :1] + np.arange(-HALF * OS, 0) / OS, x, x[:, -1:] + np.arange(1, HALF * OS + 1) / OS], 1); norm = star.flux / star.cont; px = np.arange(norm.shape[1])
    from scipy.interpolate import CubicSpline
    S = {k: CubicSpline(px, np.where(star.good[k], norm[k], np.interp(px, px[star.good[k]], norm[k][star.good[k]]))) for k in ORDERS}
    Y = np.array([S[k](np.clip(a, 0, px[-1])) for a, k in zip(X, T.order)]); L = lsf_curves(fit, pad); D = jansson(Y, L)[:, HALF * OS:-HALF * OS]
    w0, w1 = fit['wave'].T; bad = ~np.isfinite(D).all(1) | ~np.isfinite(w0); D[bad] = np.nan
    T = data.Template(w0=w0, w1=w1, order=T.order, pix0=T.pix0, bvc=T.bvc, voff=T.voff, wave=w0[:, None] + fine * w1[:, None], flux=np.clip(D, 0, 1.02))
    return T, dict(hot_rms=float(np.nanmedian(fit['rms'])), lsf_fwhm_px=fit['fwhm'], iodine_depth=float(np.nanmedian(fit['iod'])), unusable=int(bad.sum()))


def line_content(T):
    """Median scatter of the template flux within a piece: how much line structure there is to measure a velocity from.
    HD 9407 (G6.5) 0.09; the same star spun up to 20 km/s 0.04, to 40 km/s 0.025, to 80 km/s 0.01."""
    return float(np.nanmedian(np.nanstd(T.flux[T.ok], 1))) if T.ok.any() else 0.0


def save(path, T, **meta):
    import json, os
    np.savez_compressed(path + '.tmp.npz', meta=json.dumps(meta), **{k: getattr(T, k) for k in ('w0', 'w1', 'order', 'pix0', 'bvc', 'voff', 'wave')}, flux=T.flux.astype(np.float32)); os.replace(path + '.tmp.npz', path)


def load(path):
    import json
    z = np.load(path); T = data.Template(**{k: (z[k].astype(float) if z[k].ndim else float(z[k])) for k in ('w0', 'w1', 'bvc', 'voff', 'wave', 'flux')}, order=z['order'], pix0=z['pix0']); return T, json.loads(str(z['meta']))
