"""Joint multi-epoch template refinement (iterated residual feedback = van Cittert deconvolution with the full forward model).

For every epoch n and chunk c the fit leaves residuals r = data - model.  A template error dT gives
    r(pix) ~ cont(pix) * [LSF (*) (I2^d * td * dT/tmean)](pix),
so q = r / M_I2, with M_I2 the same model evaluated with a flat template, estimates the LSF-smoothed dT/tmean in the stellar
frame lam/D(v).  q of all epochs is stacked per order on a fine stellar-frame grid (weights M_I2^2/variance, clipped), and added
to the template; then all epochs are refit.  The correction is common to all epochs, and each epoch's residual is orthogonal
to dModel/dv at its own fitted velocity, so an epoch-dependent Doppler signal is not absorbed (tested by injection)."""
import numpy as np
from . import core, pipeline
CL = 299792458.0   # (module written by the Fable design agent of this project, 2026-12-22; this is the reference version; `correction` below does the stack in C and is what the pipeline uses)


def flat_model(model, tem, r, g):
    """Model of the chunks g with a flat template (iodine x continuum only)."""
    p = r['p'][g].copy(); cs = core.ChunkSet(model, r['flux'][g].astype(float), None, tem.wave[g], tem.flux[g]); cs._freeze(r['p'][g])   # same atlas window as the fit
    p[:, core.TEM] = 0.0
    return cs.eval(p)[0]


def correction_py(atlas, tem, R, lsf=None, good=None, osamp=4, clip=5.0, vmax=1500.0, exclude=None):
    """Stacked stellar-frame correction; returns dT [nchunk, ntem] in template units, and diagnostics."""
    model = core.Model(*atlas, tuple(lsf or pipeline.DEFAULT['lsf'])); N = len(R); nc, npx = R[0]['flux'].shape
    pix = np.arange(-(npx // 2), npx - npx // 2).astype(float); order = R[0]['order']
    V = np.array([r['vel'] - r['dv'] for r in R]); rvn = np.nanmedian(V, 1); off = np.nanmedian(V - rvn[:, None], 0)
    dT = np.zeros_like(tem.flux); tmean = np.nanmean(tem.flux, 1); rms = []
    Q = np.full((N, nc, npx), np.nan); Wt = np.zeros((N, nc, npx)); LS = np.full((N, nc, npx), np.nan)
    for n, r in enumerate(R):
        if exclude is not None and n in exclude: continue
        p = r['p']; ok = np.isfinite(p[:, 0]) & (np.abs(V[n] - rvn[n] - off) < vmax) & (np.abs(p[:, core.IOD] - 1) < .3) & (np.abs(p[:, core.TEM] - 1) < .4)
        if good is not None: ok &= good
        g = np.flatnonzero(ok)
        MI = flat_model(model, tem, r, g); fl = r['flux'][g].astype(float); res = fl - r['model'][g]
        td = np.clip(p[g, core.TEM], .7, 1.3)[:, None]
        with np.errstate(all='ignore'):
            Q[n, g] = res / MI / td; Wt[n, g] = np.where((r['sw'][g] > 0) & np.isfinite(MI) & (MI > 0), MI ** 2 / np.clip(fl, 1, None) * td ** 2, 0)
        lam = p[g, core.W0, None] + pix * (p[g, core.W1, None] + pix * p[g, core.W2, None]); b = p[g, core.VEL, None] / CL
        LS[n, g] = lam / np.sqrt((1 + b) / (1 - b))
    Wt[~np.isfinite(Q)] = 0
    for o in np.unique(order):
        s = np.flatnonzero(order == o); d = np.nanmedian(tem.w1[s]) / osamp
        lo, hi = np.nanmin(tem.wave[s]), np.nanmax(tem.wave[s]); G = lo + d * np.arange(int(np.ceil((hi + d - lo) / d)))   # (np.arange(lo, hi, d) rounds its step: 1e-8 A at the far end)
        A = np.full((N, len(G)), np.nan, np.float64); W = np.zeros((N, len(G)), np.float64)
        for n in range(N):
            for c in s:
                if not Wt[n, c].any(): continue
                x = LS[n, c]; i0, i1 = np.searchsorted(G, [x[0], x[-1]]); gg = G[i0:i1]
                A[n, i0:i1] = np.interp(gg, x, np.nan_to_num(Q[n, c])); W[n, i0:i1] = np.interp(gg, x, Wt[n, c])
        W[~np.isfinite(A)] = 0; Am = np.where(W > 0, A, np.nan)
        with np.errstate(all='ignore'):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                med = np.nanmedian(Am, 0); mad = 1.4826 * np.nanmedian(np.abs(Am - med), 0)
            W[np.abs(A - med) > clip * np.maximum(mad, 1e-4)] = 0
            sw = W.sum(0); m = np.where(sw > 0, (W * np.nan_to_num(A)).sum(0) / sw, 0.0)
        nin = N - (len(exclude) if exclude is not None else 0); cnt = (W > 0).sum(0); m[cnt < max(2, 0.3 * nin)] = 0
        rms.append(np.sqrt(np.mean(m[cnt > 0] ** 2)) if (cnt > 0).any() else 0)
        for c in s:
            if np.isfinite(tem.flux[c]).all(): dT[c] = np.interp(tem.wave[c], G, m, left=0, right=0) * tmean[c]
    return dT, float(np.sqrt(np.mean(np.square(rms))))


def refine(atlas, tem, fitfn, R=None, niter=3, gain=1.0, log=print, cb=None, **k):
    """fitfn(tem) -> R. Returns the refined template and the last fits."""
    R = fitfn(tem) if R is None else R
    for it in range(niter):
        dT, rms = correction(atlas, tem, R, **k); tem = tem.copy(flux=tem.flux + gain * dT); R = fitfn(tem)
        log(f'   template iteration {it + 1}: stacked stellar-frame correction rms {100 * rms:.3f}%')
        if cb: cb(it, tem, R)
    return tem, R


class Stack:
    """Residual maps of all epochs, ready to be stacked with any subset of epochs left out (C: iodc_stack)."""

    def __init__(self, atlas, tem, R, lsf=None, good=None, vmax=1500.0, osample=4):
        model = core.Model(*atlas, tuple(lsf or pipeline.DEFAULT['lsf']), osample=osample); N = len(R); nc, npx = R[0]['flux'].shape
        pix = np.arange(-(npx // 2), npx - npx // 2).astype(float); V = np.array([r['vel'] - r['dv'] for r in R])
        rvn = np.nanmedian(V, 1); off = np.nanmedian(V - rvn[:, None], 0)
        self.tem = tem; self.order = np.ascontiguousarray(R[0]['order'], np.int32); self.shape = (N, nc, npx)
        self.Q, self.W, self.L = np.zeros((N, nc, npx)), np.zeros((N, nc, npx)), np.zeros((N, nc, npx))
        for n, r in enumerate(R):
            p = r['p']; ok = np.isfinite(p[:, 0]) & (np.abs(V[n] - rvn[n] - off) < vmax) & (np.abs(p[:, core.IOD] - 1) < .3) & (np.abs(p[:, core.TEM] - 1) < .4)
            if good is not None: ok &= good
            g = np.flatnonzero(ok); MI = flat_model(model, tem, r, g); fl = r['flux'][g].astype(float); td = np.clip(p[g, core.TEM], .7, 1.3)[:, None]
            with np.errstate(all='ignore'):
                q = (fl - r['model'][g]) / MI / td; w = np.where((r['sw'][g] > 0) & np.isfinite(MI) & (MI > 0) & np.isfinite(q), MI ** 2 / np.clip(fl, 1, None) * td ** 2, 0)
            self.Q[n, g], self.W[n, g] = np.nan_to_num(q), w
            lam = p[g, core.W0, None] + pix * (p[g, core.W1, None] + pix * p[g, core.W2, None]); b = p[g, core.VEL, None] / CL
            self.L[n, g] = lam / np.sqrt((1 + b) / (1 - b))

    def solve(self, exclude=(), osamp=4, clip=5.0, nthreads=0):
        import ctypes as C
        t = self.tem; N, nc, npx = self.shape; use = np.ones(N, np.uint8); use[list(exclude)] = 0
        tw = np.ascontiguousarray(t.wave, float); tm = np.ascontiguousarray(np.mean(t.flux, 1), float); w1 = np.ascontiguousarray(t.w1, float)
        dT = np.zeros(tw.shape); rms = C.c_double(); P = core._ptr
        if core._lib.iodc_stack(N, nc, npx, tw.shape[1], P(self.order, C.c_int), P(w1), P(self.Q), P(self.W), P(self.L), P(use, C.c_ubyte), P(tw), P(tm), osamp,
                                C.c_double(clip), P(dT), C.byref(rms), nthreads):
            raise MemoryError('iodc_stack')
        return t.copy(flux=np.where(np.isfinite(t.flux), t.flux + dT, t.flux)), dT, rms.value


def correction(atlas, tem, R, lsf=None, good=None, exclude=None, **k):
    _, dT, rms = Stack(atlas, tem, R, lsf, good).solve(exclude or ()); return dT, rms
