"""ctypes binding of the C core (src/iodc.c). Only numpy is needed."""
import ctypes as C, os
import numpy as np

COMMON = ['velocity', 'tem_depth', 'iod_depth', 'wave_intercept', 'wave_slope', 'wave_curv',
          'cont_intercept', 'cont_slope', 'cont_curv']
VEL, TEM, IOD, W0, W1, W2, C0, C1, C2, LSF = range(10)
GAUSS, MULTIGAUSS, TABLE, HERMITE = range(4)
MAXLSF = 24
_d = C.POINTER(C.c_double)


class _Cfg(C.Structure):
    _fields_ = [('osample', C.c_int), ('halfwidth', C.c_int), ('lsf_kind', C.c_int), ('nlsf', C.c_int),
                ('ngauss', C.c_int), ('central', C.c_int), ('gpos', C.c_double * (MAXLSF + 1)), ('gsig', C.c_double * (MAXLSF + 1)),
                ('compat', C.c_int), ('hold', C.c_int), ('soft', C.c_double), ('natlas', C.c_int), ('awave', _d), ('aflux', _d)]


class _Chunk(C.Structure):
    _fields_ = [('npix', C.c_int), ('pad', C.c_int), ('wlo', C.c_double), ('whi', C.c_double), ('ntem', C.c_int), ('flux', _d), ('sw', _d), ('twave', _d), ('tflux', _d), ('lsftab', _d)]


class _Opt(C.Structure):
    _fields_ = [('maxiter', C.c_int), ('ftol', C.c_double), ('lam0', C.c_double)]


_lib = C.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libiodc.so'))


def _ptr(a, t=C.c_double):
    return None if a is None else a.ctypes.data_as(C.POINTER(t))


def _arr(a, shape=None, dtype=np.float64):
    if a is None:
        return None
    a = np.ascontiguousarray(a, dtype)
    return np.ascontiguousarray(np.broadcast_to(a, shape)) if shape is not None else a


class _KCfg(C.Structure):      # iodk_cfg of src/iodk_kernel.h
    _fields_ = [('os', C.c_int), ('hw', C.c_int), ('npix', C.c_int), ('pad', C.c_int), ('lsf_kind', C.c_int), ('nlsf', C.c_int),
                ('ngauss', C.c_int), ('central', C.c_int), ('gpos', C.c_double * (MAXLSF + 1)), ('gsig', C.c_double * (MAXLSF + 1)),
                ('maxiter', C.c_int), ('ftol', C.c_double), ('lam0', C.c_double)]


BACKEND = os.environ.get('IODC_BACKEND', 'cpu')   # 'cpu', 'emu' (CUDA source compiled for the CPU), 'cuda': the shared kernel; 'legacy': iodc.c
_klibs = {}


def klib(backend=None):
    b = backend or BACKEND
    if b not in _klibs:
        L = C.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'libiodk_{b}.so')); L.iodk_backend.restype = C.c_char_p; _klibs[b] = L
    return _klibs[b]


class Model:
    """Instrument model: atlas, sampling and LSF kind. `lsf` is one of
    ('gauss',), ('multigauss', positions, sigmas), ('table', nbasis), ('hermite', nparam)."""

    def __init__(self, atlas_wave, atlas_flux, lsf=('gauss',), osample=4, halfwidth=10, compat=False, hold=None):
        self._aw, self._af = _arr(atlas_wave), _arr(atlas_flux)
        c = self.cfg = _Cfg()
        if osample % 2:
            raise ValueError('osample must be even')
        c.osample, c.halfwidth, c.compat = osample, halfwidth, int(compat)
        c.hold = int(not compat if hold is None else hold)
        c.natlas, c.awave, c.aflux = len(self._aw), _ptr(self._aw), _ptr(self._af)
        self.lsf = lsf
        if lsf[0] == 'gauss':
            c.lsf_kind, c.nlsf = GAUSS, 1
        elif lsf[0] == 'multigauss':
            pos, sig = map(np.asarray, lsf[1:])
            c.lsf_kind, c.ngauss, c.central, c.nlsf = MULTIGAUSS, len(pos), len(pos) // 2, len(pos) - 1
            for i in range(len(pos)):
                c.gpos[i], c.gsig[i] = pos[i], sig[i]
        elif lsf[0] == 'table':
            c.lsf_kind, c.nlsf = TABLE, lsf[1]
        elif lsf[0] == 'hermite':
            c.lsf_kind, c.nlsf = HERMITE, lsf[1]
        else:
            raise ValueError(lsf[0])
        if c.nlsf > MAXLSF:
            raise ValueError('too many LSF parameters')
        self.nk = 2 * halfwidth * osample + 1
        self.x = np.arange(-halfwidth * osample, halfwidth * osample + 1) / osample

    @property
    def np(self):
        return LSF + self.cfg.nlsf

    def to_compat(self, p, window, npix=80, pad=10):
        """Parameters of a smooth-mode fit in pyodine's convention (its iodine window mean depends on the wavelengths).
        Exact: both conventions span the same spectra, only iod_depth and the continuum scale differ."""
        q = np.array(p, float); half = (npix + 2 * pad) // 2; m = self.cfg.osample // 2 / self.cfg.osample
        for i, r in enumerate(q):
            if not np.isfinite(r[0]): continue
            x = np.array([-half, half - 1.0]); xs = x + [-m, m]
            a, b = r[W0] + x * (r[W1] + x * r[W2]); f = np.searchsorted(self._aw, a, 'right') - 1; l = np.searchsorted(self._aw, b, 'left')
            mc = self._af[f:l + 1].mean(); a0 = window[i]
            mf = self._af[np.searchsorted(self._aw, a0[0] - .15, 'right') - 1:np.searchsorted(self._aw, a0[1] + .15, 'right') + 1].mean()
            d = r[IOD]; s = 1 - d + d * mc / mf
            r[IOD] = d * mc / (mf * s); r[C0:C2 + 1] *= s
        return q

    def lsf_eval(self, plsf, table=None, deriv=False):
        plsf = _arr(plsf); table = _arr(table)
        L = np.empty(self.nk); dL = np.empty((self.cfg.nlsf, self.nk)) if deriv else None
        if _lib.iodc_lsf(C.byref(self.cfg), _ptr(plsf), _ptr(table), _ptr(L), _ptr(dL)):
            raise ValueError('invalid LSF parameters')
        return (L, dL) if deriv else L

    def chunks(self, flux, sw=None, twave=None, tflux=None, pad=10, lsftab=None):
        return ChunkSet(self, flux, sw, twave, tflux, pad, lsftab)


class ChunkSet:
    """Equal-width chunks: flux, sw [n, npix]; template twave, tflux [n, ntem] or None."""

    def __init__(self, model, flux, sw=None, twave=None, tflux=None, pad=10, lsftab=None):
        self.model = model
        self.flux = _arr(np.atleast_2d(flux)); self.n, self.npix = self.flux.shape
        self.sw = np.array(np.broadcast_to(1.0 if sw is None else sw, self.flux.shape), dtype=float, order='C')  # own copy
        self.tw = None if twave is None else _arr(np.atleast_2d(twave))
        self.tf = None if tflux is None else _arr(np.atleast_2d(tflux))
        self.tab = None if lsftab is None else _arr(lsftab, (self.n, model.cfg.nlsf + 1, model.nk))
        self.pad = pad; self.window = None    # end wavelengths of the first starting model: they fix the atlas window
        self._c = (_Chunk * self.n)()
        for i in range(self.n):
            k = self._c[i]
            k.npix, k.pad = self.npix, pad
            k.flux, k.sw = _ptr(self.flux[i]), _ptr(self.sw[i])
            k.ntem = 0 if self.tw is None else self.tw.shape[1]
            if self.tw is not None:
                k.twave, k.tflux = _ptr(self.tw[i]), _ptr(self.tf[i])
            if self.tab is not None:
                k.lsftab = _ptr(self.tab[i])

    def _freeze(self, p):
        half = (self.npix + 2 * self.pad) // 2; m = self.model.cfg.osample // 2 / self.model.cfg.osample
        x = np.array([-half - m, half - 1 + m]); self.window = p[:, W0:W0 + 1] + x * (p[:, W1:W1 + 1] + x * p[:, W2:W2 + 1])
        for i in range(self.n):
            if np.isfinite(self.window[i]).all(): self._c[i].wlo, self._c[i].whi = self.window[i]

    def set_window(self, window):
        """Use the atlas windows of another fit of the same chunks (so that a refit sees the same model)."""
        self.window = np.array(window, float)
        for i in range(self.n):
            if np.isfinite(self.window[i]).all(): self._c[i].wlo, self._c[i].whi = self.window[i]

    def eval(self, p, jac=False, nthreads=0):
        m = self.model
        p = _arr(p, (self.n, m.np)); out = np.full((self.n, self.npix), np.nan); st = np.zeros(self.n, np.int32)
        J = np.full((self.n, self.npix, m.np), np.nan) if jac else None
        _lib.iodc_eval_many(C.byref(m.cfg), self._c, self.n, _ptr(p), _ptr(out), _ptr(J), self.npix, _ptr(st, C.c_int), nthreads)
        out[st > 0] = np.nan
        return (out, J, st) if jac else (out, st)

    def fit(self, p, vary, lo=None, hi=None, prior_mean=None, prior_isig=None, maxiter=200, ftol=1e-9, lam0=1e-3, soft=0.0,
            nthreads=0, cov=False, backend=None):
        """Fit all chunks. Returns a dict with p, err, chi2, neval, status, model (and cov)."""
        m = self.model; sh = (self.n, m.np)
        p = np.array(np.broadcast_to(p, sh), dtype=float, order='C')
        vary = _arr(vary, sh, np.uint8)
        lo, hi, pm, ps = (None if a is None else _arr(a, sh) for a in (lo, hi, prior_mean, prior_isig))
        if (pm is None) != (ps is None):
            raise ValueError('give both prior_mean and prior_isig')
        r = dict(err=np.zeros(sh), chi2=np.zeros(self.n), neval=np.zeros(self.n, np.int32), status=np.zeros(self.n, np.int32),
                 model=np.zeros((self.n, self.npix)))
        cv = np.zeros(sh + (m.np,)) if cov else None
        m.cfg.soft = soft
        opt = _Opt(maxiter, ftol, lam0)
        if self.window is None: self._freeze(p)
        be = backend or BACKEND
        kind = {'gauss': 0, 'multigauss': 1, 'table': 2}.get(m.lsf[0])
        if be != 'legacy' and not (m.cfg.compat or soft or cov or kind is None or (kind == 2 and m.cfg.nlsf) or self.tw is None):
            k = _KCfg(); k.os, k.hw, k.npix, k.pad, k.lsf_kind, k.nlsf = m.cfg.osample, m.cfg.halfwidth, self.npix, self.pad, kind, m.cfg.nlsf
            k.ngauss, k.central, k.maxiter, k.ftol, k.lam0 = m.cfg.ngauss, m.cfg.central, maxiter, ftol, lam0
            for i in range(MAXLSF + 1): k.gpos[i], k.gsig[i] = m.cfg.gpos[i], m.cfg.gsig[i]
            lo = np.full(sh, -np.inf) if lo is None else lo; hi = np.full(sh, np.inf) if hi is None else hi
            win = np.ascontiguousarray(np.where(np.isfinite(self.window), self.window, 0.0)); ltab = None if kind != 2 else np.ascontiguousarray(self.tab[:, 0, :])
            rc = klib(be).iodk_fit_many(C.byref(k), self.n, _ptr(m._aw), _ptr(m._af), len(m._aw), _ptr(self.flux), _ptr(self.sw), _ptr(self.tw), _ptr(self.tf),
                                        self.tw.shape[1], _ptr(win), _ptr(ltab), _ptr(p), _ptr(vary, C.c_ubyte), _ptr(lo), _ptr(hi), _ptr(pm), _ptr(ps),
                                        _ptr(r['err']), _ptr(r['chi2']), _ptr(r['neval'], C.c_int), _ptr(r['status'], C.c_int), _ptr(r['model']), nthreads)
            if rc < 0: raise RuntimeError(f'iodk_fit_many ({be}) failed: {rc}')
            r['p'] = p
            return r
        _lib.iodc_fit_many(C.byref(m.cfg), self._c, self.n, C.byref(opt), _ptr(p), _ptr(vary, C.c_ubyte), _ptr(lo), _ptr(hi),
                           _ptr(pm), _ptr(ps), _ptr(r['err']), _ptr(cv), _ptr(r['chi2']), _ptr(r['neval'], C.c_int),
                           _ptr(r['status'], C.c_int), _ptr(r['model']), self.npix, nthreads)
        m.cfg.soft = 0.0; bad = (r['status'] == 2) | (r['status'] == 3)
        p[bad] = np.nan
        r['p'] = p
        if cov:
            r['cov'] = cv
        return r

    def fit_best(self, starts, vary, lo=None, hi=None, coarse=(8, 1e-3), top=2, **k):
        """Race several starting points: a few iterations each, then full fits of the `top` best. For objectives with
        many local minima (the free 11-Gaussian LSF). starts: [nstart, nchunk, np]."""
        Q, X = [], []
        for p in starts:
            r = self.fit(p, vary, lo, hi, maxiter=coarse[0], ftol=coarse[1], **k)
            Q.append(np.where(np.isfinite(r['p']), r['p'], starts[0])); X.append(np.where(np.isfinite(r['chi2']), r['chi2'], np.inf))
        o = np.argsort(X, 0); Q = np.array(Q); best = None; i = np.arange(self.n)
        for j in range(min(top, len(starts))):
            r = self.fit(Q[o[j], i], vary, lo, hi, **k)
            if best is None: best = r; continue
            b = np.where(np.isfinite(r['chi2']), r['chi2'], np.inf) < np.where(np.isfinite(best['chi2']), best['chi2'], np.inf)
            for a in best: best[a][b] = r[a][b]
        return best


def mg_starts(p0, lo, hi, n, seed=1):
    """n starting points for the multi-Gaussian (or single-Gaussian) LSF; the first is p0."""
    rng = np.random.default_rng(seed); S = [p0]; L = slice(LSF, None)
    if p0.shape[1] > LSF + 1:
        a = p0.copy(); a[:, L] *= .5; b = p0.copy(); m = p0.shape[1] - LSF; x = np.arange(m) - (m - 1) / 2
        b[:, L] = np.exp(-(x / 1.9) ** 2); S += [a, b]
    else:
        for f in (2.5, 6.): a = p0.copy(); a[:, LSF] = f; S.append(a)
    while len(S) < n:
        p = p0.copy(); p[:, L] = lo[:, L] + (hi - lo)[:, L] * rng.uniform(.2, .8, p[:, L].shape); p[:, VEL] += rng.normal(0, 500, len(p)); S.append(p)
    return np.array(S[:n])
