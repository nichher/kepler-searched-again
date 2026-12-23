"""One observation -> chunk velocities. Two passes, as in pyodine: (0) single-Gaussian LSF to get wavelengths,
(1) the full LSF. Options are a plain dict so that every variant is one line in scripts/variants."""
import json, os
import numpy as np
from . import core, data

# One settings file for every backend (CPU, GPU): LSF set-up, weights, rejection, limits, starting-value grid, fit control.
SETTINGS = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'settings.json')))
MG_POS, MG_SIG = SETTINGS['lsf'][1], SETTINGS['lsf'][2]
DEFAULT = {k: (tuple(v) if k == 'lsf' else v) for k, v in SETTINGS.items() if not k.startswith('_')}
# keys: lsf_table: for ('table', n): array [nchunk, n+1, nk] or [n+1, nk]; lsf_prior: None or (mean, sigma) arrays;
# bounds: physical limits, dict(depth=.5, w0=.03, slope=.01); priors: Gaussian priors, never on the velocity;
# reject: NaN for chunks that end on a physical limit or did not converge; warm: refit after pixel rejection starts from the first solution.
QUANT = SETTINGS['_start_grid']    # starting values are rounded to this grid, so that they are the same bits on every machine


def quant(p):
    """Round starting values to a fixed grid (velocity, depths, wavelength terms, continuum relative, LSF)."""
    p = np.array(p, float); g = QUANT
    p[:, core.VEL] = np.round(p[:, core.VEL] / g['vel']) * g['vel']
    for j in (core.TEM, core.IOD): p[:, j] = np.round(p[:, j] / g['depth']) * g['depth']
    p[:, core.W0] = np.round(p[:, core.W0] / g['w0']) * g['w0']; p[:, core.W1] = np.round(p[:, core.W1] / g['w1']) * g['w1']
    for j in (core.C0, core.C1): p[:, j] = np.round(p[:, j] / g['cont']) * g['cont']
    p[:, core.LSF:] = np.round(p[:, core.LSF:] / g['lsf']) * g['lsf']
    return p


def pixel_weights(ch, kind):
    if kind == 'flat':
        w = np.ones_like(ch.flux)
    elif kind == 'photon':           # 1/err^2, with a floor so that no pixel counts for more than 1/(0.2% of continuum)^2
        med = np.median(ch.flux, 1, keepdims=True)
        w = 1 / (ch.err ** 2 + (0.002 * med) ** 2)
    else:
        raise ValueError(kind)
    return np.where(ch.good & np.isfinite(w), w, 0.0)


def lsf_start(model, fwhm):
    """Least-squares parameters of the model's LSF for a Gaussian of the given FWHM."""
    k = model.lsf[0]; n = model.cfg.nlsf
    if k == 'gauss': return np.array([fwhm])
    if k == 'hermite': return np.r_[fwhm / 2.3548, np.zeros(n - 1)]
    if k == 'table': return np.zeros(n)
    y = np.exp(-2.7725887222397812 * model.x ** 2 / fwhm ** 2); y /= y.sum()
    p = np.array(np.interp(np.abs(np.delete(model.lsf[1], n // 2)), [0, 5], [.8, .02])); lam = 1e-2
    L, J = model.lsf_eval(p, deriv=True); f = ((L - y) ** 2).sum()
    for _ in range(200):
        A = J @ J.T; d = np.linalg.solve(A + lam * np.diag(np.diag(A)) + 1e-9 * np.eye(n) * A.max(), -J @ (L - y))
        L1, J1 = model.lsf_eval(p + d, deriv=True); f1 = ((L1 - y) ** 2).sum()
        if f1 < f: p, L, J, f, lam = p + d, L1, J1, f1, lam * .3
        else: lam *= 4
        if lam > 1e8: break
    return p


def _fit(cs, p, vary, lo, hi, resid_flux, chau, warm=False, **k):
    p = quant(p); r = cs.fit(p, vary, lo, hi, **k); nrej = 0
    if chau:
        keep = data.chauvenet(np.where(np.isfinite(r['model']), r['model'] - resid_flux, 0.0)); bad = (~keep) & (cs.sw > 0)
        rows = np.flatnonzero(bad.any(1)); nrej = int(bad.sum())
        if len(rows):
            sw = np.where(keep, cs.sw, 0)[rows]
            c2 = core.ChunkSet(cs.model, cs.flux[rows], sw, None if cs.tw is None else cs.tw[rows], None if cs.tf is None else cs.tf[rows],
                               lsftab=None if cs.tab is None else cs.tab[rows])
            sub = {a: (b[rows] if isinstance(b, np.ndarray) and b.shape[:1] == (cs.n,) else b) for a, b in k.items()}
            ps = np.where(np.isfinite(r['p'][rows]), r['p'][rows], p[rows]) if warm else p[rows]
            c2.set_window(cs.window[rows]); s = c2.fit(ps, vary[rows], lo[rows], hi[rows], **sub)
            for a in s: r[a][rows] = s[a]
            cs.sw[rows] = sw
    r['nrej'] = nrej; r['nused'] = (cs.sw > 0).sum(1)
    return r


class Fitter:
    def __init__(self, atlas, tem, **opt):
        self.atlas, self.tem, self.opt = atlas, tem, {**DEFAULT, **opt}
        o = self.opt
        self.m0 = core.Model(*atlas, ('gauss',), osample=o['osample'])
        self.m1 = core.Model(*atlas, tuple(o['lsf']), osample=o['osample'])
        self._start = {}

    def __call__(self, obs, dv=None, vguess=0.0):
        """Returns a dict of per-chunk arrays (NaN where the chunk is not usable)."""
        o, tem = self.opt, self.tem
        ch = data.Chunks(obs, tem, dv=dv); g = np.flatnonzero(ch.ok); n = len(g)
        w = pixel_weights(ch, o['weights'])[g]; sw = np.sqrt(w); flux = ch.flux[g]
        vel0 = ch.dv + vguess
        wave = np.full((ch.n, 2), np.nan); wave[g] = data.polyfit_rows(ch.pix, ch.wave[g])
        if o['wave_smooth_start']:
            wave = np.stack([data.smooth_over_orders(wave[:, j], ch.order, ch.mid, 3, ch.ok) for j in range(2)], 1)
        cp = data.polyfit_rows(ch.pix, ch.cont[g]); med = np.median(flux, 1)
        def start(m, lsf):
            p = np.zeros((n, m.np)); p[:, core.VEL] = vel0; p[:, core.TEM] = p[:, core.IOD] = 1
            p[:, core.W0:core.W2] = wave[g]; p[:, core.C0] = med; p[:, core.C1] = cp[:, 1] / cp[:, 0] * med
            p[:, core.LSF:] = lsf
            lo, hi = np.full(p.shape, -np.inf), np.full(p.shape, np.inf); lo[:, core.IOD] = 0.1
            vary = np.ones(p.shape, bool); vary[:, core.W2] = o['wave_quad']; vary[:, core.C2] = o['cont_quad']
            vary[:, core.TEM] = o['free_tem']; vary[:, core.IOD] = o['free_iod']
            return p, vary, lo, hi
        def limit(p, lo, hi, wv):
            b = o['bounds']
            if b:
                for j in (core.TEM, core.IOD): lo[:, j], hi[:, j] = 1 - b['depth'], 1 + b['depth']
                lo[:, core.W0], hi[:, core.W0] = wv[:, 0] - b['w0'], wv[:, 0] + b['w0']
                lo[:, core.W1], hi[:, core.W1] = wv[:, 1] * (1 - b['slope']), wv[:, 1] * (1 + b['slope'])
        def prior(p, wv, s2, tem_c=1.0, iod_c=1.0, lsf=None):
            """prior mean and inverse sigma in units of sqrt(chi2 per degree of freedom)"""
            q = o['priors']; pm, ps = np.zeros(p.shape), np.zeros(p.shape)
            if q:
                for j, k, c in ((core.TEM, 'tem', tem_c), (core.IOD, 'iod', iod_c)):
                    if q.get(k): pm[:, j], ps[:, j] = c, 1 / q[k]
                if q.get('w0'): pm[:, core.W0], ps[:, core.W0] = wv[:, 0], 1 / q['w0']
                if q.get('slope'): pm[:, core.W1], ps[:, core.W1] = wv[:, 1], 1 / (q['slope'] * wv[:, 1])
            if lsf is not None: pm[:, core.LSF:], ps[:, core.LSF:] = lsf[0], 1 / lsf[1]
            if not ps.any(): return {}
            return dict(prior_mean=pm, prior_isig=ps * np.sqrt(np.where(np.isfinite(s2) & (s2 > 0), s2, np.nanmedian(s2)))[:, None])
        # pass 0
        p, vary, lo, hi = start(self.m0, 4.0); lo[:, core.LSF], hi[:, core.LSF] = 1.5, 8.0
        limit(p, lo, hi, wave[g])
        cs = core.ChunkSet(self.m0, flux, sw, tem.wave[g], tem.flux[g])
        r0 = _fit(cs, p, vary, lo, hi, flux, o['chauvenet'], warm=o['warm'], nthreads=o['nthreads'], maxiter=o['maxiter'], ftol=o['ftol'])
        q = r0['p']; md = np.nanmedian(q, 0); self.r0 = r0
        # pass 1
        wv = np.full((ch.n, 2), np.nan); wv[g] = q[:, core.W0:core.W2]
        wv = np.stack([data.smooth_over_orders(wv[:, j], ch.order, ch.mid, 3, ch.ok) for j in range(2)], 1)[g]
        key = round(float(md[core.LSF]), 2)
        if key not in self._start: self._start[key] = lsf_start(self.m1, key)
        ls = self._start[key]
        p, vary, lo, hi = start(self.m1, ls)
        for j in (core.VEL, core.TEM, core.IOD): p[:, j] = md[j]
        if not o['free_tem']: p[:, core.TEM] = 1
        if not o['free_iod']: p[:, core.IOD] = 1
        p[:, core.W0:core.W2] = wv
        ok = np.isfinite(q[:, core.C0]); p[ok, core.C0], p[ok, core.C1] = q[ok, core.C0], q[ok, core.C1]
        if self.m1.lsf[0] == 'multigauss':
            lo[:, core.LSF:], hi[:, core.LSF:] = ls - abs(ls) - .3, ls + abs(ls) + .3
        elif self.m1.lsf[0] == 'hermite':
            lo[:, core.LSF], hi[:, core.LSF] = .6, 3.5; lo[:, core.LSF + 1:], hi[:, core.LSF + 1:] = -.5, .5
        tab = o['lsf_table']
        if tab is not None: tab = tab[g] if np.ndim(tab) == 3 else tab
        lp = None
        if o['lsf_prior'] is not None:
            nl = self.m1.cfg.nlsf; lp = tuple(np.broadcast_to(a, (ch.n, nl))[g] for a in o['lsf_prior'])
            p[:, core.LSF:] = np.where(np.isfinite(lp[0]), lp[0], p[:, core.LSF:])
        s2 = r0['chi2'] / np.maximum(r0['nused'] - 8, 1); limit(p, lo, hi, wv)
        kw = prior(p, wv, s2, md[core.TEM], md[core.IOD], lp)
        cs = core.ChunkSet(self.m1, flux, sw, tem.wave[g], tem.flux[g], lsftab=tab)
        r = _fit(cs, p, vary, lo, hi, flux, o['chauvenet'], warm=o['warm'], nthreads=o['nthreads'], maxiter=o['maxiter'], ftol=o['ftol'], **kw)
        if o['reject']:
            q = r['p']; bad = (r['status'] > 1) | ~np.isfinite(r['err'][:, 0])
            for j in (core.TEM, core.IOD, core.W0, core.W1): bad |= (q[:, j] <= lo[:, j]) | (q[:, j] >= hi[:, j])
            q[bad, core.VEL] = np.nan; self.nbad = int(bad.sum())
        out = {'dv': ch.dv, 'jd': obs.jd, 'nrej': r['nrej'], 'v0': q[:, 0]}
        for k, a in dict(p=r['p'], err=r['err'], chi2=r['chi2'], nused=r['nused'], neval=r['neval'], status=r['status'],
                         med=med, model=r['model'], flux=flux, sw=cs.sw).items():
            z = np.full((ch.n,) + a.shape[1:], np.nan); z[g] = a; out[k] = z
        out['vel'], out['verr'] = out['p'][:, 0], out['err'][:, 0]
        out['order'], out['mid'] = ch.order, ch.mid
        return out
