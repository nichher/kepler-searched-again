"""Night spectra -> velocities: the version 2 method (iodc/v2.py: chain_obs) for any list of nights, restartable, with everything
the report needs. Same steps in the same order; tests/test_run.py checks that the velocities are identical."""
import os, pickle
import numpy as np
from . import activity, combine, core, pipeline, rules, shift, template

LIGHT = ('p', 'err', 'chi2', 'nused', 'vel', 'verr', 'dv', 'order', 'mid', 'jd')
KEEP = LIGHT + ('model', 'flux', 'sw', 'status')


def _keep(path, fn):
    if path and os.path.exists(path): return pickle.load(open(path, 'rb'))
    r = fn()
    if path:
        with open(path + '.tmp', 'wb') as f: pickle.dump(r, f, protocol=4)
        os.replace(path + '.tmp', path)
    return r


def _slim(r): return {k: (r[k].astype(np.float32) if k in ('model', 'flux', 'sw') else r[k]) for k in KEEP if k in r}


def chain(O, tem, atlas, niter=2, cache=None, log=print, nthreads=1, start=None, **opt):
    """niter rounds of template improvement; every night is measured with a template made without it. start: where the fit of each night begins, m/s against
    the expected velocity (starts(); None: at zero).
    With fewer than 4 nights the template is not improved. Returns one light result per night (chunk arrays), and the full template."""
    dates = [getattr(o, 'date', o.night) for o in O]; nd = len(set(dates))
    if nd < 4 and niter: log(f'only {nd} nights: the template is used as it is, without improvement'); niter = 0
    if cache:
        os.makedirs(cache, exist_ok=True); done = os.path.join(cache, 'template.pkl')
        if os.path.exists(done) and all(os.path.exists(os.path.join(cache, f'final_{o.night}.pkl')) for o in O): return [_keep(os.path.join(cache, f'final_{o.night}.pkl'), None) for o in O], _keep(done, None)
    f = lambda name: os.path.join(cache, name + '.pkl') if cache else None
    place = [None if start is None or not start[i] else tem.bvc - o.bvc + start[i] for i, o in enumerate(O)]      # the pieces are cut out where the lines are
    T = tem; loo = [tem.flux.copy() for _ in O] if niter else [tem.flux] * len(O)
    for k in range(1, niter + 1):
        F = pipeline.Fitter(atlas, T, nthreads=nthreads, **opt); R = []
        for i, o in enumerate(O): R.append(_keep(f(f'round{k}_{o.night}'), lambda: _slim(F(o, dv=place[i])))); log(f'round {k} of {niter}: night {i + 1} of {len(O)}') if (i + 1) % 10 == 0 or i + 1 == len(O) else None
        S = template.Stack(atlas, T, R, lsf=opt.get('lsf')); full = S.solve(())[0].flux
        for g in sorted(set(dates)):      # everything taken on the night being measured is left out
            i = {j for j, d in enumerate(dates) if d == g}; dT = S.solve(i)[0].flux - T.flux
            for j in i: loo[j] += dT
        T = tem.copy(flux=full); del S, R
    out = []
    for i, o in enumerate(O):
        def last():
            Ti = tem.copy(flux=loo[i]); r = pipeline.Fitter(atlas, Ti, nthreads=nthreads, **opt)(o, dv=place[i]); s = {k: r[k] for k in LIGHT if k in r}
            s['rms'] = np.nanstd(np.where(r['sw'] > 0, r['flux'] / r['model'] - 1, np.nan), 1); s['photon'] = _photon(o, r, Ti); s.update(activity.line_width(r, Ti, atlas, opt)); return s
        out.append(_keep(f(f'final_{o.night}'), last))
    if cache: _keep(f('template'), lambda: T)
    if cache:      # the passes in between are only needed for a restart
        for g in os.listdir(cache):
            if g.startswith('round'): os.remove(os.path.join(cache, g))
    return out, T


def search(O, tem, atlas):
    """Looks for the star's lines in every spectrum over a wide range of velocities (iodc/shift.py); the answer is kept as o.search."""
    S = shift.Search(atlas, tem)
    for o in O: o.search = S(o)


def starts(O):
    """Where the fit begins: the frozen fit always at zero, `next` at the peak of the search if that is clear and far away."""
    return None if rules.frozen() else [o.search['shift'] if o.search['clear'] and abs(o.search['shift']) > shift.FAR else 0.0 for o in O]


def moved(R, O, tem):
    """Where each fit began, m/s against the expected velocity (0 for a start at zero)."""
    return np.array([r['dv'] - (tem.bvc - o.bvc) for r, o in zip(R, O)])


def lost(R, O, tem):
    """True where the fitted velocity cannot be trusted: the lines are not seen, two stars are seen, or the fit ended somewhere else."""
    import warnings
    with warnings.catch_warnings(): warnings.simplefilter('ignore'); v = np.array([np.nanmedian(r['vel'] - r['dv']) for r in R]) + moved(R, O, tem)
    return np.array([not o.search['clear'] or np.isfinite(x) and abs(x - o.search['shift']) > shift.AGREE for o, x in zip(O, v)], bool)


def _photon(o, r, tem):
    """Expected photon noise / actual residual, per piece: verr times this is the error from photons alone."""
    from . import data
    ch = data.Chunks(o, tem, dv=r['dv']); u = r['sw'] > 0
    with np.errstate(all='ignore'): return np.sqrt(np.nansum(np.where(u, ch.err ** 2, np.nan), 1) / np.nansum(np.where(u, (r['flux'] - r['model']) ** 2, np.nan), 1))


def halves(V, n=40, seed=0):
    """Scatter of (first half - second half of the pieces) / 2 over nights: what the pieces themselves say about the error. Per-night velocity
    changes cancel, so planets and starspots do not enter."""
    rng = np.random.default_rng(seed); h = []
    for _ in range(n):
        g = rng.random(V.shape[1]) < .5; a = combine.chunk_series(np.where(g, V, np.nan), None)[0]; b = combine.chunk_series(np.where(g, np.nan, V), None)[0]; h.append(np.nanstd(a - b, ddof=1) / 2)
    return float(np.sqrt(np.mean(np.square(h))))


def _bary(jd, vel, voff, star):
    if star.get('invented'):      # the bundled example: no space motion, so astropy's built-in ephemeris is enough and nothing is downloaded
        from astropy.time import Time
        from astropy.coordinates import SkyCoord, EarthLocation
        import astropy.units as u
        k = EarthLocation.from_geodetic(-155.4717 * u.deg, 19.8263 * u.deg, 4145 * u.m); c = SkyCoord(star['ra'] * u.deg, star['dec'] * u.deg); t = Time(jd, format='jd', scale='utc', location=k)
        b = vel / combine.CL; z = np.sqrt((1 + b) / (1 - b)) * (1 + voff / combine.CL); w = c.radial_velocity_correction('barycentric', obstime=t).to(u.m / u.s).value; return ((z * (1 + w / combine.CL)) - 1) * combine.CL, (t.tdb + t.light_travel_time(c)).jd
    return combine.bary(jd, vel, voff, dict(star_ra=star['ra'], star_dec=star['dec'], star_pmra=star['pmra'], star_pmdec=star['pmdec'], star_rv0=star['rv0'], parallax=star['parallax']))


MIN_SHARE = 300 / 624      # a night needs this share of the pieces to give a velocity (300 of the 624 HIRES pieces, the version 2 rule)


MAX_SPREAD = 10      # pieces that disagree this many times more than is usual for the star do not measure a velocity


def spread(V, off):
    """Scatter of the pieces of every row about their own median, after the offsets of the pieces."""
    with np.errstate(all='ignore'): D = V - off; return combine.robust_sd(D, 1)


def halves3(V, n=20, seed=0):
    """As halves(), in the form of version 3 (mean over the draws, one degree of freedom taken off)."""
    rng = np.random.default_rng(seed); h = []
    for _ in range(n):
        g = rng.random(V.shape[1]) < .5; a = combine.chunk_series(np.where(g, V, np.nan), None)[0]; b = combine.chunk_series(np.where(g, np.nan, V), None)[0]; h.append(np.nanstd(a - b, ddof=1) / 2)
    return float(np.mean(h))


def air_scale(lam):
    """lambda dn/dlambda of standard air (Edlen 1966) at lam (A). The fit applies the Doppler factor to air wavelengths, but it acts on vacuum
    wavelengths, so fitted shifts are too large by about 1.1e-5 of their value: multiply them by 1 + air_scale."""
    def n(l): s2 = (1e4 / l) ** 2; return 1 + 1e-8 * (8342.13 + 2406030 / (130 - s2) + 15997 / (38.9 - s2))
    return lam * (n(lam + 0.5) - n(lam - 0.5))


FLOOR = 1.0      # m/s added to every error in version 3 (quadrature): from the steady tuning stars, includes the jitter of quiet stars


def velocities(R, O, tem, star, base='v3.0', drop_torn=True, lost=None):
    """Velocities with errors. Version 3: err = sqrt((s formal)^2 + 1^2) m/s, where s (1 to 3) makes the median formal error equal to the scatter
    between random halves of the pieces; the air-wavelength correction is applied. base='v2': without that correction, no floor.
    drop_torn: no velocity for rows whose pieces contradict each other; else they are only marked in `torn`. lost: rows that get no velocity (lost())."""
    from .stages import Unusable
    V = np.array([r['vel'] - r['dv'] for r in R]); dv = np.array([r['dv'] for r in R]); n = np.isfinite(V).sum(1); ok = n >= np.ceil(MIN_SHARE * V.shape[1])
    if lost is not None and lost.any():
        ok &= ~lost
        if ok.sum() < 3: raise Unusable(f'the lines of the star are not found where the fit puts them, or not at all, on {lost.sum()} of {len(R)} nights (flag lost_shift): fewer than 3 nights are left')
    if ok.sum() < 1: raise Unusable('no night has enough usable pieces of spectrum')
    if ok.sum() < 3: raise Unusable(f'{ok.sum()} usable nights: at least 3 are needed to combine the pieces of spectrum')
    if base != 'v2' and 'p' in R[0] and not star.get('invented'): lam = np.nanmedian(np.array([r['p'][:, core.W0] for r in R]), 0); V = V + np.array([r['vel'] for r in R]) * np.nan_to_num(air_scale(np.where(np.isfinite(lam), lam, 5500.0)))
    sp = np.full(len(R), np.nan); sp[ok] = spread(V[ok], combine.chunk_series(V[ok], None)[2]); torn = ok & (sp > MAX_SPREAD * np.nanmedian(sp))      # e.g. an exposure of another star: it would spoil the errors of all others
    if (ok & ~torn).sum() < 3: torn[:] = False
    if drop_torn: ok &= ~torn
    v = np.full(len(R), np.nan); e = v.copy(); W = np.zeros_like(V); v[ok], e[ok], off, sig, W[ok] = combine.chunk_series(V[ok], None)
    if base == 'v2': hs = halves(V[ok]); f = max(1.0, hs / np.median(e[ok])); err = e * f; mid = np.nanmedian
    else: hs = halves3(V[ok]) if ok.sum() > 3 else np.nan; f = round(float(np.clip(hs / np.median(e[ok]), 1.0, 3.0)), 3) if np.isfinite(hs) else 1.5; err = np.hypot(e * f, FLOOR); mid = np.nanmean
    jd = np.array([o.jd for o in O]); rv, bjd = _bary(jd, np.where(ok, v, 0) + dv, tem.voff, star); rv = np.where(ok, rv, np.nan)
    with np.errstate(all='ignore'): ph = np.sqrt(np.nansum((W * np.array([r['verr'] * r['photon'] for r in R])) ** 2, 1)) / W.sum(1); chi = np.array([np.nanmedian(1 / r['photon'] ** 2) for r in R])
    return dict(bjd=bjd, rv=rv - mid(rv), rv_absolute=float(mid(rv)), err=err, err_formal=e, err_photon=ph, err_scale=f, half_split=hs, n_chunks=n, chi2=chi, ok=ok, torn=torn, V=V, off=off, sig=sig, W=W, dv=dv)
