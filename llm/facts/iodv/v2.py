"""v2 experiment harness: tuning/sealed split, cached fits with residuals, leave-one-night-out templates, scoring."""
import os, pickle, time
import numpy as np
from . import harness as H, pipeline as P, template as T, combine, evaluate, core
T_ = T
W = H.ROOT + '/work/v2/'
STARS = ('75732', '10700', '185144', '9407'); EXTRA = {'75732': True, '10700': True, '185144': False, '9407': False}
X2 = False     # True: use the v2 extraction
KEEP = ('p', 'err', 'chi2', 'nused', 'model', 'flux', 'sw', 'vel', 'verr', 'dv', 'order', 'mid', 'jd', 'status')


def nights(star, which='tune'):
    """Observations in date order. which: 'tune' (odd-numbered from 1), 'sealed' (even), 'all'."""
    O = H.observations(star, extra=EXTRA[star]); i = np.arange(len(O))
    s = {'tune': i[::2], 'sealed': i[1::2], 'all': i}[which]
    if X2:      # nights whose v2 extraction failed (logged in out/v2_x_all.log) are left out; the odd/even numbering is that of the full list
        s = np.array([k for k in s if os.path.exists(H.ROOT + f'/work/x2/{star}/{star}_{O[k].night}_0.npz')]); return [x2obs(O[k], star) for k in s], s
    return [O[k] for k in s], s


LIGHT = ('p', 'chi2', 'nused', 'vel', 'verr', 'dv', 'order', 'mid', 'jd')


def x2obs(o, star):
    """The same star-night from the v2 extraction (work/x2, hires2/extract2.py); header, time and published value from the v1 file."""
    import copy
    from astropy.io import fits
    from . import data
    z = np.load(H.ROOT + f'/work/x2/{star}/{star}_{o.night}_0.npz'); n = data.Obs.from_arrays(z['flux'].astype(float), z['err'].astype(float), z['wave'].copy(), o.jd, o.bvc, o.header)
    for k in ('path', 'night', 'ids', 'truth', 'ntruth'): setattr(n, k, getattr(o, k))
    if 'kept' in z.files:      # frame rule of hires2/night2.py: damaged frames left out; time, barycentric velocity and published mean follow
        from . import evaluate
        n.ids = [str(k) for k in z['kept']]; n.jd, n.bvc = float(z['jd']), float(z['bvc']); n.truth, n.ntruth = evaluate.night_truth(star, n.ids)
    return n


def slim(r, light=False):
    d = {k: r[k] for k in (LIGHT if light else KEEP) if k in r}
    if light: d['rms'] = np.nanstd(np.where(r['sw'] > 0, r['flux'] / r['model'] - 1, np.nan), 1).astype(np.float32)
    else:
        for k in ('model', 'flux', 'sw'): d[k] = d[k].astype(np.float32)
    return d


def cached(name, fn):
    f = W + name + '.pkl'
    if os.path.exists(f): return pickle.load(open(f, 'rb'))
    r = fn(); pickle.dump(r, open(f + '.tmp', 'wb'), protocol=4); os.replace(f + '.tmp', f); return r


def fit_all(star, which, tag, tem=None, fitter=None, **opt):
    """Fits of every night with one template; cached."""
    O, _ = nights(star, which); tem = tem or H.template(star)
    def run():
        F = (fitter or P.Fitter)(H.atlas(), tem, nthreads=1, **opt); return [slim(F(o)) for o in O]
    return run()


def loo_fits(star, which, tag, R0=None, tem=None, **opt):
    """Leave-one-night-out template (one stack iteration, gain 1) and refit; cached per star."""
    O, _ = nights(star, which); tem = tem or H.template(star)
    R0 = R0 or fit_all(star, which, tag + '0', tem=tem, **opt)
    def run():
        S = T.Stack(H.atlas(), tem, R0, lsf=opt.get('lsf')); L = []
        for i, o in enumerate(O):
            L.append(slim(P.Fitter(H.atlas(), S.solve({i})[0], nthreads=1, **opt)(o)))
        return L
    return cached(f'{tag}_loo_{star}_{which}', run)


def score(star, which, L, comb=None, quiet=False, V=None):
    """Night velocities from chunk velocities and the score against published. Returns dict with d (ours - published, mean removed)."""
    O, _ = nights(star, which); tem = H.template(star)
    V = np.array([r['vel'] - r['dv'] for r in L]) if V is None else V; dv = np.array([r['dv'] for r in L])
    rv, err, off, sig, Wt = (comb or combine.chunk_series)(V, None)
    jd = np.array([o.jd for o in O]); bc, bjd = combine.bary(jd, rv + dv, tem.voff, combine.load_stars()[star])
    tr = np.array([o.truth for o in O]); d = bc - tr; d = d - np.nanmean(d)
    return dict(star=star, rv=bc, bjd=bjd, truth=tr, d=d, err=err, V=V, off=off, sig=sig, W=Wt, bvc=np.array([o.bvc for o in O]))


def halfsplit(V, comb=None, n=20, seed=0):
    rng = np.random.default_rng(seed); h = []; comb = comb or combine.chunk_series
    for _ in range(n):
        g = rng.random(V.shape[1]) < .5; a = comb(np.where(g, V, np.nan), None)[0]; b = comb(np.where(g, np.nan, V), None)[0]
        h.append(np.nanstd(a - b) / 2)
    return float(np.mean(h))


def table(name, S, log=True, hs=True):
    """S: dict star -> score dict. Prints and logs one line: per-star d rms, pooled, pooled steady."""
    parts = []; allp = []; st3 = []
    for st in STARS:
        if st not in S: continue
        d = S[st]['d']; d = d[np.isfinite(d)]; allp.append(d)
        if st != '75732': st3.append(d)
        x = f"{st} {np.std(d):.2f}"
        if hs: x += f" (hs {halfsplit(S[st]['V']):.1f} f {np.median(S[st]['err']):.1f})"
        parts.append(x)
    pool = np.sqrt(np.mean(np.concatenate(allp) ** 2)); p3 = np.sqrt(np.mean(np.concatenate(st3) ** 2)) if st3 else np.nan
    line = f"{name:28s} | " + ' | '.join(parts) + f" | pooled {pool:.2f} steady3 {p3:.2f}"
    print(line, flush=True)
    if log:
        with open(H.ROOT + '/out/v2_scores.txt', 'a') as f: f.write(time.strftime('%FT%TZ ', time.gmtime()) + line + '\n')
    return pool, p3


def paired(Sa, Sb, n=4000, seed=1):
    """Fraction of night-bootstrap resamples in which b has lower pooled d^2 than a (same nights)."""
    a = np.concatenate([Sa[s]['d'] for s in Sa]); b = np.concatenate([Sb[s]['d'] for s in Sa]); m = np.isfinite(a) & np.isfinite(b); a, b = a[m] ** 2, b[m] ** 2
    rng = np.random.default_rng(seed); i = rng.integers(0, len(a), (n, len(a))); return float(np.mean(b[i].sum(1) < a[i].sum(1)))


# ---------------------------------------------------------------- idea 1: spikes and smooth flux errors left by the extraction
def resid_map(r, npix=4076, norder=16):
    """Relative residual data/model - 1 of one fit on the detector grid [order, pixel]; NaN where there is no usable chunk."""
    res = r['flux'].astype(float) / r['model'].astype(float) - 1; V = r['vel'] - r['dv']
    good = np.isfinite(V) & (np.abs(V - np.nanmedian(V)) < 1500); px = np.full((norder, npix), np.nan)
    for c in np.flatnonzero(good):
        o = int(r['order'][c]); s = int(r['mid'][c] - res.shape[1] // 2)
        if 0 <= o < norder: px[o, s:s + res.shape[1]] = res[c]
    return px


def smooth_nan(y, sig):
    from scipy.ndimage import gaussian_filter1d
    m = np.isfinite(y); a = gaussian_filter1d(np.where(m, y, 0.0), sig, mode='nearest'); b = gaussian_filter1d(m.astype(float), sig, mode='nearest')
    return np.where(b > .2, a / np.maximum(b, 1e-9), 0.0)


def clean_obs(o, r, sig=8.0, clip=4.0, grow=2, smooth=True, spikes=True):
    """Copy of the observation with (a) spikes (pixels off the fit by > clip robust sd, grown by `grow` px) flagged bad and
    (b) the smooth part (Gaussian sigma `sig` px along the order) of data/model divided out. Uses no velocity information
    beyond the fit itself; a Doppler residual has no power at these scales (checked by injection)."""
    import copy
    from scipy.ndimage import binary_dilation
    px = resid_map(r, o.flux.shape[1], o.flux.shape[0]); n = copy.copy(o); n.flux = o.flux.copy(); n.good = o.good.copy(); nsp = 0
    for k in range(px.shape[0]):
        y = px[k].copy()
        if np.isfinite(y).sum() < 200: continue
        for _ in range(3):
            s = smooth_nan(y, sig); d = px[k] - s; sd = 1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d)))
            bad = binary_dilation(np.abs(d) > clip * sd, iterations=grow) if grow else np.abs(d) > clip * sd
            y = np.where(bad, np.nan, px[k])
        if spikes: n.good[k] &= ~bad; nsp += int(bad.sum())
        if smooth: n.flux[k] = np.clip(o.flux[k] / (1 + smooth_nan(y, sig)), 1.0, None)
    n.nspike = nsp
    return n


def chain(star, which, tag, prep=None, R_prev=None, light=True, **opt):
    """prep(o, r_prev) -> cleaned observation; then fit with the original template, LOO stack, refit. Cached. Returns LOO fits."""
    O, _ = nights(star, which); tem = H.template(star)
    def run():
        Oc = [prep(o, r) for o, r in zip(O, R_prev)] if prep else O
        F = P.Fitter(H.atlas(), tem, nthreads=1, **opt); R0 = [slim(F(o)) for o in Oc]
        S = T.Stack(H.atlas(), tem, R0, lsf=opt.get('lsf'))
        return [slim(P.Fitter(H.atlas(), S.solve({i})[0], nthreads=1, **opt)(o), light) for i, o in enumerate(Oc)]
    return cached(f'{tag}_loo_{star}_{which}', run)


def chain_iter(star, which, tag, niter=2, **opt):
    """Template iterations, approximately leave-one-night-out: iteration k stacks the residuals of the fits made with the full template
    of iteration k-1, leaving night i out of every stack; night i is fitted with T0 + sum_k dT_k(without i).
    (The full template of iteration k-1 has seen night i with weight 1/N: a small leak; the exact version costs N^2 fits.)
    Returns {iteration: LOO fits}."""
    O, _ = nights(star, which); tem = H.template(star)
    def run():
        out = {}; T = tem; loo = [tem.flux.copy() for _ in O]
        for k in range(1, niter + 1):
            F = P.Fitter(H.atlas(), T, nthreads=1, **opt); R = [slim(F(o)) for o in O]; S = T_.Stack(H.atlas(), T, R, lsf=opt.get('lsf'))
            full = S.solve(())[0]
            for i in range(len(O)): loo[i] = loo[i] + (S.solve({i})[0].flux - T.flux)
            out[k] = [slim(P.Fitter(H.atlas(), tem.copy(flux=loo[i]), nthreads=1, **opt)(o), True) for i, o in enumerate(O)]
            T = full
        return out
    return cached(f'{tag}_iter{niter}_{star}_{which}', run)


# ---------------------------------------------------------------- frozen v2 chain on any list of observations; injection
NITER = 2      # template iterations of the v2 method (chosen on tuning nights by the adoption rule of v2_plan.md)


def chain_obs(O, tem, niter=None, keep_first=False, **opt):
    """The v2 chain on observations O (same star): template iterations with approximate leave-one-night-out, as chain_iter.
    Returns the LOO fits of the last iteration (light), and with keep_first also the full first fits (for injection)."""
    niter = niter or NITER; T = tem; loo = [tem.flux.copy() for _ in O]; R1 = None
    for k in range(1, niter + 1):
        F = P.Fitter(H.atlas(), T, nthreads=1, **opt); R = [slim(F(o)) for o in O]; S = T_.Stack(H.atlas(), T, R, lsf=opt.get('lsf'))
        if k == 1: R1 = R
        full = S.solve(())[0]
        for i in range(len(O)): loo[i] = loo[i] + (S.solve({i})[0].flux - T.flux)
        T = full
    out = [slim(P.Fitter(H.atlas(), tem.copy(flux=loo[i]), nthreads=1, **opt)(o), True) for i, o in enumerate(O)]
    return (out, R1) if keep_first else out


def inject_obs(O, R0, tem, v):
    """Copies of O with an extra Doppler shift v[i] (m/s) multiplied in chunk by chunk: flux x model(vel + v) / model(vel), with the
    fitted model of R0 (fits of O with `tem`). Chunks without a finite fit are left unchanged (they carry no signal)."""
    from . import data
    m = core.Model(*H.atlas(), P.DEFAULT['lsf']); X = []
    for o, r, d in zip(O, R0, v):
        ch = data.Chunks(o, tem); g = np.flatnonzero(np.isfinite(r['p'][:, 0])); p = r['p'][g].copy()
        cs = core.ChunkSet(m, ch.flux[g], None, tem.wave[g], tem.flux[g]); cs._freeze(p); a = cs.eval(p)[0]; p[:, 0] += d; b = cs.eval(p)[0]; f = o.flux.copy()
        for k, c in enumerate(g):
            q = b[k] / a[k]
            if np.isfinite(q).all() and (abs(q - 1) < .5).all(): f[ch.order[c], ch.idx[c]] *= q
        n = data.Obs.from_arrays(f, o.err.copy(), o.wave.copy(), o.jd, o.bvc)
        for a_ in ('path', 'night', 'ids', 'truth', 'ntruth'):
            if hasattr(o, a_): setattr(n, a_, getattr(o, a_))
        X.append(n)
    return X


def night_rv(L):
    """Night velocities (relative, before the barycentric correction; dv added back) from light fits."""
    V = np.array([r['vel'] - r['dv'] for r in L]); rv, err = combine.chunk_series(V, None)[:2]; return rv + np.array([r['dv'] for r in L]), err


def full_template(O, tem, R1, niter=None, **opt):
    """The template after `niter` joint iterations with ALL nights of O (R1: full fits with `tem`), and the full fits of O with it.
    Used only to make injected spectra with the refined model (the injection is then not tied to the errors of the first template)."""
    niter = niter or NITER; T = tem; R = R1
    for k in range(niter):
        T = T_.Stack(H.atlas(), T, R, lsf=opt.get('lsf')).solve(())[0]; F = P.Fitter(H.atlas(), T, nthreads=1, **opt); R = [slim(F(o)) for o in O]
    return T, R
