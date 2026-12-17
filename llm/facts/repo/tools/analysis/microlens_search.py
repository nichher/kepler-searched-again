#!/usr/bin/env python3
"""Microlensing pilot (stretch goal): single, symmetric brightenings in Kepler long-cadence light curves.

A foreground star or planet passing in front of a Kepler target magnifies it for hours to weeks. The light
curve is the point-source point-lens (PSPL) shape A(u) = (u^2 + 2) / (u sqrt(u^2 + 4)),
u(t) = sqrt(u0^2 + ((t - t0) / tE)^2): one symmetric bump, the same in every band, that never repeats.
NASA's pipeline only looks for dips, so it never searched for these.

Search (per star, per quarter, on a regular cadence grid; gaps and flagged cadences have zero weight):
  1. Cleaning as in the weirdness search (weird_features.py): spacecraft-flagged cadences (HARD mask), NaN
     flux, 0.5 d either side of every gap longer than 0.5 d (thermal settling), lone single-cadence
     outliers; each quarter divided by its median.
  2. Template bank: 3 shapes (u0 = 0.1, 0.4, 1.0: peaky to broad) x 8 widths (full width at half maximum
     2 h to 10.7 d), each averaged over the 29.4-minute exposure.
  3. Matched filter with a local baseline: at every cadence, a weighted least-squares fit of
     flux - 1 = a + b x + d x^2 + c T(x) over |x| <= H (H = 2.5 FWHM + 0.25 d), x = t - t_centre (the
     quadratic baseline soaks up stellar variability slower than the bump). The bump size c and its
     error come from the 4x4 normal equations, all sums by FFT correlation. z = c / sigma_c with
     the quarter's white-noise level (point-to-point scatter).
  4. Red noise: z is divided by the robust spread (1.4826 MAD) of z over the whole star for that template
     (as NASA's SES normalisation does for dips). This is z_norm; noisy stars do not flood the list.
  5. Events: local maxima of z_norm >= --min-z per template, merged across templates when closer than
     their widths; the best template names the event. The same search on -flux gives the star's dip side
     (a built-in control: noise makes dips and bumps alike; transits and eclipses add dips only).
Vetting of the --n-vet strongest brightenings (ml_like requires all):
  - unique: no other brightening of similar width (within x2) above --repeat-frac of its z_norm (a repeat
    is a flare star, a pulsator or a self-lensing binary, which slb_shape.py already handles);
  - symmetric: a free PSPL fit and an asymmetric fit (separate tE before and after the peak); the
    asymmetric one must not be much better (delta chi2 below --max-dchi2-asym or tE ratio within
    [1/--max-asym, --max-asym]) -- flares rise in minutes and decay over hours;
  - SAP agrees: the bump in simple-aperture flux is 0.5-2x its PDC size (PDC artefacts are not in SAP;
    a real brightening of the star is in both);
  - not at a data edge: peak more than 1 d from the nearest gap of > 0.5 d;
  - covered: at least 60% of the cadences within the half-maximum width are good.
A brightening on many stars at the same time (shared systematics) is removed across stars by
microlens_summary.py, not here.
Injection (--inject N): N copies of the star, each with one PSPL event of random time, width, shape and
peak size multiplied into PDC and SAP flux, searched the same way; recovered when an ml_like event lies
within max(FWHM/2, 0.1 d) of the injected peak (and, separately, when any event >= --min-z does).

Input: CACHE/<kic>.npz from weird_fetch.py. Output: one JSON object per star (real search, dip side, the
injections) from search_star(); microlens_batch.py writes them to OUT/results.jsonl.
Only numpy and scipy.
"""
import math, os, sys

import numpy as np
from scipy.optimize import least_squares

CAD = 29.4243814 / 1440            # long cadence, days
HARD = 1 | 2 | 4 | 8 | 32 | 64 | 128 | 256 | 1024 | 2048 | 4096 | 8192 | 16384 | 32768 | 65536
SHAPES = (0.1, 0.4, 1.0)
FWHMS = (2 / 24, 4 / 24, 8 / 24, 16 / 24, 1.33, 2.67, 5.33, 10.67)   # days
H_FWHM = 2.5                        # window half-width H = H_FWHM x FWHM + 0.25 d
NSUB = 11                           # sub-samples per exposure when averaging a template


def pspl_A(u):
    u = np.asarray(u, float)
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


def _shape(x, tE, u0):
    """Template normalised to peak 1 at x = 0 (point in time, not exposure-averaged)."""
    return (pspl_A(np.sqrt(u0 * u0 + (x / tE) ** 2)) - 1) / (pspl_A(u0) - 1)


def _half_width_unit(u0):
    """x / tE where the PSPL bump falls to half its peak."""
    lo, hi = 0.0, 50.0
    for _ in range(80):
        m = 0.5 * (lo + hi)
        if _shape(m, 1.0, u0) > 0.5:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def make_bank():
    bank = []
    for u0 in SHAPES:
        w = 2 * _half_width_unit(u0)
        for fw in FWHMS:
            tE = fw / w
            H = min(H_FWHM * fw + 0.25, 30.0)
            K = int(math.ceil(H / CAD))
            k = np.arange(-K, K + 1)
            sub = (np.arange(NSUB) + 0.5) / NSUB - 0.5
            xs = (k[:, None] + sub[None, :]) * CAD
            T = _shape(xs, tE, u0).mean(axis=1)            # averaged over the exposure
            core = np.abs(k * CAD) <= fw / 2
            bank.append(dict(u0=u0, tE=tE, fwhm=fw, H=H, k=k, x=k * CAD, T=T / T.max(), core=core))
    return bank


BANK = make_bank()


def clean(t, f, q, qu):
    """Cleaned, per-quarter-normalised light curve (as weird_features.py). Returns t, y (= flux/median - 1),
    quarter, good mask, edge distance (days to the nearest long gap or end)."""
    ok = np.isfinite(t) & np.isfinite(f) & ((q & HARD) == 0)
    y = np.full(t.size, np.nan)
    for k in np.unique(qu):
        m = ok & (qu == k)
        if m.sum() > 50:
            med = np.median(f[m])
            if med > 0:
                y[m] = f[m] / med - 1
    ok &= np.isfinite(y)
    # distance to the nearest gap > 0.5 d (or end of data), from the good cadences
    tg = t[ok]
    edge = np.full(t.size, 0.0)
    if tg.size > 10:
        gaps = np.where(np.diff(tg) > 0.5)[0]
        starts = np.concatenate([[tg[0]], tg[gaps + 1]])
        ends = np.concatenate([tg[gaps], [tg[-1]]])
        bnd = np.sort(np.concatenate([starts, ends]))
        i = np.clip(np.searchsorted(bnd, t), 1, bnd.size - 1)
        edge = np.minimum(np.abs(t - bnd[i - 1]), np.abs(t - bnd[i]))
        ok &= edge > 0.5
    # lone outliers: > 6 noise units from both neighbours' median when the neighbours are normal
    idx = np.where(ok)[0]
    if idx.size > 20:
        yy = y[idx]
        nb = 0.5 * (np.r_[yy[0], yy[:-2], yy[-1]] + np.r_[yy[0], yy[2:], yy[-1]])
        d = np.diff(yy)
        s = 1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2) + 1e-12
        lone = np.abs(yy - nb) > 6 * s
        lone[[0, -1]] = False
        ok[idx[lone]] = False
    return y, ok, edge


def _grid(t, y, ok, qu):
    """Per quarter: regular cadence grid (index, y, weight). Yields (quarter, times, y, w, sigma)."""
    for k in np.unique(qu[ok]):
        m = ok & (qu == k)
        tt = t[m]
        if tt.size < 100:
            continue
        t0 = tt.min()
        i = np.rint((tt - t0) / CAD).astype(int)
        n = i.max() + 1
        Y = np.zeros(n); W = np.zeros(n)
        Y[i] = y[m]; W[i] = 1.0
        d = np.diff(y[m])
        sig = 1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2)
        if not np.isfinite(sig) or sig <= 0:
            continue
        yield k, t0 + np.arange(n) * CAD, Y, W, sig


_KF = {}


def _kernel_fft(j, L):
    """Conjugate rfft of the template's kernels placed circularly (index k -> k mod L), cached.
    Rows: 1, xs, xs^2, xs^3, xs^4, T, xs T, xs^2 T, T^2, core, left, right (xs = x / H)."""
    key = (j, L)
    if key not in _KF:
        tm = BANK[j]
        x, T = tm['x'], tm['T']
        xs = x / tm['H']
        rows = [np.ones_like(x), xs, xs ** 2, xs ** 3, xs ** 4, T, xs * T, xs * xs * T, T * T,
                tm['core'].astype(float), (x < 0).astype(float), (x > 0).astype(float)]
        g = np.zeros((len(rows), L))
        idx = tm['k'] % L
        for r, row in enumerate(rows):
            g[r, idx] = row
        _KF[key] = np.conj(np.fft.rfft(g, axis=1))
        if len(_KF) > 4 * len(BANK):
            _KF.pop(next(iter(_KF)))
    return _KF[key]


def filter_quarter(Y, W, sig, j):
    """Bump size c and its white-noise z at every grid point of one quarter, for template j. Local baseline:
    a quadratic in x fitted together with the bump over |x| <= H. All window sums are circular FFT
    correlations (the padding L >= n + K keeps them from wrapping)."""
    tm = BANK[j]
    n, K = Y.size, tm['k'][-1]
    L = 8192 if n + K <= 8192 else _next_fast(n + K)
    kf = _kernel_fft(j, L)
    FW = np.fft.rfft(W, L); FWY = np.fft.rfft(W * Y, L)
    sw = np.fft.irfft(FW[None, :] * kf, L, axis=1)[:, :n]          # 12 sums over W
    sy = np.fft.irfft(FWY[None, :] * kf[[0, 1, 2, 5]], L, axis=1)[:, :n]   # 1, xs, xs^2, T over W*Y
    S0, S1, S2, S3, S4, ST, S1T, S2T, STT, ncore, left, right = sw
    M = np.empty((n, 4, 4))
    M[:, 0, 0] = S0; M[:, 0, 1] = M[:, 1, 0] = S1; M[:, 0, 2] = M[:, 2, 0] = M[:, 1, 1] = S2
    M[:, 1, 2] = M[:, 2, 1] = S3; M[:, 2, 2] = S4
    M[:, 0, 3] = M[:, 3, 0] = ST; M[:, 1, 3] = M[:, 3, 1] = S1T; M[:, 2, 3] = M[:, 3, 2] = S2T
    M[:, 3, 3] = STT
    v = sy.T
    half = K
    good = ((ncore >= max(1.0, 0.6 * tm['core'].sum()) - 1e-6) & (left >= 0.3 * half - 1e-6)
            & (right >= 0.3 * half - 1e-6) & (W > 0))
    c = np.full(n, np.nan); err = np.full(n, np.nan)
    gi = np.where(good)[0]
    if gi.size:
        Mg = M[gi]
        d = np.sqrt(np.clip(np.einsum('nii->ni', Mg), 1e-300, None))
        Mn = Mg / (d[:, :, None] * d[:, None, :])               # unit diagonal: det is a conditioning measure
        okd = np.linalg.det(Mn) > 1e-9
        gi, Mn, d = gi[okd], Mn[okd], d[okd]
        if gi.size:
            Mi = np.linalg.inv(Mn) / (d[:, :, None] * d[:, None, :])
            cc = np.einsum('nj,nj->n', Mi[:, 3, :], v[gi])
            var = Mi[:, 3, 3]
            pos = var > 0
            c[gi[pos]] = cc[pos]
            err[gi[pos]] = sig * np.sqrt(var[pos])
    return c, c / err


def _next_fast(n):
    from scipy.fft import next_fast_len
    return next_fast_len(n)


def _peaks(z, tgrid, sep):
    """Local maxima of z (finite), greedy, at least sep apart. Returns indices."""
    fin = np.where(np.isfinite(z))[0]
    if fin.size == 0:
        return []
    order = fin[np.argsort(-z[fin])]
    taken = []
    for i in order:
        if all(abs(tgrid[i] - tgrid[j]) >= sep for j in taken):
            taken.append(i)
        if len(taken) >= 40:
            break
    return taken


def run_filter(t, y, ok, qu, sign=+1, min_z=5.0):
    """Matched-filter search. Returns (events, per-template noise scale). Event: dict(t0, z, znorm, amp,
    fwhm, u0, tE, tmpl). sign=-1 searches dips (flux flipped)."""
    per = []   # per template: list of (tgrid, c, z) over quarters
    for _ in BANK:
        per.append([])
    for k, tg, Y, W, sig in _grid(t, sign * y, ok, qu):
        for j, tm in enumerate(BANK):
            c, z = filter_quarter(Y, W, sig, j)
            per[j].append((tg, c, z))
    events, scales = [], []
    for j, tm in enumerate(BANK):
        if not per[j]:
            scales.append(np.nan); continue
        tg = np.concatenate([p[0] for p in per[j]]); c = np.concatenate([p[1] for p in per[j]])
        z = np.concatenate([p[2] for p in per[j]])
        fin = np.isfinite(z)
        if fin.sum() < 50:
            scales.append(np.nan); continue
        med = np.median(z[fin]); s = 1.4826 * np.median(np.abs(z[fin] - med))
        scales.append(s)
        zn = (z - med) / s
        zn[~fin] = np.nan
        cand = np.where(zn >= min_z)[0]
        if cand.size == 0:
            continue
        zc = np.full_like(zn, np.nan); zc[cand] = zn[cand]
        for i in _peaks(zc, tg, max(tm['fwhm'], 2 * CAD)):
            events.append(dict(t0=float(tg[i]), znorm=float(zn[i]), z=float(z[i]), amp=float(c[i]),
                               fwhm=tm['fwhm'], u0=tm['u0'], tE=tm['tE'], tmpl=j))
    # merge across templates: keep the best within max(fwhm_a, fwhm_b) of each other
    events.sort(key=lambda e: -e['znorm'])
    kept = []
    for e in events:
        if all(abs(e['t0'] - k['t0']) >= max(e['fwhm'], k['fwhm'], 0.1) for k in kept):
            kept.append(e)
    return kept, scales


def _pspl_flux(p, x):
    t0, ltE, u0 = p
    tE = math.exp(ltE)
    return pspl_A(np.sqrt(u0 * u0 + ((x - t0) / tE) ** 2)) - 1


def _asym_flux(p, x):
    t0, l1, l2, u0 = p
    tE = np.where(x < t0, math.exp(l1), math.exp(l2))
    return pspl_A(np.sqrt(u0 * u0 + ((x - t0) / tE) ** 2)) - 1


def _fit(model, p0, lo, hi, x, yv, sg):
    """Linear in (amplitude, baseline a, slope b) for fixed shape parameters; least_squares over the shape."""
    def resid(p):
        s = model(p, x)
        xc = (x - x.mean()) / max(np.ptp(x), 1e-3)
        A = np.vstack([s, np.ones_like(x), xc, xc * xc]).T / sg[:, None]
        coef, *_ = np.linalg.lstsq(A, yv / sg, rcond=None)
        return yv / sg - A @ coef
    r = least_squares(resid, p0, bounds=(lo, hi), x_scale='jac', max_nfev=400)
    return r.x, float(np.sum(r.fun ** 2))


def shape_test(t, y, ok, ev):
    """Free symmetric PSPL fit vs asymmetric fit around one event. Returns dict(chi2_sym, chi2_asym,
    dchi2_asym, tE_ratio (after/before), npts)."""
    H = max(H_FWHM * ev['fwhm'] + 0.25, 0.5)
    m = ok & (np.abs(t - ev['t0']) <= H)
    x = t[m]; yv = y[m]
    if x.size < 15:
        return dict(chi2_sym=np.nan, chi2_asym=np.nan, dchi2_asym=np.nan, tE_ratio=np.nan, npts=int(x.size))
    d = np.diff(yv)
    sg = np.full(x.size, max(1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2), 1e-7))
    lt = math.log(ev['tE'])
    w = ev['fwhm']
    try:
        ps, c_sym = _fit(_pspl_flux, [ev['t0'], lt, ev['u0']],
                         [ev['t0'] - w, lt - 3, 0.01], [ev['t0'] + w, lt + 3, 3.0], x, yv, sg)
        pa, c_asym = _fit(_asym_flux, [ps[0], ps[1], ps[1], ps[2]],
                          [ev['t0'] - w, lt - 4, lt - 4, 0.01], [ev['t0'] + w, lt + 4, lt + 4, 3.0], x, yv, sg)
    except (ValueError, np.linalg.LinAlgError):
        return dict(chi2_sym=np.nan, chi2_asym=np.nan, dchi2_asym=np.nan, tE_ratio=np.nan, npts=int(x.size))
    return dict(chi2_sym=c_sym, chi2_asym=c_asym, dchi2_asym=c_sym - c_asym,
                tE_ratio=float(math.exp(pa[2] - pa[1])), npts=int(x.size), t0_fit=float(ps[0]),
                tE_fit=float(math.exp(ps[1])), u0_fit=float(ps[2]))


def amp_at(t, y, ok, qu, ev):
    """Bump size (and its z) of the event's template at its time, in another flux series (SAP)."""
    tm = BANK[ev['tmpl']]
    for k, tg, Y, W, sig in _grid(t, y, ok, qu):
        if tg[0] - CAD <= ev['t0'] <= tg[-1] + CAD:
            i = int(np.argmin(np.abs(tg - ev['t0'])))
            lo, hi = max(0, i - tm['k'].size), min(Y.size, i + tm['k'].size + 1)
            c, z = filter_quarter(Y[lo:hi], W[lo:hi], sig, ev['tmpl'])
            return float(c[i - lo]), float(z[i - lo])
    return float('nan'), float('nan')


def vet_one(t, y, ysap, ok, oksap, qu, edge, ev, events, a):
    """Checks of one brightening (see the module docstring). Returns dict with verdict ml_like / rejected."""
    out = dict(t0=ev['t0'], znorm=ev['znorm'], amp=ev['amp'], fwhm=ev['fwhm'], u0=ev['u0'])
    i = int(np.argmin(np.abs(t - ev['t0'])))
    out['edge_d'] = float(edge[i])
    core = np.abs(t - ev['t0']) <= max(ev['fwhm'] / 2, CAD)
    nexp = max(1, int(round(max(ev['fwhm'], CAD) / CAD)))
    out['core_cov'] = float(min(1.0, (core & ok).sum() / nexp))
    sap_c, sap_z = amp_at(t, ysap, oksap, qu, ev)
    out['sap_amp'] = sap_c
    out['sap_ratio'] = sap_c / ev['amp'] if ev['amp'] else float('nan')
    st = shape_test(t, y, ok, ev)
    out.update(st)
    reasons = []
    sym_ok = (np.isfinite(st['dchi2_asym']) and (st['dchi2_asym'] < a.max_dchi2_asym
              or 1 / a.max_asym <= st['tE_ratio'] <= a.max_asym))
    if not sym_ok:
        reasons.append('asymmetric')
    if not (np.isfinite(out['sap_ratio']) and 0.5 <= out['sap_ratio'] <= 2.0):
        reasons.append('sap')
    if out['edge_d'] < 1.0:
        reasons.append('edge')
    if out['core_cov'] < 0.6:
        reasons.append('coverage')
    out['reasons'] = ','.join(reasons)
    return out


def vet(t, y, ysap, ok, oksap, qu, edge, events, a):
    """Vets the a.n_vet strongest brightenings. The star's result is its strongest ml_like event if any,
    else its strongest event (verdict rejected), else verdict none; 'vetted' lists all checked events."""
    if not events:
        return dict(verdict='none', vetted=[])
    vs = [vet_one(t, y, ysap, ok, oksap, qu, edge, e, events, a) for e in events[:a.n_vet]]
    asym = {i for i, v in enumerate(vs) if 'asymmetric' in v['reasons']}
    for i, (e, v) in enumerate(zip(events, vs)):
        # repeats: another brightening of similar width (within x2), at least repeat_frac as strong, that is
        # not itself a flare (asymmetric). Events past n_vet are not shape-tested and always count.
        sim = [o['znorm'] for m, o in enumerate(events) if m != i and m not in asym
               and 0.5 <= o['fwhm'] / e['fwhm'] <= 2.0]
        v['repeat_frac'] = (max(sim) / e['znorm']) if sim else 0.0
        if v['repeat_frac'] >= a.repeat_frac:
            v['reasons'] = ','.join(['repeats'] + [r for r in v['reasons'].split(',') if r])
        v['verdict'] = 'ml_like' if not v['reasons'] else 'rejected'
    ml = [v for v in vs if v['verdict'] == 'ml_like']
    best = dict(ml[0] if ml else vs[0])
    best['n_events'] = len(events)
    best['vetted'] = [{k: v[k] for k in ('t0', 'znorm', 'fwhm', 'verdict', 'reasons')} for v in vs]
    return best


def _search(t, pdc, sap, q, qu, a):
    y, ok, edge = clean(t, pdc, q, qu)
    ys, oks, _ = clean(t, sap, q, qu)
    ev, scales = run_filter(t, y, ok, qu, +1, a.min_z)
    res = vet(t, y, ys, ok, oks, qu, edge, ev, a)
    res['top'] = [{k: round(v, 6) if isinstance(v, float) else v for k, v in e.items()} for e in ev[:a.top]]
    return res, (t, y, ok, qu)


def inject(t, pdc, sap, rng, a, tclean):
    """One random PSPL event multiplied into PDC and SAP flux at a time with good data around it."""
    tt, y, ok, qu = tclean
    good = np.where(ok)[0]
    u0 = float(rng.uniform(0.05, 1.2))
    fw = float(math.exp(rng.uniform(math.log(FWHMS[0]), math.log(FWHMS[-1]))))
    tE = fw / (2 * _half_width_unit(u0))
    amp = float(math.exp(rng.uniform(math.log(a.inj_min), math.log(a.inj_max))))
    for _ in range(50):
        t0 = float(tt[rng.choice(good)])
        if (np.abs(tt[ok] - t0) <= fw / 2).sum() >= 0.6 * max(1, fw / CAD):
            break
    sub = (np.arange(NSUB) + 0.5) / NSUB - 0.5
    xs = (t[:, None] - t0) + sub[None, :] * CAD
    with np.errstate(invalid='ignore'):
        bump = np.nan_to_num(_shape(xs, tE, u0).mean(axis=1))
    bump /= _shape(np.array([0.0]), tE, u0)[0]
    fac = 1 + amp * bump
    return pdc * fac, sap * fac, dict(t0=t0, fwhm=fw, u0=u0, tE=tE, amp=amp)


def search_star(path, a):
    z = np.load(path)
    t, pdc, sap, q, qu = (z['time'].astype(float), z['pdc'].astype(float), z['sap'].astype(float),
                          z['qual'].astype(np.int64), z['quarter'])
    kic = int(os.path.basename(path).split('.')[0])
    out = dict(kic=kic, status='ok')
    real, tclean = _search(t, pdc, sap, q, qu, a)
    out['real'] = real
    yd, okd, edge = clean(t, pdc, q, qu)
    dev, _ = run_filter(t, yd, okd, qu, -1, a.min_z)
    out['dip_best'] = dev[0]['znorm'] if dev else 0.0
    if a.dipside_vet:
        # the same vet on the flipped light curve: the control for how often noise (plus real dips) passes
        ysn, oksn, _ = clean(t, sap, q, qu)
        d = vet(t, -yd, -ysn, okd, oksn, qu, edge, dev, a)
        d['top'] = [{k: round(v, 6) if isinstance(v, float) else v for k, v in e.items()} for e in dev[:3]]
        out['dip'] = d
    rng = np.random.default_rng(a.seed + kic)
    inj = []
    for _ in range(a.inject):
        p2, s2, par = inject(t, pdc, sap, rng, a, tclean)
        r, _ = _search(t, p2, s2, q, qu, a)
        win = max(par['fwhm'] / 2, 0.1)
        near = [e for e in r['top'] if abs(e['t0'] - par['t0']) <= win]
        vnear = [v for v in r.get('vetted', []) if abs(v['t0'] - par['t0']) <= win]
        best_v = max(vnear, key=lambda v: v['znorm']) if vnear else None
        inj.append(dict(par, hit_any=bool(near), hit_ml=any(v['verdict'] == 'ml_like' for v in vnear),
                        znorm=max((e['znorm'] for e in near), default=0.0),
                        rank=(r['top'].index(near[0]) + 1) if near else 0,
                        verdict=best_v['verdict'] if best_v else ('unvetted' if near else 'missed'),
                        reasons=best_v['reasons'] if best_v else ''))
    out['inj'] = inj
    return out


def safe(path, a):
    try:
        return search_star(path, a)
    except Exception as e:  # noqa: BLE001 - one bad star must not stop a batch
        kic = os.path.basename(path).split('.')[0]
        return dict(kic=int(kic) if kic.isdigit() else kic, status=f'error:{type(e).__name__}:{e}'[:160])


def add_args(ap):
    ap.add_argument('--min-z', type=float, default=5.0)
    ap.add_argument('--repeat-frac', type=float, default=0.6)
    ap.add_argument('--max-dchi2-asym', type=float, default=25.0)
    ap.add_argument('--max-asym', type=float, default=2.0)
    ap.add_argument('--n-vet', type=int, default=3)
    ap.add_argument('--top', type=int, default=5, help='events kept in each top list')
    ap.add_argument('--inject', type=int, default=0)
    ap.add_argument('--inj-min', type=float, default=3e-5)
    ap.add_argument('--inj-max', type=float, default=3e-2)
    ap.add_argument('--seed', type=int, default=20261217)
    ap.add_argument('--dipside-vet', action='store_true')
    return ap


if __name__ == '__main__':
    import argparse, json
    ap = add_args(argparse.ArgumentParser())
    ap.add_argument('npz', nargs='+')
    a = ap.parse_args()
    for p in a.npz:
        print(json.dumps(safe(p, a), default=float))
    sys.exit(0)
