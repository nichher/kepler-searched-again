#!/usr/bin/env python3
"""Follow-up tests for a Kepler BEER/glow candidate.

Verdict rules (in priority order):
  "spot or pulsation": a Lomb-Scargle rotation/pulsation peak at P, P/2 or 2P (within
    2%) has power >= the power at P, or a per-year complex-amplitude chi2 has
    p < 1e-3.
  "neighbour": the pixel amplitude image is >=3 sigma and its combined PSF/centroid
    offset is >3 sigma and >1 arcsec from the catalogue position, or a Gaia DR3
    source inside 8 arcsec could make the observed harmonic-1 amplitude while
    needing a fractional amplitude <0.1.
  "likely companion": per-year amplitudes are consistent, no rotation/pulsation
    match is present, and the pixel amplitude is significant and on target.
  otherwise "still open", with reasons.

Usage:
  glow_followup.py --kic K --period P [--cache DIR] [--out DIR]
  glow_followup.py --candidates five_rows.csv [--cache DIR] [--out DIR]
"""
import argparse, csv, json, math, os, sys
import numpy as np
from scipy.stats import chi2 as chi2dist
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import glow_search as gs
import glow_vet as gv
import diff_image_periodic as dip
from vet_events import fetch

SEED = 20240517
NBOOT = 80
YEAR_LABELS = ('Q1-4', 'Q5-8', 'Q9-12', 'Q13-17')
YEAR_SPANS = ((1, 4), (5, 8), (9, 12), (13, 17))


def clean(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    return o


def fval(x):
    try:
        x = float(x)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


def lc_files(kic, cache):
    d = os.path.join(cache, f'{kic:09d}')
    man = os.path.join(d, 'MANIFEST')
    if os.path.exists(man):
        names = open(man).read().split()
        paths = [os.path.join(d, n) for n in names]
        if names and all(os.path.exists(p) for p in paths):
            return paths
    return fetch(kic, cache)


def target_info(files):
    if not files:
        return np.nan, np.nan, np.nan
    with fits.open(files[0]) as h:
        hdr = h[0].header
        ra, dec = fval(hdr.get('RA_OBJ')), fval(hdr.get('DEC_OBJ'))
        kp = fval(hdr.get('KEPMAG'))
    return ra, dec, kp


def year_index(q):
    q = int(q)
    for i, (a, b) in enumerate(YEAR_SPANS):
        if a <= q <= b:
            return i
    return None


def phase_deg(a, b):
    return float(math.degrees(math.atan2(b, a)) % 360.0)


def phase_err(a, b, cov2, red):
    amp = math.hypot(a, b)
    if amp <= 0:
        return np.nan
    u = np.array([-b, a]) / amp
    v = float(u @ np.asarray(cov2) @ u * red)
    return float(math.degrees(math.sqrt(max(v, 0.0)) / amp))


def vector_stats(vectors, covs):
    vectors = list(vectors)
    covs = list(covs)
    n = len(vectors)
    if n < 2:
        return dict(chi2=np.nan, dof=0, p=np.nan, n=n, mean=[np.nan, np.nan])
    V = np.asarray(vectors, float)
    W = np.zeros((n, 2, 2), float)
    good = []
    for i, C in enumerate(covs):
        C = np.asarray(C, float)
        if np.all(np.isfinite(C)):
            try:
                det = np.linalg.det(C)
                if det > 0:
                    W[i] = np.linalg.inv(C)
                    good.append(i)
            except np.linalg.LinAlgError:
                pass
    if len(good) < 2:
        return dict(chi2=np.nan, dof=0, p=np.nan, n=len(good), mean=[np.nan, np.nan])
    V, W = V[good], W[good]
    den = W.sum(0)
    num = np.einsum('nij,nj->i', W, V)
    try:
        mean = np.linalg.solve(den, num)
    except np.linalg.LinAlgError:
        return dict(chi2=np.nan, dof=0, p=np.nan, n=len(good), mean=[np.nan, np.nan])
    chi = float(np.einsum('ni,nij,nj->', V - mean, W, V - mean))
    dof = 2 * (len(good) - 1)
    return dict(chi2=chi, dof=dof, p=float(chi2dist.sf(chi, dof)) if dof > 0 else np.nan,
                n=len(good), mean=mean.tolist())


def harmonic_rec(c, cov, red, h):
    j = 1 + 2 * (h - 1)
    a, b = float(c[j]), float(c[j + 1])
    cov2 = np.asarray(cov)[j:j + 2, j:j + 2] * red
    amp = gs.amp_error(a, b, cov2, 1.0)
    return dict(amp_ppm=math.hypot(a, b) * 1e6, e_amp_ppm=amp * 1e6,
                phase_deg=phase_deg(a, b), e_phase_deg=phase_err(a, b, cov2, 1.0),
                vec=[a, b], cov=cov2.tolist())


def segmented_fit(t, y, q, seg, P, scale, harms):
    r, keep = gs.detrend(t, y, seg, scale)
    if keep.sum() < 100:
        raise ValueError('too few cadences after detrending')
    t, r, q, y, seg = t[keep], r[keep], q[keep], y[keep], seg[keep]
    dy = gs.quarter_noise(r, q)
    red = gs.residual_red(t, r, dy, 1.0 / P)[0]
    red = float(red) if np.isfinite(red) and red > 0 else 1.0
    c, cov, _ = gs.joint_fit(t, y, dy, seg, P, harms, scale)
    if not np.all(np.isfinite(c)) or not np.all(np.isfinite(cov)):
        raise ValueError('degenerate fit')
    return t, r, q, dy, red, c, cov


def per_year_analysis(v, P, t0, scale, skipped):
    t = v['t'] - t0
    q = v['q']
    seg = gs.segments(t, q)
    out = dict(labels=list(YEAR_LABELS), by_flux={}, per_quarter_h1=[])
    for name, key in (('pdc', 'pdc'), ('sap', 'sap')):
        years, stats = {}, {}
        for yi, label in enumerate(YEAR_LABELS):
            sel = np.array([year_index(qq) == yi for qq in q], bool)
            if sel.sum() < 400:
                skipped.append(dict(stage='year', flux=name, year=label, reason=f'only {sel.sum()} cadences'))
                continue
            try:
                _, _, _, _, red, c, cov = segmented_fit(t[sel], v[key][sel], q[sel], seg[sel], P, scale, (1, 2))
                years[label] = {f'h{h}': harmonic_rec(c, cov, red, h) for h in (1, 2)}
                years[label]['red'] = red
                years[label]['n'] = int(sel.sum())
            except Exception as e:
                skipped.append(dict(stage='year', flux=name, year=label, reason=f'{type(e).__name__}: {e}'))
        for h in (1, 2):
            recs = [years[lab][f'h{h}'] for lab in YEAR_LABELS if lab in years]
            stats[f'h{h}'] = vector_stats([r['vec'] for r in recs], [r['cov'] for r in recs]) if recs else \
                dict(chi2=np.nan, dof=0, p=np.nan, n=0, mean=[np.nan, np.nan])
        chi = sum(s['chi2'] for s in stats.values() if np.isfinite(s['chi2']))
        dof = sum(s['dof'] for s in stats.values())
        out['by_flux'][name] = dict(years=years, consistency=stats,
                                    chi2=chi if dof else np.nan,
                                    p=float(chi2dist.sf(chi, dof)) if dof else np.nan)
    for qq in sorted(np.unique(q)):
        if year_index(qq) is None:
            skipped.append(dict(stage='quarter', quarter=int(qq), reason='outside Kepler years'))
            continue
        sel = q == qq
        if sel.sum() < 100:
            skipped.append(dict(stage='quarter', quarter=int(qq), reason='too few cadences'))
            continue
        try:
            r, keep = gs.detrend(t[sel], v['pdc'][sel], seg[sel], scale)
            tq, rr, dy = t[sel][keep], r[keep], gs.quarter_noise(r[keep], q[sel][keep])
            red = gs.residual_red(tq, rr, dy, 1.0 / P)[0]
            red = float(red) if np.isfinite(red) and red > 0 else 1.0
            c, cov, _ = gs.harmonic_fit(tq, rr, dy, P, (1,))
            out['per_quarter_h1'].append(dict(quarter=int(qq), **harmonic_rec(c, cov, red, 1), n=int(sel.sum())))
        except Exception as e:
            skipped.append(dict(stage='quarter', quarter=int(qq), reason=f'{type(e).__name__}: {e}'))
    return out


def match_label(period, P, tol=0.02):
    if not np.isfinite(period) or period <= 0:
        return ''
    for mult, lab in ((1.0, 'P'), (0.5, 'P/2'), (2.0, '2P')):
        if abs(P * mult / period - 1.0) < tol:
            return lab
    return ''


def acf_period(t, y, step=0.05):
    b = np.floor((t - t.min()) / step).astype(int)
    cnt = np.bincount(b)
    ok = cnt > 2
    if ok.sum() < 20:
        return np.nan, np.nan
    tb = np.bincount(b, weights=t)[ok] / cnt[ok]
    yb = np.bincount(b, weights=y)[ok] / cnt[ok]
    yb = yb - np.nanmean(yb)
    n = yb.size
    F = np.fft.rfft(yb, n=2 * n)
    ac = np.fft.irfft(F * np.conj(F), n=2 * n)[:n]
    if ac[0] <= 0:
        return np.nan, np.nan
    ac /= ac[0]
    lag = np.arange(n) * step
    sel = (lag >= 0.1) & (lag <= 30.0)
    if not np.any(sel):
        return np.nan, np.nan
    i = np.nanargmax(ac[sel])
    return float(lag[sel][i]), float(ac[sel][i])


def rotation_analysis(t, y, dy, q, P):
    from astropy.timeseries import LombScargle
    T = t.max() - t.min()
    df = 1.0 / (8.0 * T)
    f = np.arange(1.0 / 30.0, 1.0 / 0.1 + df, df)
    ls = LombScargle(t, y, dy, normalization='psd')
    power = ls.power(f, method='fastchi2')
    signal = float(np.atleast_1d(ls.power(np.array([1.0 / P]), method='fastchi2'))[0])
    idx = gs.local_maxima(f, power, 10, max(1, int(round((1.0 / T) / df))))
    idx = sorted(idx, key=lambda i: power[i], reverse=True)[:3]
    peaks = []
    for i in idx:
        lab = match_label(1.0 / f[i], P)
        peaks.append(dict(period_d=1.0 / float(f[i]), frequency_cd=float(f[i]),
                          power=float(power[i]), match=lab,
                          strong=bool(lab and power[i] >= signal)))
    try:
        prot, rot_amp = gs.rotation_estimate(t, y, q)
    except Exception:
        prot, rot_amp = np.nan, np.nan
    pacf, acf = acf_period(t, y)
    puls = dict(available=bool(P < 1.0), period_d=np.nan, frequency_cd=np.nan, power=np.nan, match='', strong=False)
    if P < 1.0:
        hi = f >= 3.0
        if np.any(hi):
            j = np.nanargmax(power[hi])
            pf, pp = float(f[hi][j]), float(power[hi][j])
            lab = match_label(1.0 / pf, P)
            puls.update(period_d=1.0 / pf, frequency_cd=pf, power=pp, match=lab,
                        strong=bool(lab and pp >= signal))
    out = dict(top=peaks, signal_power=signal, prot_ls=float(prot), rot_amp_ppm=float(rot_amp),
               prot_acf=pacf, acf=acf, pulsation=puls,
               bad_any=bool(any(p['strong'] for p in peaks) or puls['strong']))
    return out, dict(f=f, power=power, signal=signal)


def aperture_mask(ap):
    a = (np.asarray(ap, int) & 2) > 0
    if not a.any():
        a = np.asarray(ap) > 0
    if not a.any():
        a = np.zeros(np.shape(ap), bool)
        ny, nx = a.shape
        a[max(0, ny // 2 - 1):ny // 2 + 2, max(0, nx // 2 - 1):nx // 2 + 2] = True
    return a


def box_around(mask):
    box = np.zeros(mask.shape, bool)
    ys, xs = np.where(mask)
    box[max(0, ys.min() - 1):min(mask.shape[0], ys.max() + 2),
        max(0, xs.min() - 1):min(mask.shape[1], xs.max() + 2)] = True
    return box


def read_tpf(path, P, t0, scale, skipped):
    with fits.open(path) as h:
        if len(h) < 3:
            raise ValueError('TPF lacks image extension')
        d = h[1].data
        names = d.columns.names
        qcol = 'QUALITY' if 'QUALITY' in names else ('SAP_QUALITY' if 'SAP_QUALITY' in names else '')
        if not qcol:
            raise ValueError('no quality column')
        t = np.asarray(d['TIME'], float)
        qual = np.asarray(d[qcol], int)
        F = np.asarray(d['FLUX'], float)
        ap = np.asarray(h[2].data, float) if h[2].data is not None else np.ones(F.shape[1:], float)
        hdr0, hdr2 = h[0].header, h[2].header
        wcs = WCS(hdr2)
        ra, dec = fval(hdr0.get('RA_OBJ')), fval(hdr0.get('DEC_OBJ'))
        target = np.asarray(wcs.all_world2pix([[ra, dec]], 0))[0] if np.isfinite(ra) and np.isfinite(dec) else \
            np.array([np.nan, np.nan])
        qn = int(hdr0.get('QUARTER', -1))
        season = hdr0.get('SEASON')
        season = int(season) if isinstance(season, (int, float)) else (qn + 2) % 4
        module, output = hdr0.get('MODULE'), hdr0.get('OUTPUT')
    ok = (qual == 0) & np.isfinite(t)
    t, F = t[ok] - t0, F[ok]
    if t.size < 100 or F.ndim != 3:
        raise ValueError('too few cadences or not a cube')
    F = np.where(np.isfinite(F), F, 0.0)
    seg = gs.segments(t, np.full(t.size, qn))
    cols = []
    for s, deg in sorted(gs.segment_degrees(t, seg, scale).items()):
        i = np.flatnonzero(seg == s)
        L = max(t[i[-1]] - t[i[0]], 1e-9)
        V = np.polynomial.legendre.legvander(2 * (t[i] - t[i[0]]) / L - 1, deg)
        B = np.zeros((t.size, deg + 1))
        B[i] = V
        cols.append(B)
    w = 2 * np.pi / P
    cols += [np.cos(w * t), np.sin(w * t), np.cos(2 * w * t), np.sin(2 * w * t)]
    X = np.column_stack(cols)
    if X.shape[0] < X.shape[1] + 20:
        raise ValueError('degenerate pixel design')
    coef, *_ = np.linalg.lstsq(X, F, rcond=None)
    return dict(path=path, quarter=qn, season=season, module=module, output=output, shape=F.shape[1:],
                ap=ap, wcs=wcs, radec=(ra, dec), target_px=target, X=X, F=F,
                harm=coef[-4:].T, img=np.nanmean(F, 0), n_cad=int(t.size),
                chunks=np.floor((t - t.min()) / 10.0).astype(int))


def group_records(recs):
    groups = {}
    for r in recs:
        key = (r['season'], r['module'], r['output'], r['shape'],
               tuple(np.round(np.asarray(r['target_px']) / 0.05).astype(int)))
        groups.setdefault(key, []).append(r)
    off = 0
    for members in groups.values():
        for r in members:
            uniq = np.unique(r['chunks'])
            ids = uniq + off
            remap = dict(zip(uniq, ids))
            r['cg'] = np.array([remap[x] for x in r['chunks']], int)
            off += len(uniq) + 1
    return groups


def project_harm(harm, unit, h):
    j = 0 if h == 1 else 2
    return np.asarray(harm)[:, j:j + 2] @ np.asarray(unit)


def analyse_amp_group(members, unit, h, rng):
    shape, ap = members[0]['shape'], members[0]['ap']
    wts = [m['n_cad'] for m in members]
    img2 = np.average([m['img'] for m in members], axis=0, weights=wts).reshape(shape)
    amp2 = np.average([project_harm(m['harm'], unit, h) for m in members], axis=0, weights=wts).reshape(shape) * 1e6
    ids = np.unique(np.concatenate([m['cg'] for m in members]))

    def boot_amp(pick):
        parts, ww = [], []
        for m in members:
            mask = np.isin(m['cg'], pick)
            if mask.sum() < m['X'].shape[1] + 10:
                continue
            coef, *_ = np.linalg.lstsq(m['X'][mask], m['F'][mask], rcond=None)
            parts.append(project_harm(coef[-4:].T, unit, h))
            ww.append(mask.sum())
        return np.average(parts, axis=0, weights=ww) * 1e6 if parts else None

    boots = np.array([x for x in (boot_amp(rng.choice(ids, ids.size, replace=True)) for _ in range(NBOOT))
                      if x is not None])
    sig = np.nanstd(boots, axis=0) if boots.size else np.full(shape, np.nan)
    inap = aperture_mask(ap)
    box = box_around(inap)
    good = sig[box][np.isfinite(sig[box]) & (sig[box] > 0)]
    floor = float(np.percentile(good, 25)) if good.size else 1.0
    sig_use = np.where(np.isfinite(sig) & (sig > 0), sig, floor)
    wpix = 1.0 / sig_use ** 2
    try:
        corr = float(np.corrcoef(img2[box].ravel(), amp2[box].ravel())[0, 1])
    except Exception:
        corr = np.nan
    width = dip.psf_width(img2, box)
    width = float(width) if np.isfinite(width) else 1.0
    x0, y0 = dip.wmean(img2, np.where(box, np.clip(img2, 0, None), 0.0))
    wcs, radec = members
