#!/usr/bin/env python3
"""Pixel-level difference image for a periodic candidate, stacked over every transit in every quarter.

Usage: python3 tools/analysis/diff_image_periodic.py KIC PERIOD_D EPOCH_MJD DURATION_H
                                                     [--out DIR] [--cache DIR] [--neighbour RA,DEC ...]
A shallow periodic signal (a few hundred ppm) is invisible in one transit's pixels, so this tool stacks.
For each long-cadence target pixel file (TPF) of the star, and each transit inside it:
  in transit: |t - tn| < 0.4 T14; out of transit: 0.75 T14 to 1.75 T14 from tn on each side;
  a per-pixel straight line is fitted to the out-of-transit cadences and each in-transit cadence gives
  one row of (model - flux) per pixel. Quality-0 cadences only.
Rows are pooled within a group of quarters that share the same pixels (same CCD module/output, same
TPF shape and the target on the same pixel to 0.05 px), because Kepler rotates by 90 degrees each quarter.
For each group:
  - depth in the optimal aperture, peak pixel SNR, correlation of the difference image with the star image;
  - the source position by two methods, each with a bootstrap error over whole transits (a transit's cadences share its trend fit):
      centroid: flux-weighted centroid of the positive difference image (aperture box, 1 px margin);
      psf:      weighted least-squares fit of one Gaussian point source (width fitted to the star's image)
                to the whole difference image over the box, positive and negative pixels alike.
    The centroid is biased toward the middle of the box when the signal is weak (noise only adds positive
    pixels), and its bootstrap error does not include that bias; trust the psf fit for shallow signals.
  - converted to an offset on the sky (east, north, arcsec) from the catalogue position with the TPF's WCS.
Groups are combined by inverse-variance weighting on the sky. The positions mean something only when the
stacked pixel depth is significant (positions_meaningful: depth at least 3 sigma). On bright stars the
statistical errors are tiny and a systematic floor of about 0.3 arcsec remains (Kepler-7 b: 0.29 arcsec).
Writes DIR/KIC_pdiff.json and .png.
"""
import argparse, json, os, re, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vet_events import S3, BKJD_TO_MJD, _get  # noqa: E402
from diff_image import KEPLER_PIX_ARCSEC, wmean  # noqa: E402

NBOOT = 300
NOISE_DRAWS = 50        # pixel-noise refits of the mean difference image (position error floor)


def all_tpfs(kic, cache):
    kp = f'{kic:09d}'
    d = os.path.join(cache, 'tpf', kp)
    os.makedirs(d, exist_ok=True)
    keys = []
    for top in ('tpf', 'target_pixel_files', 'tpfs'):
        pre = f'kepler/public/{top}/{kp[:4]}/{kp}/'
        xml = _get(f'{S3}/?list-type=2&prefix={pre}').decode()
        if '<IsTruncated>false</IsTruncated>' not in xml:
            raise IOError('S3 listing truncated or malformed')
        keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_lpd-targ\.fits(?:\.gz)?)</Key>', xml)))
        if keys:
            break
    if not keys:
        raise IOError(f'no long-cadence TPFs listed for {kic}')
    paths = []
    for k in keys:
        p = os.path.join(d, os.path.basename(k))
        if not os.path.exists(p):
            tmp = p + f'.{os.getpid()}.part'
            open(tmp, 'wb').write(_get(f'{S3}/{k}'))
            fits.open(tmp).close()
            os.replace(tmp, p)
        paths.append(p)
    return paths


def quarter_rows(path, P, epoch_bk, T):
    """Per-cadence difference rows for every transit in one TPF (None if no usable transit)."""
    with fits.open(path) as h:
        d = h[1].data
        t, flux, q = np.asarray(d['TIME'], float), d['FLUX'].astype(float), d['QUALITY']
        ap = np.asarray(h[2].data)
        hdr2 = h[2].header
        h0 = h[0].header
    shape = flux.shape[1:]
    F = flux.reshape(len(t), -1)
    good = (q == 0) & np.isfinite(t) & np.all(np.isfinite(F) | (ap.reshape(-1) == 0), axis=1)
    F = np.nan_to_num(F)
    tg = t[good]
    if len(tg) == 0:
        return None
    n0, n1 = int(np.ceil((tg.min() - epoch_bk) / P - 0.1)), int(np.floor((tg.max() - epoch_bk) / P + 0.1))
    rows, imgs, used, tid = [], [], [], []
    for n in range(n0, n1 + 1):
        tn = epoch_bk + n * P
        dt = np.abs(t - tn)
        inn = good & (dt < 0.4 * T)
        out = good & (dt > 0.75 * T) & (dt < 1.75 * T)
        # both sides of the transit must have data, or the line extrapolates
        if inn.sum() < 2 or (out & (t < tn)).sum() < 3 or (out & (t > tn)).sum() < 3:
            continue
        X = np.vstack([np.ones(out.sum()), t[out] - tn]).T
        coef, *_ = np.linalg.lstsq(X, F[out], rcond=None)
        model_in = np.vstack([np.ones(inn.sum()), t[inn] - tn]).T @ coef
        rows.append(model_in - F[inn])
        tid.append(np.full(inn.sum(), len(used)))
        imgs.append(coef[0])
        used.append(n)
    if not rows:
        return None
    wcs = WCS(hdr2)
    ra_t, dec_t = h0.get('RA_OBJ'), h0.get('DEC_OBJ')
    xt, yt = np.array(wcs.all_world2pix([[ra_t, dec_t]], 0))[0]
    return dict(path=path, quarter=h0.get('QUARTER'), module=h0.get('MODULE'), output=h0.get('OUTPUT'),
                shape=shape, ap=ap, wcs=wcs, radec=(ra_t, dec_t), target_px=(float(xt), float(yt)),
                rows=np.vstack(rows), tid=np.concatenate(tid), img=np.mean(imgs, 0), n_transits=len(used))


def group_key(r):
    return (r['module'], r['output'], r['shape'])


def sky_offset(wcs, radec, x, y):
    """(east, north) arcsec of pixel (x, y) from the catalogue position."""
    ra, dec = np.array(wcs.all_pix2world([[x, y]], 0))[0]
    return (float((ra - radec[0]) * np.cos(np.radians(radec[1])) * 3600), float((dec - radec[1]) * 3600))


def _gauss_grid(xs, ys, x0, y0, s):
    """Gaussian images, normalised to unit sum over the whole stamp, for arrays of centres x0, y0."""
    g = np.exp(-((xs[None] - x0[:, None]) ** 2 + (ys[None] - y0[:, None]) ** 2) / (2 * s * s))
    return g / (2 * np.pi * s * s)


def psf_fit(diff, w, box, s, x_start, y_start):
    """Best point-source position for diff over the box pixels, weights w = 1/sigma^2 (amplitude solved)."""
    yy, xx = np.where(box)
    d, ww = diff[box], w[box]
    best = (np.nan, np.nan, -np.inf)
    cx, cy, half, step = x_start, y_start, 3.0, 0.15
    for _ in range(3):
        gx = np.arange(cx - half, cx + half + 1e-9, step)
        gy = np.arange(cy - half, cy + half + 1e-9, step)
        X0, Y0 = [a.ravel() for a in np.meshgrid(gx, gy)]
        keep = (X0 >= xx.min() - 1) & (X0 <= xx.max() + 1) & (Y0 >= yy.min() - 1) & (Y0 <= yy.max() + 1)
        X0, Y0 = X0[keep], Y0[keep]
        G = _gauss_grid(xx, yy, X0, Y0, s)
        num = (G * (ww * d)[None]).sum(1)
        den = (G * G * ww[None]).sum(1)
        gain = np.where(num > 0, num * num / den, -np.inf)       # chi2 reduction, positive amplitude only
        i = int(np.argmax(gain))
        best = (X0[i], Y0[i], gain[i])
        cx, cy, half, step = X0[i], Y0[i], 3 * step, step / 5
    return best[0], best[1]


def psf_width(img, box):
    """Gaussian width (px) that best matches the star's image near its brightest pixel."""
    yy, xx = np.where(box)
    v = img[box]
    j = int(np.argmax(v))
    near = (np.abs(xx - xx[j]) <= 1) & (np.abs(yy - yy[j]) <= 1)
    best = (1.0, np.inf)
    for s in np.arange(0.5, 2.51, 0.05):
        X0, Y0 = [a.ravel() for a in np.meshgrid(xx[j] + np.arange(-0.5, 0.51, 0.1), yy[j] + np.arange(-0.5, 0.51, 0.1))]
        G = _gauss_grid(xx[near], yy[near], X0, Y0, s)
        A = (G * v[near][None]).sum(1) / (G * G).sum(1)
        r = ((v[near][None] - A[:, None] * G) ** 2).sum(1) / (v[near] ** 2).sum()
        if r.min() < best[1]:
            best = (s, r.min())
    return float(best[0])


def analyse_group(qs, rng):
    rows = np.vstack([q['rows'] for q in qs])
    # transit label per row, unique across the group: cadences of one transit share its trend fit, so
    # errors come from resampling whole transits (a block bootstrap), not single cadences
    tid, off = [], 0
    for q in qs:
        tid.append(q['tid'] + off); off += q['n_transits']
    tid = np.concatenate(tid)
    members = [np.where(tid == k)[0] for k in range(off)]
    w = np.array([len(q['rows']) for q in qs], float)
    img = np.average([q['img'] for q in qs], axis=0, weights=w)
    q0 = qs[0]
    shape, ap, wcs, radec = q0['shape'], q0['ap'], q0['wcs'], q0['radec']
    xt, yt = q0['target_px']
    img2 = img.reshape(shape)
    diff = rows.mean(0).reshape(shape)
    sig = (rows.std(0, ddof=1) / np.sqrt(len(rows))).reshape(shape)
    inap = (ap & 2) > 0
    ys, xs = np.where(inap)
    box = np.zeros_like(inap)
    box[max(0, ys.min() - 1):ys.max() + 2, max(0, xs.min() - 1):xs.max() + 2] = True
    depth = 1e6 * diff[inap].sum() / img2[inap].sum()
    a, b = img2[box], diff[box]
    corr = float(np.corrcoef(a, b)[0, 1])
    cx_o, cy_o = wmean(img2, np.where(box, np.clip(img2, 0, None), 0.0))

    width = psf_width(img2, box)
    wpix = 1.0 / np.where(sig > 0, sig, np.inf) ** 2

    def est(dd):
        c = wmean(dd, np.where(box & (dd > 0), dd, 0.0))
        return c, psf_fit(dd, wpix, box, width, cx_o, cy_o)

    (cxd, cyd), (sx, sy) = est(diff)
    boots_c, boots_s = [], []
    boots_d = []
    for _ in range(NBOOT):
        i = np.concatenate([members[k] for k in rng.integers(0, len(members), len(members))])
        dd = rows[i].mean(0).reshape(shape)
        c, s = est(dd)
        boots_c.append(sky_offset(wcs, radec, *c))
        boots_s.append(sky_offset(wcs, radec, *s))
        boots_d.append(1e6 * dd[inap].sum() / img2[inap].sum())
    # the block bootstrap needs a few transits; below 4 it understates the error, so keep the larger of it
    # and the cadence-level error
    depth_err_cad = 1e6 * np.sqrt((sig[inap] ** 2).sum()) / img2[inap].sum()
    depth_err = max(float(np.std(boots_d, ddof=1)), depth_err_cad)
    out = dict(quarters=[q['quarter'] for q in qs], module=q0['module'], output=q0['output'],
               n_transits=int(sum(q['n_transits'] for q in qs)), n_in=int(len(rows)),
               depth_ppm=round(float(depth), 1), depth_err_ppm=round(depth_err, 1),
               depth_err_cadence_ppm=round(float(depth_err_cad), 1),
               peak_snr=round(float(np.nanmax((diff / sig)[box])), 2), corr=round(corr, 3),
               psf_width_px=round(width, 2))
    # the block bootstrap understates POSITION errors too with few transits (zero with one): keep the larger of it and
    # a pixel-noise error from refitting the mean difference image with its own white noise added (DeepSeek audit
    # 2026-12-17; before, a 1-transit group had error 0 and was dropped from the combination, 2-3 were overconfident)
    sig0 = np.where(np.isfinite(sig), sig, 0.0)
    noise_c, noise_s = [], []
    for _ in range(NOISE_DRAWS):
        c, s_ = est(diff + sig0 * rng.standard_normal(shape))
        noise_c.append(sky_offset(wcs, radec, *c)); noise_s.append(sky_offset(wcs, radec, *s_))
    for name, (x, y), bs, ns in (('centroid', (cxd, cyd), boots_c, noise_c), ('psf', (sx, sy), boots_s, noise_s)):
        bs = np.array(bs)
        e = np.fmax(np.nan_to_num(np.nanstd(bs, 0)), np.nanstd(np.array(ns), 0))
        out[name] = dict(east_arcsec=round(sky_offset(wcs, radec, x, y)[0], 3),
                         north_arcsec=round(sky_offset(wcs, radec, x, y)[1], 3),
                         err_east=max(round(float(e[0]), 3), 0.001) if np.isfinite(e[0]) else np.nan,
                         err_north=max(round(float(e[1]), 3), 0.001) if np.isfinite(e[1]) else np.nan)
    out['image_centroid'] = dict(zip(('east_arcsec', 'north_arcsec'),
                                     [round(v, 3) for v in sky_offset(wcs, radec, cx_o, cy_o)]))
    return out, img2, diff, diff / sig, inap, (xt, yt), (cxd, cyd), (sx, sy)


def combine(groups, name):
    E, N, wE, wN = [], [], [], []
    for g in groups:
        m = g[name]
        if not (np.isfinite(m['east_arcsec']) and m['err_east'] > 0 and m['err_north'] > 0):
            continue
        E.append(m['east_arcsec']); N.append(m['north_arcsec'])
        wE.append(1 / m['err_east'] ** 2); wN.append(1 / m['err_north'] ** 2)
    if not E:
        return None
    E, N, wE, wN = map(np.array, (E, N, wE, wN))
    e, n = float((E * wE).sum() / wE.sum()), float((N * wN).sum() / wN.sum())
    se, sn = float(1 / np.sqrt(wE.sum())), float(1 / np.sqrt(wN.sum()))
    chi2 = float((((E - e) ** 2) * wE).sum() + (((N - n) ** 2) * wN).sum())
    return dict(east_arcsec=round(e, 3), north_arcsec=round(n, 3), err_east=round(se, 3), err_north=round(sn, 3),
                offset_arcsec=round(float(np.hypot(e, n)), 3),
                offset_sigma=round(float(np.hypot(e / se, n / sn)), 2),
                chi2=round(chi2, 1), dof=int(2 * len(E) - 2))


def run(kic, P, epoch_mjd, dur_h, cache, neighbours=()):
    epoch_bk = epoch_mjd - BKJD_TO_MJD
    T = dur_h / 24.0
    qs = [r for r in (quarter_rows(p, P, epoch_bk, T) for p in all_tpfs(kic, cache)) if r is not None]
    if not qs:
        raise ValueError('no transit has usable pixel data')
    return analyse_quarters(qs, neighbours)


def analyse_quarters(qs, neighbours=()):
    rng = np.random.default_rng(7)
    groups, images = {}, []
    for q in qs:
        groups.setdefault(group_key(q), []).append(q)
    res_groups = []
    for key in sorted(groups, key=str):
        members = groups[key]
        # split further if the target is not on the same pixel to 0.05 px
        sub = {}
        for q in members:
            sub.setdefault(tuple(np.round(np.array(q['target_px']) / 0.05).astype(int)), []).append(q)
        for qq in sub.values():
            g, img, diff, snr, inap, tg, cd, sh = analyse_group(qq, rng)
            res_groups.append(g)
            images.append((g, snr, inap, tg, cd, sh))
    res = dict(groups=res_groups, centroid=combine(res_groups, 'centroid'), psf=combine(res_groups, 'psf'))
    w = np.array([1 / max(g['depth_err_ppm'], 1e-3) ** 2 if np.isfinite(g['depth_err_ppm']) else 0.0 for g in res_groups])
    dg = np.array([g['depth_ppm'] for g in res_groups], float)
    w = np.where(np.isfinite(dg), w, 0.0)
    if w.sum() > 0:
        res['depth_ppm'] = round(float(np.sum(w * np.nan_to_num(dg)) / w.sum()), 1)
        res['depth_err_ppm'] = round(float(1 / np.sqrt(w.sum())), 1)
    else:   # no group with a finite depth and error: no combined depth (DeepSeek second check)
        res['depth_ppm'] = res['depth_err_ppm'] = float('nan')
    # positions mean nothing when the pixels show no dip: both methods then fit noise
    res['pixel_detection_sigma'] = (round(res['depth_ppm'] / max(res['depth_err_ppm'], 1e-9), 1)
                                    if np.isfinite(res['depth_ppm']) else float('nan'))
    res['positions_meaningful'] = bool(res['pixel_detection_sigma'] >= 3)
    nb = []
    for s in neighbours:
        r, dc = map(float, s.split(','))
        ra0, dec0 = qs[0]['radec']
        e, n = (r - ra0) * np.cos(np.radians(dec0)) * 3600, (dc - dec0) * 3600
        item = dict(radec=s, east_arcsec=round(e, 2), north_arcsec=round(n, 2))
        for name in ('centroid', 'psf'):
            c = res[name]
            if c:
                item[f'{name}_distance_arcsec'] = round(float(np.hypot(c['east_arcsec'] - e, c['north_arcsec'] - n)), 2)
        nb.append(item)
    res['neighbours'] = nb
    return res, images


def plot(path, title, res, images):
    k = min(len(images), 4)
    best = sorted(images, key=lambda x: -x[0]['peak_snr'])[:k]
    fig, ax = plt.subplots(1, k + 1, figsize=(3.6 * (k + 1), 3.8))
    ax = np.atleast_1d(ax)
    for a, (g, snr, inap, tg, cd, sh) in zip(ax, best):
        v = np.nanmax(np.abs(snr))
        m = a.imshow(snr, origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
        fig.colorbar(m, ax=a, fraction=0.046)
        yy, xx = np.where(inap)
        a.plot(xx, yy, 's', mfc='none', mec='k', ms=6, alpha=0.4)
        a.plot(*tg, 'r*', ms=13, mec='k')
        a.plot(*cd, 'kx', ms=10, mew=2)
        a.plot(*sh, 'g+', ms=12, mew=2)
        a.set_title(f"Q{','.join(map(str, g['quarters']))[:22]} SNR, depth {g['depth_ppm']}", fontsize=8)
    a = ax[-1]
    for name, c in (('centroid', 'k'), ('psf', 'g')):
        for g in res['groups']:
            m = g[name]
            a.errorbar(m['east_arcsec'], m['north_arcsec'], xerr=m['err_east'], yerr=m['err_north'],
                       fmt='o', color=c, alpha=0.35, ms=3)
        cmb = res[name]
        if cmb:
            a.errorbar(cmb['east_arcsec'], cmb['north_arcsec'], xerr=cmb['err_east'], yerr=cmb['err_north'],
                       fmt='s', color=c, ms=8, label=f"{name}: {cmb['offset_arcsec']}\" ({cmb['offset_sigma']} sig)")
    for n in res['neighbours']:
        a.plot(n['east_arcsec'], n['north_arcsec'], 'o', mfc='none', mec='orange', ms=12, mew=2)
    a.plot(0, 0, 'r*', ms=14, mec='k')
    lim = 8
    a.set_xlim(lim, -lim); a.set_ylim(-lim, lim)
    a.set_xlabel('east (arcsec)'); a.set_ylabel('north (arcsec)')
    a.legend(fontsize=7)
    a.set_title('source offset by quarter group', fontsize=9)
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kic', type=int); ap.add_argument('period', type=float)
    ap.add_argument('epoch_mjd', type=float); ap.add_argument('dur_h', type=float)
    ap.add_argument('--out', default='diffimg'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--neighbour', nargs='*', default=[])
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    res, images = run(a.kic, a.period, a.epoch_mjd, a.dur_h, a.cache, a.neighbour)
    res.update(kic=a.kic, period_d=a.period, epoch_mjd=a.epoch_mjd, dur_h=a.dur_h)
    c, s = res['centroid'] or {}, res['psf'] or {}
    title = (f"KIC {a.kic} P={a.period} d: stacked depth {res['depth_ppm']}+-{res['depth_err_ppm']} ppm "
             f"({res['pixel_detection_sigma']} sig); "
             f"centroid {c.get('offset_arcsec')}\" ({c.get('offset_sigma')} sig), "
             f"PSF fit {s.get('offset_arcsec')}\" ({s.get('offset_sigma')} sig) from target")
    plot(os.path.join(a.out, f'{a.kic}_pdiff.png'), title, res, images)
    json.dump(res, open(os.path.join(a.out, f'{a.kic}_pdiff.json'), 'w'), indent=1)
    print(json.dumps({k: res[k] for k in ('depth_ppm', 'depth_err_ppm', 'pixel_detection_sigma', 'positions_meaningful', 'centroid', 'psf', 'neighbours')}))


if __name__ == '__main__':
    sys.exit(main())
