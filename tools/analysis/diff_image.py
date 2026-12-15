#!/usr/bin/env python3
"""Pixel-level difference image for one transit event: where on the sky does the dimming come from?

Usage: python3 tools/analysis/diff_image.py KIC EVENT_MJD DURATION_H [--out DIR] [--cache DIR]
                                            [--neighbour RA,DEC ...]
Downloads the long-cadence target pixel file (TPF) that covers the event from MAST's public S3 bucket,
then compares the mean image in transit (|t - t0| < 0.4 T14) with the mean image just before and after
(0.75 T14 to 1.75 T14 from t0 on each side, same total length), using cadences with quality 0.
  diff = out-of-transit - in-transit (positive where flux was lost).
Reports, in pixels and arcsec (from the TPF's WCS):
  - the flux-weighted centroid of the positive part of diff vs the target's catalogue position and the
    out-of-transit image centroid (an on-target event gives offsets well under a pixel, ~4 arcsec);
  - corr: Pearson correlation of diff with the out-of-transit image over the aperture's bounding box
    (on-target dimming makes diff a scaled copy of the star's image: corr near 1);
  - peak_snr: the strongest pixel in diff in units of its own noise (from the out-of-transit scatter).
With --neighbour, also the distance of the diff centroid to each listed star.
Writes DIR/KIC_diff.png and DIR/KIC_diff.json.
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

KEPLER_PIX_ARCSEC = 3.98


def tpf_for(kic, mjd, cache):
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
        top = _get(f'{S3}/?list-type=2&prefix=kepler/public/&delimiter=/').decode()
        raise IOError(f'no long-cadence TPFs listed for {kic}; kepler/public/ holds '
                      + ' '.join(re.findall(r'<Prefix>([^<]+)</Prefix>', top)))
    bk = mjd - BKJD_TO_MJD
    for k in keys:
        p = os.path.join(d, os.path.basename(k))
        if not os.path.exists(p):
            tmp = p + f'.{os.getpid()}.part'
            open(tmp, 'wb').write(_get(f'{S3}/{k}'))
            fits.open(tmp).close()
            os.replace(tmp, p)
        with fits.open(p) as h:
            t = h[1].data['TIME']
            t = t[np.isfinite(t)]
            if len(t) and t.min() - 0.5 <= bk <= t.max() + 0.5:
                return p
    raise IOError(f'no TPF covers MJD {mjd} (BKJD {bk:.2f})')


def wmean(img, w):
    yy, xx = np.indices(img.shape)
    s = np.nansum(w)
    return float(np.nansum(w * xx) / s), float(np.nansum(w * yy) / s)


def analyse(path, mjd, dur_h, neighbours=()):
    with fits.open(path) as h:
        d = h[1].data
        t, flux, q = d['TIME'], d['FLUX'].astype(float), d['QUALITY']
        ap = h[2].data
        wcs = WCS(h[2].header)
        hdr0, hdr1 = h[0].header, h[1].header
        ra_t, dec_t = hdr0.get('RA_OBJ'), hdr0.get('DEC_OBJ')
        quarter = hdr0.get('QUARTER')
    t0 = mjd - BKJD_TO_MJD
    T = dur_h / 24.0
    good = (q == 0) & np.isfinite(t) & np.all(np.isfinite(flux.reshape(len(t), -1)) | (ap.reshape(-1) == 0), axis=1)
    dt = np.abs(t - t0)
    inn = good & (dt < 0.4 * T)
    out = good & (dt > 0.75 * T) & (dt < 1.75 * T)
    if inn.sum() < 3 or out.sum() < 6:
        raise ValueError(f'too few cadences: {inn.sum()} in transit, {out.sum()} out')
    # remove a linear trend per pixel fitted to the out-of-transit cadences
    X = np.vstack([np.ones(out.sum()), t[out] - t0]).T
    F = flux[out].reshape(out.sum(), -1)
    coef, *_ = np.linalg.lstsq(X, np.nan_to_num(F), rcond=None)
    model_in = (np.vstack([np.ones(inn.sum()), t[inn] - t0]).T @ coef)
    resid_out = F - X @ coef
    img_out = coef[0].reshape(flux.shape[1:])                     # out-of-transit image at t0
    diff = (model_in - flux[inn].reshape(inn.sum(), -1)).mean(0).reshape(flux.shape[1:])
    sig = (np.nanstd(resid_out, 0, ddof=2) / np.sqrt(inn.sum())).reshape(flux.shape[1:])
    snr = diff / sig
    inap = (ap & 2) > 0
    depth_ppm = 1e6 * np.nansum(diff[inap]) / np.nansum(img_out[inap])
    # centroids: positive diff within the pixels around the aperture (1-pixel margin)
    ys, xs = np.where(inap)
    box = np.zeros_like(inap)
    box[max(0, ys.min() - 1):ys.max() + 2, max(0, xs.min() - 1):xs.max() + 2] = True
    wd = np.where(box & (diff > 0), diff, 0.0)
    cx_d, cy_d = wmean(diff, wd)
    cx_o, cy_o = wmean(img_out, np.where(box, np.clip(img_out, 0, None), 0.0))
    xt, yt = (np.array(wcs.all_world2pix([[ra_t, dec_t]], 0))[0] if ra_t is not None else (np.nan, np.nan))
    a, b = img_out[box], diff[box]
    ok = np.isfinite(a) & np.isfinite(b)
    corr = float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 3 else float('nan')
    # bootstrap the diff centroid over in-transit cadences for its uncertainty
    rng = np.random.default_rng(1)
    fin = flux[inn].reshape(inn.sum(), -1)
    cs = []
    for _ in range(300):
        i = rng.integers(0, inn.sum(), inn.sum())
        dd = (model_in[i] - fin[i]).mean(0).reshape(flux.shape[1:])
        cs.append(wmean(dd, np.where(box & (dd > 0), dd, 0.0)))
    cs = np.array(cs)
    ecx, ecy = np.nanstd(cs[:, 0]), np.nanstd(cs[:, 1])
    off_t = float(np.hypot(cx_d - xt, cy_d - yt))
    res = dict(tpf=os.path.basename(path), quarter=quarter, n_in=int(inn.sum()), n_out=int(out.sum()),
               depth_ppm=round(float(depth_ppm), 1), peak_snr=round(float(np.nanmax(snr[box])), 2),
               corr=round(corr, 3),
               diff_centroid_px=[round(cx_d, 3), round(cy_d, 3)], diff_centroid_err_px=[round(float(ecx), 3), round(float(ecy), 3)],
               target_px=[round(float(xt), 3), round(float(yt), 3)], image_centroid_px=[round(cx_o, 3), round(cy_o, 3)],
               offset_from_target_px=round(off_t, 3), offset_from_target_arcsec=round(off_t * KEPLER_PIX_ARCSEC, 2),
               offset_from_target_sigma=round(off_t / max(1e-6, float(np.hypot(ecx, ecy))), 2),
               offset_from_image_centroid_arcsec=round(float(np.hypot(cx_d - cx_o, cy_d - cy_o)) * KEPLER_PIX_ARCSEC, 2))
    nb = []
    for s in neighbours:
        r, dc = map(float, s.split(','))
        xn, yn = np.array(wcs.all_world2pix([[r, dc]], 0))[0]
        nb.append(dict(radec=s, px=[round(float(xn), 3), round(float(yn), 3)],
                       diff_centroid_distance_arcsec=round(float(np.hypot(cx_d - xn, cy_d - yn)) * KEPLER_PIX_ARCSEC, 2)))
    res['neighbours'] = nb
    return res, img_out, diff, snr, inap, (cx_d, cy_d), (xt, yt), [n['px'] for n in nb]


def plot(path, title, img_out, diff, snr, inap, cd, tg, nbs):
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
    for a, im, lab in zip(ax, (img_out, diff, snr), ('out of transit (e-/s)', 'out - in (e-/s)', 'difference SNR')):
        m = a.imshow(im, origin='lower', cmap='viridis' if a is ax[0] else 'RdBu_r',
                     vmin=None if a is ax[0] else -np.nanmax(np.abs(im)), vmax=None if a is ax[0] else np.nanmax(np.abs(im)))
        fig.colorbar(m, ax=a, fraction=0.046)
        yy, xx = np.where(inap)
        a.plot(xx, yy, 's', mfc='none', mec='w', ms=7, alpha=0.6)
        a.plot(*tg, 'r*', ms=14, mec='k', label='target (catalogue)')
        a.plot(*cd, 'kx', ms=12, mew=2.5, label='diff centroid')
        for n in nbs:
            a.plot(*n, 'o', mfc='none', mec='orange', ms=12, mew=2, label='neighbour')
        a.set_title(lab, fontsize=10)
    ax[0].legend(fontsize=7, loc='upper right')
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kic', type=int); ap.add_argument('mjd', type=float); ap.add_argument('dur_h', type=float)
    ap.add_argument('--out', default='diffimg'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--neighbour', nargs='*', default=[])
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    p = tpf_for(a.kic, a.mjd, a.cache)
    res, img_out, diff, snr, inap, cd, tg, nbs = analyse(p, a.mjd, a.dur_h, a.neighbour)
    res.update(kic=a.kic, mjd=a.mjd, dur_h=a.dur_h)
    title = (f"KIC {a.kic} MJD {a.mjd} Q{res['quarter']}: depth {res['depth_ppm']} ppm, peak SNR {res['peak_snr']}, "
             f"corr {res['corr']}, diff centroid {res['offset_from_target_arcsec']}\" from target "
             f"({res['offset_from_target_sigma']} sigma)")
    plot(os.path.join(a.out, f'{a.kic}_diff.png'), title, img_out, diff, snr, inap, cd, tg, nbs)
    json.dump(res, open(os.path.join(a.out, f'{a.kic}_diff.json'), 'w'), indent=1)
    print(json.dumps(res))


if __name__ == '__main__':
    sys.exit(main())
