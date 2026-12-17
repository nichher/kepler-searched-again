#!/usr/bin/env python3
"""Follow-up of a few glow-search (phase-curve) candidates, one star at a time.

For each (kic, period_d):
  1. amplitudes per Kepler year (Q0-4, Q5-8, Q9-12, Q13-17) in PDCSAP and SAP: harmonics 1 and 2 at P fitted with
     per-segment trends removed (glow_search.detrend), red-noise-scaled errors (glow_search.residual_red);
     BEER amplitudes with the phase fixed by the full-mission PDC fit, so years are comparable; chi2 of the year
     4-vectors against their mean (consistency); SAP/PDC amplitude ratio against the median CROWDSAP (on target:
     SAP_rel = CROWDSAP x PDC_rel).
  2. rotation: the strongest 0.1-30 d Lomb-Scargle period of the detrended PDC flux, its relation to P, P/2, 2P, and
     the published rotation catalogues (McQuillan+ 2014, Santos+ 2019 and 2021, VizieR) at the star.
  3. pixel amplitude map at P: every long-cadence TPF; each pixel's flux detrended per segment and regressed on the
     full-mission PDC phase model m(t) (relative flux). On target, a_pix = img_pix (the pixel follows the star);
     for a contaminant the map is concentrated on the contaminant. Quarters are grouped by module, output, stamp
     shape and target pixel (Kepler turns by 90 deg each quarter); per group: ratio of summed map to summed image
     in the aperture, correlation of map and image, and the source position by a Gaussian-PSF fit to the map
     (diff_image_periodic.psf_fit), errors by a block bootstrap over cycles. Groups combined on the sky.
  4. Gaia DR3 within 30 arcsec: separation, G, delta G, whether in the optimal aperture of any quarter, distance to
     the map position, and the intrinsic amplitude the neighbour would need to produce the observed SAP signal.
Writes OUT/glow_followup.json and OUT/KIC_map.png per star.

Usage: glow_followup.py --stars kic:period[,kic:period...] --cache DIR --out DIR
"""
import argparse, io, json, math, os, sys, urllib.parse, urllib.request
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glow_search as gs  # noqa: E402
import glow_vet as gv  # noqa: E402
from vet_events import fetch  # noqa: E402
import diff_image_periodic as dip  # noqa: E402

YEARS = ((0, 4), (5, 8), (9, 12), (13, 17))
NBOOT = 200


def fit4(t, y, q, P, t0):
    seg = gs.segments(t, q)
    r, k = gs.detrend(t, y, seg)
    t, r, q = t[k], r[k], q[k]
    dy = gs.quarter_noise(r, q)
    c, cov, dc = gs.harmonic_fit(t, r, dy, P, (1, 2), t0)
    red = gs.residual_red(t - t0, r, dy, 1.0 / P)[0] if t.size > 2000 else 1.0
    red = red if np.isfinite(red) else 1.0
    return np.array(c[1:5]), np.array(cov)[1:5, 1:5] * red, dict(t=t, r=r, q=q, dy=dy)


def beer(c4, cov4, phi0):
    Ar, Ab, Ae, _ = gs.beer_from_coeffs(*c4, phi0)
    # linear in c4 for a fixed phi0: propagate the covariance
    cph, sph, c2, s2 = math.cos(phi0), math.sin(phi0), math.cos(2 * phi0), math.sin(2 * phi0)
    J = np.array([[-cph, -sph, 0, 0], [-sph, cph, 0, 0], [0, 0, -c2, -s2]])
    e = np.sqrt(np.diag(J @ cov4 @ J.T))
    return dict(A_refl=Ar * 1e6, A_beam=Ab * 1e6, A_ellip=Ae * 1e6, e_refl=e[0] * 1e6, e_beam=e[1] * 1e6,
                e_ellip=e[2] * 1e6)


def amplitudes(v, P):
    t0 = float(np.median(v['t']))
    cp, covp, dp = fit4(v['t'], v['pdc'], v['q'], P, t0)
    phi0 = gs.beer_from_coeffs(*cp)[3]
    out = dict(full_pdc=beer(cp, covp, phi0))
    cs, covs, _ = fit4(v['t'], v['sap'], v['q'], P, t0)
    out['full_sap'] = beer(cs, covs, phi0)
    a_p, a_s = np.hypot(*cp[:2]) + np.hypot(*cp[2:]), np.hypot(*cs[:2]) + np.hypot(*cs[2:])
    out['sap_over_pdc'] = round(float(a_s / a_p), 3) if a_p > 0 else np.nan
    out['crowdsap_median'] = round(float(np.median(v['crowdsap'])), 4) if v['crowdsap'].size else np.nan
    years, vecs, covs_ = [], [], []
    for lo, hi in YEARS:
        s = (v['q'] >= lo) & (v['q'] <= hi)
        if s.sum() < 3000:
            continue
        row = dict(quarters=f'Q{lo}-{hi}')
        for name in ('pdc', 'sap'):
            c, cv, _ = fit4(v['t'][s], v[name][s], v['q'][s], P, t0)
            row[name] = {k: round(x, 2) for k, x in beer(c, cv, phi0).items()}
            if name == 'pdc':
                vecs.append(c); covs_.append(cv)
        years.append(row)
    out['years'] = years
    if len(vecs) >= 2:
        W = [np.linalg.pinv(c) for c in covs_]
        m = np.linalg.solve(sum(W), sum(w @ x for w, x in zip(W, vecs)))
        chi = float(sum((x - m) @ w @ (x - m) for w, x in zip(W, vecs)))
        out['year_chi2'] = round(chi, 1); out['year_dof'] = 4 * (len(vecs) - 1)
    # the full-mission PDC model, relative flux, for the pixel regression
    w = 2 * np.pi / P
    out['_model'] = lambda tt: (cp[0] * np.cos(w * (tt - t0)) + cp[1] * np.sin(w * (tt - t0)) +
                                cp[2] * np.cos(2 * w * (tt - t0)) + cp[3] * np.sin(2 * w * (tt - t0)))
    out['_resid'] = dp
    return out


def rotation(dp, P):
    from astropy.timeseries import LombScargle
    t, r = dp['t'], dp['r']
    b = np.floor((t - t.min()) / 0.04).astype(int)
    cnt = np.bincount(b); ok = cnt > 0
    tb, yb = np.bincount(b, t)[ok] / cnt[ok], np.bincount(b, r)[ok] / cnt[ok]
    T = tb.max() - tb.min()
    f = np.arange(1 / 30.0, 1 / 0.1, 1 / (5 * T))
    p = LombScargle(tb, yb).power(f, method='fast')
    order = np.argsort(p)[::-1]
    peaks = []
    for i in order:
        if all(abs(f[i] - f[j]) > 5 / T for j in peaks):
            peaks.append(i)
        if len(peaks) == 5:
            break
    rel = lambda pr: [lab for m, lab in ((1, 'P'), (0.5, 'P/2'), (2, '2P'), (1 / 3, 'P/3')) if abs(P * m / pr - 1) < 0.01]
    return [dict(period_d=round(1 / f[i], 5), power=round(float(p[i]), 4), rel=' '.join(rel(1 / f[i]))) for i in peaks]


def _get(url, timeout=60):
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return r.read().decode()


def rot_catalogues(kic):
    out = {}
    for name, cat, col in (('McQuillan2014', 'J/ApJS/211/24/table1', 'Prot'),
                           ('Santos2019', 'J/ApJS/244/21/table1', 'Prot'),
                           ('Santos2021', 'J/ApJS/255/17/table1', 'Prot')):
        try:
            q = (f'https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source={urllib.parse.quote(cat)}'
                 f'&KIC={kic}&-out={col}&-out.max=5')
            lines = [l for l in _get(q).splitlines() if l and not l.startswith('#')]
            vals = [l.strip() for l in lines[3:] if l.strip() and l.strip()[0].isdigit()]
            out[name] = vals[0] if vals else None
        except Exception as e:  # noqa: BLE001
            out[name] = f'error {type(e).__name__}'
    return out


def gaia(ra, dec, radius_arcsec=30.0):
    adql = (f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec}))*3600 AS sep "
            f"FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {ra}, {dec}, {radius_arcsec / 3600})) ORDER BY sep")
    url = 'https://gea.esac.esa.int/tap-server/tap/sync?' + urllib.parse.urlencode(
        dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=adql))
    import csv
    return list(csv.DictReader(io.StringIO(_get(url, 120))))


def pixel_map(kic, P, model, cache):
    from astropy.io import fits
    from astropy.wcs import WCS
    qs = []
    for path in dip.all_tpfs(kic, cache):
        with fits.open(path) as h:
            d = h[1].data
            t, flux, ql = np.asarray(d['TIME'], float), d['FLUX'].astype(float), d['QUALITY']
            ap = np.asarray(h[2].data); hdr2 = h[2].header; h0 = h[0].header
        shape = flux.shape[1:]
        F = flux.reshape(len(t), -1)
        good = (ql == 0) & np.isfinite(t) & np.all(np.isfinite(F) | (ap.reshape(-1) == 0), axis=1)
        if good.sum() < 1000:
            continue
        t, F = t[good], np.nan_to_num(F[good])
        qn = np.full(t.size, int(h0.get('QUARTER', -1)))
        seg = gs.segments(t, qn)
        R = np.empty_like(F)
        for j in range(F.shape[1]):
            R[:, j] = gs.detrend(t, F[:, j], seg)[0] if np.any(F[:, j]) else 0.0
        m = model(t)
        blk = np.floor((t - t.min()) / max(P, 1.0)).astype(int)
        nb = blk.max() + 1
        num = np.zeros((nb, F.shape[1])); den = np.zeros(nb)
        np.add.at(num, blk, m[:, None] * R); np.add.at(den, blk, m * m)
        wcs = WCS(hdr2)
        ra_t, dec_t = h0.get('RA_OBJ'), h0.get('DEC_OBJ')
        xt, yt = np.array(wcs.all_world2pix([[ra_t, dec_t]], 0))[0]
        qs.append(dict(quarter=h0.get('QUARTER'), module=h0.get('MODULE'), output=h0.get('OUTPUT'), shape=shape,
                       ap=ap, wcs=wcs, radec=(ra_t, dec_t), target_px=(float(xt), float(yt)), num=num, den=den,
                       img=np.median(F, 0)))
    groups = {}
    for q in qs:
        key = (q['module'], q['output'], q['shape'], tuple(np.round(np.array(q['target_px']) / 0.05).astype(int)))
        groups.setdefault(key, []).append(q)
    rng = np.random.default_rng(11)
    res, images = [], []
    for key in sorted(groups, key=str):
        g = groups[key]; q0 = g[0]; shape = q0['shape']
        num = np.vstack([q['num'] for q in g]); den = np.concatenate([q['den'] for q in g])
        img = np.mean([q['img'] for q in g], 0).reshape(shape)
        inap = (q0['ap'] & 2) > 0
        ys, xs = np.where(inap)
        if not ys.size:
            continue
        box = np.zeros_like(inap)
        box[max(0, ys.min() - 1):ys.max() + 2, max(0, xs.min() - 1):xs.max() + 2] = True
        amap = (num.sum(0) / den.sum()).reshape(shape)
        boots = []
        for _ in range(NBOOT):
            i = rng.integers(0, len(den), len(den))
            boots.append((num[i].sum(0) / den[i].sum()).reshape(shape))
        boots = np.array(boots)
        sig = boots.std(0, ddof=1)
        ratio = float(amap[inap].sum() / img[inap].sum())
        ratio_e = float(np.std([b[inap].sum() / img[inap].sum() for b in boots], ddof=1))
        corr = float(np.corrcoef(img[box], amap[box])[0, 1])
        width = dip.psf_width(img, box)
        wpix = 1.0 / np.where(sig > 0, sig, np.inf) ** 2
        cx0, cy0 = dip.wmean(img, np.where(box, np.clip(img, 0, None), 0.0))
        sx, sy = dip.psf_fit(amap, wpix, box, width, cx0, cy0)
        bs = []
        for b in boots[:60]:
            bx, by = dip.psf_fit(b, wpix, box, width, cx0, cy0)
            bs.append(dip.sky_offset(q0['wcs'], q0['radec'], bx, by))
        bs = np.array(bs)
        e_, n_ = dip.sky_offset(q0['wcs'], q0['radec'], sx, sy)
        ee, en = np.nanstd(bs, 0)
        r = dict(quarters=[q['quarter'] for q in g], module=q0['module'], output=q0['output'],
                 map_over_image_in_aperture=round(ratio, 3), err=round(ratio_e, 3),
                 snr=round(ratio / ratio_e, 1) if ratio_e > 0 else np.nan, corr=round(corr, 3),
                 psf=dict(east_arcsec=round(e_, 3), north_arcsec=round(n_, 3), err_east=round(float(ee), 3),
                          err_north=round(float(en), 3)))
        res.append(r)
        images.append((r, amap / np.where(sig > 0, sig, np.inf), inap, q0['target_px'], (sx, sy), q0))
    out = dict(groups=res, psf=dip.combine(res, 'psf'))
    w = np.array([1 / max(g['err'], 1e-6) ** 2 for g in res])
    if res:
        out['map_over_image'] = round(float(np.sum(w * [g['map_over_image_in_aperture'] for g in res]) / w.sum()), 3)
        out['map_over_image_err'] = round(float(1 / np.sqrt(w.sum())), 3)
    return out, images


def plot(path, title, pm, images, nbrs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    best = sorted(images, key=lambda x: -(x[0]['snr'] if np.isfinite(x[0]['snr']) else 0))[:4]
    fig, ax = plt.subplots(1, len(best) + 1, figsize=(3.6 * (len(best) + 1), 3.8))
    ax = np.atleast_1d(ax)
    for a, (g, snr, inap, tg, sh, q0) in zip(ax, best):
        v = np.nanmax(np.abs(snr)) or 1
        mm = a.imshow(snr, origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
        fig.colorbar(mm, ax=a, fraction=0.046)
        yy, xx = np.where(inap)
        a.plot(xx, yy, 's', mfc='none', mec='k', ms=6, alpha=0.4)
        a.plot(*tg, 'r*', ms=13, mec='k'); a.plot(*sh, 'g+', ms=12, mew=2)
        for n in nbrs[1:]:
            px = np.array(q0['wcs'].all_world2pix([[float(n['ra']), float(n['dec'])]], 0))[0]
            a.plot(*px, 'o', mfc='none', mec='orange', ms=9)
        a.set_title(f"Q{','.join(map(str, g['quarters']))[:20]} map/img {g['map_over_image_in_aperture']}", fontsize=8)
    a = ax[-1]
    for g in pm['groups']:
        m = g['psf']
        a.errorbar(m['east_arcsec'], m['north_arcsec'], xerr=m['err_east'], yerr=m['err_north'], fmt='o', alpha=.4)
    for n in nbrs[1:]:
        a.plot(n['east_arcsec'], n['north_arcsec'], 'o', mfc='none', mec='orange', ms=12, mew=2)
    a.plot(0, 0, 'r*', ms=14, mec='k'); a.set_xlim(15, -15); a.set_ylim(-15, 15)
    a.set_xlabel('east (arcsec)'); a.set_ylabel('north (arcsec)'); a.set_title('map source position', fontsize=9)
    fig.suptitle(title, fontsize=9); fig.tight_layout(); fig.savefig(path, dpi=90); plt.close(fig)


def one(kic, P, cache, outdir):
    o = dict(kic=kic, period_d=P)
    files = fetch(kic, cache)
    v = gv.load_vet(files)
    amp = amplitudes(v, P)
    model, dp = amp.pop('_model'), amp.pop('_resid')
    o['amplitudes'] = {k: (round(x, 2) if isinstance(x, float) else x) for k, x in amp.items()} | {
        'full_pdc': {k: round(x, 2) for k, x in amp['full_pdc'].items()},
        'full_sap': {k: round(x, 2) for k, x in amp['full_sap'].items()}}
    o['rotation_ls'] = rotation(dp, P)
    o['rotation_catalogues'] = rot_catalogues(kic)
    try:
        pm, images = pixel_map(kic, P, model, cache)
        o['pixel_map'] = pm
    except Exception as e:  # noqa: BLE001
        o['pixel_map'] = f'error {type(e).__name__}: {e}'[:200]; images = []
    try:
        from astropy.io import fits
        h0 = fits.getheader(files[0])
        ra, dec, kepmag = float(h0['RA_OBJ']), float(h0['DEC_OBJ']), h0.get('KEPMAG')
        rows = gaia(ra, dec)
        g0 = rows[0] if rows else None
        nb = []
        amp_obs = max(abs(amp['full_sap'][k]) for k in ('A_refl', 'A_beam', 'A_ellip')) * 1e-6
        for r in rows:
            sep = float(r['sep'])
            e = (float(r['ra']) - ra) * math.cos(math.radians(dec)) * 3600; n = (float(r['dec']) - dec) * 3600
            dG = float(r['phot_g_mean_mag']) - float(g0['phot_g_mean_mag']) if r['phot_g_mean_mag'] and g0['phot_g_mean_mag'] else np.nan
            share = 1 / (1 + 10 ** (0.4 * dG)) if np.isfinite(dG) else np.nan
            item = dict(source_id=r['source_id'], ra=r['ra'], dec=r['dec'], sep_arcsec=round(sep, 2),
                        east_arcsec=round(e, 2), north_arcsec=round(n, 2), G=r['phot_g_mean_mag'],
                        dG=round(dG, 2) if np.isfinite(dG) else None, ruwe=r['ruwe'], parallax=r['parallax'],
                        flux_share=round(share, 5) if np.isfinite(share) else None,
                        needed_intrinsic_amp=round(amp_obs / share, 5) if share and np.isfinite(share) else None)
            if isinstance(o.get('pixel_map'), dict) and o['pixel_map'].get('psf'):
                c = o['pixel_map']['psf']
                item['dist_to_map_arcsec'] = round(float(math.hypot(c['east_arcsec'] - e, c['north_arcsec'] - n)), 2)
            in_ap = False
            for (g, _, inap, _, _, q0) in images:
                x, y = np.array(q0['wcs'].all_world2pix([[float(r['ra']), float(r['dec'])]], 0))[0]
                xi, yi = int(round(x)), int(round(y))
                if 0 <= yi < inap.shape[0] and 0 <= xi < inap.shape[1] and inap[yi, xi]:
                    in_ap = True
            item['in_aperture'] = in_ap
            nb.append(item)
        o['gaia'] = nb
    except Exception as e:  # noqa: BLE001
        o['gaia'] = f'error {type(e).__name__}: {e}'[:200]; nb = []
    if images:
        plot(os.path.join(outdir, f'KIC{kic}_map.png'), f'KIC {kic} P={P} d: pixel amplitude map (SNR)',
             o['pixel_map'], images, nb if isinstance(nb, list) else [])
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stars', required=True); ap.add_argument('--cache', required=True); ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    res = []
    for s in a.stars.split(','):
        k, p = s.split(':')
        try:
            r = one(int(k), float(p), a.cache, a.out)
        except Exception as e:  # noqa: BLE001
            import traceback; traceback.print_exc()
            r = dict(kic=int(k), period_d=float(p), error=f'{type(e).__name__}: {e}'[:300])
        res.append(r)
        print(json.dumps(r, default=str)[:3000], flush=True)
        json.dump(res, open(os.path.join(a.out, 'glow_followup.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
