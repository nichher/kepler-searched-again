"""Pixel-level companion search and contrast curves around stars in Roman WFI L2 images.

usage: blend_image.py TARGETS.csv OUTDIR FP.json [FP.json ...]
  TARGETS.csv: id,ra,dec[,kepmag]  (degrees; kepmag only used with BI_FORCE=1 to start the flux of a saturated host). For each target, every covering exposure (capped by BI_MAXPF per
  program+filter, default 2) is downloaded from the public AWS bucket (L2 ASDF ~200 MB + L4 catalog),
  processed and deleted. Needs: numpy, scipy, pandas, pyarrow, asdf, lz4, matplotlib (Path).
Per exposure:
  1. local pixel->sky affine from the L4 catalog (ra_psf/dec_psf vs x_psf/y_psf of nearby stars);
  2. empirical PSF: median of registered, normalised stamps of isolated, unsaturated catalog stars nearby;
  3. fit the target (flux, sub-pixel position, background) on unsaturated pixels and subtract it
     (pixels with DQ bits 1 or 2 = do-not-use / saturated are excluded everywhere);
  4. matched-filter flux map of the residual; companions = peaks above 5 x the robust scatter of the map
     in their separation annulus and above 5 sigma from the error array; refined by a joint fit;
  5. contrast curve: delta-mag of a 5 x (annulus scatter) point source vs separation, 0.15-4.0".
Writes OUTDIR/<id>__<exposure>.json, one per target exposure. Fluxes are on the catalog psf_flux scale
(ratio of fitted PSF fluxes to catalog psf_flux for the PSF stars); magnitudes use the catalog
kron_abmag zeropoint (F146 etc. AB).
"""
import sys, os, io, csv, json, math, time, urllib.request, warnings
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import ndimage, optimize
from matplotlib.path import Path
warnings.filterwarnings('ignore')
import asdf

BASE = 'https://stpubdata.s3.amazonaws.com/roman/public'
H = 12                      # PSF stamp half-size (px)
KC = 3                      # matched-filter kernel half-size (px)
RMAX = 4.5                  # arcsec searched around the target
BAD = 1 | 2                 # DQ: do-not-use, saturated
MAXPF = int(os.environ.get('BI_MAXPF', 2))
FORCE = os.environ.get('BI_FORCE', '') == '1'   # fit the primary at the target (KIC) position instead of the nearest catalog source (saturated hosts missing from the catalog)


def fetch(url, tries=3):
    for k in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=300).read()
        except Exception as ex:
            err = ex; time.sleep(5 * (k + 1))
    raise err


def cutout(a, x, y, h):
    xi, yi = int(round(x)), int(round(y))
    if yi - h < 0 or xi - h < 0 or yi + h + 1 > a.shape[0] or xi + h + 1 > a.shape[1]:
        return None, xi, yi
    return a[yi - h:yi + h + 1, xi - h:xi + h + 1], xi, yi


def affine(cat, x0, y0, ra0, de0):
    """Least-squares (dE, dN) arcsec = A @ (dx, dy) from catalog stars within 400 px."""
    c = cat[np.isfinite(cat.ra_psf) & np.isfinite(cat.x_psf)]
    c = c[np.hypot(c.x_psf - x0, c.y_psf - y0) < 400]
    dx = (c.x_psf - x0).to_numpy(); dy = (c.y_psf - y0).to_numpy()
    dE = ((c.ra_psf - ra0) * math.cos(math.radians(de0)) * 3600).to_numpy(); dN = ((c.dec_psf - de0) * 3600).to_numpy()
    M = np.c_[dx, dy, np.ones_like(dx)]
    aE = np.linalg.lstsq(M, dE, rcond=None)[0]; aN = np.linalg.lstsq(M, dN, rcond=None)[0]
    return np.array([[aE[0], aE[1]], [aN[0], aN[1]]]), (aE[2], aN[2]), len(c)


def build_psf(d, dq, cat, x0, y0, zp):
    mag = zp - 2.5 * np.log10(np.clip(cat.psf_flux.to_numpy(), 1e-30, None))
    c = cat.assign(mag=mag)
    c = c[np.isfinite(c.x_psf) & (np.hypot(c.x_psf - x0, c.y_psf - y0) < 700) & (np.hypot(c.x_psf - x0, c.y_psf - y0) > 30)
          & (c.mag > 16.5) & (c.mag < 20.5)]
    xs = cat.x_psf.to_numpy(); ys = cat.y_psf.to_numpy(); fl = cat.psf_flux.to_numpy()
    stamps, used = [], []
    for _, s in c.sort_values('mag').iterrows():
        r = np.hypot(xs - s.x_psf, ys - s.y_psf)
        if np.any((r > 0.5) & (r < 25) & (fl > 0.02 * s.psf_flux)):
            continue                                   # a neighbour inside the stamp
        st, xi, yi = cutout(d, s.x_psf, s.y_psf, H + 2); q, _, _ = cutout(dq, s.x_psf, s.y_psf, H + 2)
        if st is None or np.any(q & 2):
            continue                                   # saturated anywhere in the stamp
        badp = ((q & 1) > 0) | ~np.isfinite(st)
        if badp[H - 1:H + 6, H - 1:H + 6].any() or badp.mean() > 0.05:
            continue                                   # bad pixel in the core, or too many bad pixels
        st = np.where(badp, np.nan, st)
        st = st - np.nanmedian(np.r_[st[0], st[-1], st[:, 0], st[:, -1]])
        sh = (yi - s.y_psf, xi - s.x_psf)
        msk = ndimage.shift((~badp).astype(float), sh, order=1, mode='constant')[2:-2, 2:-2]
        st = ndimage.shift(np.where(badp, 0.0, st), sh, order=3, mode='nearest')[2:-2, 2:-2]
        st[msk < 0.99] = np.nan
        tot = np.nansum(st[H - 6:H + 7, H - 6:H + 7])     # normalise on the inner 13x13 (bad pixels only outside the core)
        if tot <= 0:
            continue
        stamps.append(st / tot); used.append(s.psf_flux / tot)
        if len(stamps) >= 40:
            break
    if len(stamps) < 5:
        return None, None, len(stamps)
    P = np.nanmedian(stamps, 0); P = np.where(np.isfinite(P), P, 0.0); P /= P.sum()
    kin = float(P[H - 6:H + 7, H - 6:H + 7].sum())      # inner-13x13 fraction of the unit-sum PSF
    # stamps were normalised on the inner 13x13, so catalog flux = used * (fitted total flux * kin)
    return P, float(np.median(used)) * kin, len(stamps)


def shifted(P, dx, dy, shape, cx, cy):
    """PSF P centred at (cx+dx, cy+dy) in an array of `shape` (pixel indices)."""
    out = np.zeros(shape)
    xi, yi = int(round(cx + dx)), int(round(cy + dy))
    S = ndimage.shift(P, (cy + dy - yi, cx + dx - xi), order=3, mode='constant')
    y0, x0 = yi - H, xi - H
    ya, xa = max(0, y0), max(0, x0); yb, xb = min(shape[0], y0 + 2 * H + 1), min(shape[1], x0 + 2 * H + 1)
    if yb > ya and xb > xa:
        out[ya:yb, xa:xb] = S[ya - y0:yb - y0, xa - x0:xb - x0]
    return out


def fit_sources(img, w, P, cx, cy, srcs, prior=None):
    """Joint fit: background + sum F_i PSF(x_i, y_i). srcs: list of (dx, dy, F) starting values (relative to cx, cy)."""
    n = len(srcs)
    def model(p):
        m = np.full(img.shape, p[0])
        for i in range(n):
            m += p[1 + 3 * i] * shifted(P, p[2 + 3 * i], p[3 + 3 * i], img.shape, cx, cy)
        return m
    p0 = [0.0]
    for dx, dy, F in srcs:
        p0 += [F, dx, dy]
    def fun(p):
        r = ((model(p) - img) * w).ravel()
        if prior is not None:                              # keep the primary within `sig` pixels of its expected position (prior = (x, y, sig))
            r = np.r_[r, (p[2] - prior[0]) / prior[2] * 1e3 * float(np.median(np.abs(w[w > 0]))), (p[3] - prior[1]) / prior[2] * 1e3 * float(np.median(np.abs(w[w > 0])))]
        return r
    res = optimize.least_squares(fun, p0, x_scale='jac', max_nfev=400)
    return res.x, model(res.x)


def analyse(tid, ra0, de0, d, dq, err, cat, prog, filt, expname, kp=None):
    good = (cat.kron_flux > 0) & np.isfinite(cat.kron_abmag)
    zp = float(np.nanmedian(cat.kron_abmag[good] + 2.5 * np.log10(cat.kron_flux[good])))
    cat = cat.assign(ra_psf=cat.ra_psf.where(np.isfinite(cat.ra_psf), cat.ra), dec_psf=cat.dec_psf.where(np.isfinite(cat.dec_psf), cat.dec))
    s = np.hypot((cat.ra_psf - ra0) * math.cos(math.radians(de0)) * 3600, (cat.dec_psf - de0) * 3600)
    if not np.isfinite(s).any() or s.min() > 2.0:
        return dict(id=tid, exp=expname, status='no catalog source within 2" of the target')
    t = cat.loc[s.idxmin()]
    A, (oE, oN), nA = affine(cat, t.x_psf, t.y_psf, ra0, de0)
    pixscale = math.sqrt(abs(np.linalg.det(A)))
    P, fscale, npsf = build_psf(d, dq, cat, t.x_psf, t.y_psf, zp)
    if P is None:
        return dict(id=tid, exp=expname, status=f'PSF build failed ({npsf} stars)')
    R = int(math.ceil(RMAX / pixscale)) + H + 2
    img, xi, yi = cutout(d, t.x_psf, t.y_psf, R); q, _, _ = cutout(dq, t.x_psf, t.y_psf, R); e, _, _ = cutout(err, t.x_psf, t.y_psf, R)
    if img is None:
        return dict(id=tid, exp=expname, status='target too close to the detector edge')
    bad = ((q & BAD) > 0) | ~np.isfinite(img) | ~np.isfinite(e) | (e <= 0)
    w = np.where(bad, 0.0, 1.0 / np.where(bad, 1.0, e))
    img = np.where(bad, 0.0, img)
    nsat = int(((q & 2) > 0)[R - 3:R + 4, R - 3:R + 4].sum())
    if FORCE:                                              # saturated bleed trails are not always flagged in DQ: mask the bright core and its trail by value (pixels above 3% of the peak within 20 px, dilated 3 px)
        kxp, kyp = R + t.x_psf - xi, R + t.y_psf - yi
        box = img[R - 15:R + 16, R - 15:R + 16]; thr = 0.03 * np.nanmax(box)
        core = (img > thr) & (np.hypot(*np.mgrid[:img.shape[0], :img.shape[1]] - R) < 20)
        if core.sum() >= 4:
            core = ndimage.binary_dilation(core, iterations=3); bad |= core; w = np.where(bad, 0.0, w); nsat = max(nsat, int(core.sum()))
        img = np.where(bad, 0.0, img)
    cx = cy = float(R)
    kx, ky = cx + t.x_psf - xi, cy + t.y_psf - yi          # pixel position of the catalog source
    F0 = float(t.psf_flux) / fscale if t.psf_flux > 0 else float(img[R - 2:R + 3, R - 2:R + 3].sum())
    if FORCE:                                              # KIC position in pixels: dE,dN = A (dx,dy) + o  ->  (dx,dy) = -A^-1 o for the star at dE=dN=0
        dk = -np.linalg.solve(A, np.array([oE, oN])); kx, ky = kx + dk[0], ky + dk[1]
        if kp is not None:                                 # start the flux from the Kepler magnitude (F146 ~ Kp - 0.8 for FGK dwarfs): the masked core carries no flux information
            F0 = 10 ** (-0.4 * (kp - 0.8 - zp)) / fscale
        else:
          F0 = max(F0, 5.0 * float(np.clip(img[int(round(ky)) - 8:int(round(ky)) + 9, int(round(kx)) - 8:int(round(kx)) + 9], 0, None).sum()))
    p, m1 = fit_sources(img, w, P, kx, ky, [(0.0, 0.0, F0)], prior=(0.0, 0.0, 3.0) if FORCE else None)
    Fp = p[1]; px, py = kx + p[2], ky + p[3]
    resid = (img - m1) * (w > 0)
    # matched filter on the residual
    iv = w ** 2
    K = P[H - KC:H + KC + 1, H - KC:H + KC + 1]          # compact core kernel: the masked primary core stays local
    num = ndimage.correlate(resid * iv, K, mode='constant'); den = ndimage.correlate(iv, K ** 2, mode='constant')
    with np.errstate(divide='ignore', invalid='ignore'):
        f = num / den; ferr = 1.0 / np.sqrt(den)
    KFRAC = float(K.sum())
    yy, xx = np.mgrid[:img.shape[0], :img.shape[1]]
    dxp, dyp = xx - px, yy - py
    sepmap = np.hypot(*(A @ np.vstack([dxp.ravel(), dyp.ravel()]))).reshape(img.shape)
    cov = ndimage.correlate((w > 0).astype(float), K ** 2, mode='constant') / float((K ** 2).sum())
    ok = np.isfinite(f) & np.isfinite(ferr) & (cov > 0.7)       # at least 70% of the kernel weight on usable pixels
    edges = np.arange(0.15, 4.05, 0.1)
    curve, scat = [], np.full(img.shape, np.nan)
    for a, b in zip(edges[:-1], edges[1:]):
        sel = ok & (sepmap >= a) & (sepmap < b)
        if sel.sum() < 8:
            continue
        v = f[sel]; sd = 1.4826 * np.median(np.abs(v - np.median(v)))
        scat[sel] = sd
        lim = 5 * sd
        # matched-filter flux is on the compact-kernel scale: convert to total flux with the kernel's flux fraction
        # injection-recovery (inject_test.py): the matched-filter flux is already total flux; at >= 0.6" the 5-sigma curve is
        # then 0.0-0.5 mag conservative, below 0.6" self-subtraction by the primary fit makes it optimistic, so inside 0.6"
        # the compact-kernel fraction is kept as a conservative penalty and the curve starts at 0.5"
        lm = lim / Fp if 0.5 * (a + b) >= 0.6 else lim / (Fp * KFRAC)
        if 0.5 * (a + b) >= 0.5:
            curve.append([round(0.5 * (a + b), 3), round(float(-2.5 * math.log10(lm)) if lim > 0 else 99.0, 3)])
    snr = np.where(ok, f / scat, 0); snr2 = np.where(ok, f / ferr, 0)
    peaks = (snr > 5) & (snr2 > 5) & (sepmap > 0.15) & (sepmap < RMAX) & (f == ndimage.maximum_filter(np.where(ok, f, -np.inf), size=5))
    comps = []
    cand = sorted(zip(yy[peaks], xx[peaks]), key=lambda c: -f[c])[:10]
    if cand:
        srcs = [(px - cx, py - cy, Fp)] + [(c[1] - cx, c[0] - cy, float(f[c])) for c in cand]
        pj, _ = fit_sources(img, w, P, cx, cy, srcs)
        Fp = pj[1]; px, py = cx + pj[2], cy + pj[3]
        for i, c in enumerate(cand):
            Fc, dx, dy = pj[4 + 3 * i], pj[5 + 3 * i] - pj[2], pj[6 + 3 * i] - pj[3]
            dE, dN = A @ np.array([dx, dy])
            if Fc <= 0:
                continue
            comps.append(dict(sep=round(float(math.hypot(dE, dN)), 3), pa=round(float(math.degrees(math.atan2(dE, dN)) % 360), 1),
                              dE=round(float(dE), 3), dN=round(float(dN), 3), dmag=round(float(-2.5 * math.log10(Fc / Fp)), 3),
                              snr=round(float(snr[c]), 1), mag=round(zp - 2.5 * math.log10(Fc * fscale), 3)))
    pE, pN = A @ np.array([px - (cx + t.x_psf - xi), py - (cy + t.y_psf - yi)])   # offset of the fitted primary from the catalog source
    return dict(id=tid, exp=expname, prog=prog, filt=filt, status='ok', zp=round(zp, 4), pixscale=round(pixscale, 5), n_affine=nA,
                n_psf_stars=npsf, primary_mag=round(zp - 2.5 * math.log10(Fp * fscale), 3), primary_mag_cat=round(zp - 2.5 * math.log10(max(t.psf_flux, 1e-30)), 3),
                primary_ra=float(t.ra_psf + (pE / 3600) / math.cos(math.radians(de0))), primary_dec=float(t.dec_psf + pN / 3600),
                n_saturated_core=nsat, companions=sorted(comps, key=lambda c: c['sep']), contrast=curve)


def main():
    tg = list(csv.DictReader(open(sys.argv[1]))); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
    fps = [e for f in sys.argv[3:] for e in json.load(open(f)) if len(e.get('poly', [])) == 8]
    xy = np.array([[float(t['ra']), float(t['dec'])] for t in tg])
    need = {}
    for e in fps:
        p = np.array(e['poly'], float).reshape(4, 2); lo, hi = p.min(0), p.max(0)
        m = np.where((xy[:, 0] >= lo[0]) & (xy[:, 0] <= hi[0]) & (xy[:, 1] >= lo[1]) & (xy[:, 1] <= hi[1]))[0]
        for i in (m[Path(p).contains_points(xy[m])] if len(m) else []):
            need.setdefault(e['n'], []).append(int(i))
    # cap exposures per (target, program, filter)
    count, plan = {}, {}
    for n in sorted(need):
        for i in need[n]:
            k = (i, n[2:6], n.split('_')[-2]); count[k] = count.get(k, 0) + 1
            if MAXPF and count[k] > MAXPF:
                continue
            plan.setdefault(n, []).append(i)
    print(f'{len(tg)} targets, {len(plan)} images', flush=True)
    for k, n in enumerate(sorted(plan)):
        todo = [i for i in plan[n] if not os.path.exists(f"{out}/{tg[i]['id']}__{n.replace('_cal.asdf', '')}.json")]
        if not todo:
            continue
        prog, filt = n[2:6], n.split('_')[-2]
        try:
            cat = pq.read_table(io.BytesIO(fetch(f"{BASE}/{prog}/L4/{n.replace('_cal.asdf', '_cat.parquet')}"))).to_pandas()
            tmp = f'{out}/_tmp.asdf'; open(tmp, 'wb').write(fetch(f'{BASE}/{prog}/L2/{n}'))
            with asdf.open(tmp, lazy_load=True, memmap=False) as af:
                rr = af.tree['roman']; d = np.asarray(rr['data'], float); dq = np.asarray(rr['dq']); er = np.asarray(rr['err'], float)
            os.remove(tmp)
        except Exception as ex:
            print('FAILED', n, repr(ex)[:200], flush=True); continue
        for i in todo:
            try:
                r = analyse(tg[i]['id'], float(tg[i]['ra']), float(tg[i]['dec']), d, dq, er, cat, prog, filt, n.replace('_cal.asdf', ''), float(tg[i]['kepmag']) if tg[i].get('kepmag') else None)
            except Exception as ex:
                r = dict(id=tg[i]['id'], exp=n, status='error ' + repr(ex)[:200])
            json.dump(r, open(f"{out}/{tg[i]['id']}__{n.replace('_cal.asdf', '')}.json", 'w'))
        print(k + 1, '/', len(plan), n, flush=True)


if __name__ == '__main__':
    main()
