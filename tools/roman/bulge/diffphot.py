"""Difference-image photometry on a small Roman WFI cutout time series (one detector, one pointing group).

Steps (all per cutout, numpy/scipy only):
  1. Frame offsets: catalogue positions of each frame matched to a reference frame by offset voting, then the
     median offset of the matched stars (precision ~0.02 px with ~80 stars). Frames are dithered by a few px.
  2. Each frame is resampled onto the reference grid (cubic spline shift; bad pixels are masked and the mask
     is shifted too).
  3. Reference image: sigma-clipped mean of the resampled frames.
  4. Per frame, a Bramich (2008) delta-basis kernel (KxK pixels) plus a constant background is fitted by
     weighted least squares so that K*REF + bg matches the frame; D = frame - (K*REF + bg). The kernel sum is
     the frame's photometric scale (transparency / zero point) and is divided out.
  5. Empirical PSF of the reference image from bright isolated stars (normalised to unit sum inside R_NORM px).
  6. For each catalogue star: flux change dF(t) by a fixed-position PSF fit on D(t) with weights 1/err^2;
     reference flux F_ref from a PSF fit on REF (local background); light curve f(t) = 1 + dF(t)/F_ref.
     Formal errors from the err array; lc.py rescales them to the empirical scatter.
Returns a dict of arrays; see run().
Roman WFI is undersampled at F146 (PSF FWHM ~1.2 px), so resampling leaves aliasing residuals near bright
stars; these set the floor for bright stars and are measured, not modelled (docs/roman_bulge.md).
"""
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

R_NORM = 6.0


def vote_offset(a, b, R=40, tol=1.5):
    """Offset (dx, dy) such that a ~ b + (dx, dy); a, b: (n,2) positions. Returns dx, dy, n_matched."""
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan, 0
    dx = (a[:, None, 0] - b[None, :, 0]).ravel()
    dy = (a[:, None, 1] - b[None, :, 1]).ravel()
    m = (np.abs(dx) < R) & (np.abs(dy) < R)
    H, xe, ye = np.histogram2d(dx[m], dy[m], bins=2 * R, range=[[-R, R], [-R, R]])
    i, j = np.unravel_index(H.argmax(), H.shape)
    cx, cy = xe[i] + 0.5, ye[j] + 0.5
    s = m & (np.abs(dx - cx) < tol) & (np.abs(dy - cy) < tol)
    if s.sum() < 3:
        return np.nan, np.nan, int(s.sum())
    mx, my = np.median(dx[s]), np.median(dy[s])
    s = m & (np.abs(dx - mx) < 0.3) & (np.abs(dy - my) < 0.3)  # refine
    return float(np.median(dx[s])), float(np.median(dy[s])), int(s.sum())


def shift_masked(img, bad, dx, dy):
    """Resample img (bad pixels masked) by (-dx, -dy) so frame coordinates map onto the reference grid."""
    a = np.where(bad, np.nanmedian(img), img).astype(np.float64)
    out = ndimage.shift(a, (-dy, -dx), order=3, mode='nearest', prefilter=True)
    mb = ndimage.shift(bad.astype(float), (-dy, -dx), order=1, mode='constant', cval=1.0) > 0.01
    mb = ndimage.binary_dilation(mb, iterations=1)
    return out, mb


def clipped_mean(stack, mask, nsig=3.0, it=3):
    x = np.where(mask, np.nan, stack)
    for _ in range(it):
        med = np.nanmedian(x, 0)
        sd = 1.4826 * np.nanmedian(np.abs(x - med), 0)
        x = np.where(np.abs(x - med) > nsig * np.maximum(sd, 1e-6), np.nan, x)
    return np.nanmean(x, 0), np.isfinite(x).sum(0)


def fit_kernel(ref, img, w, K=5):
    """Bramich delta-basis kernel (K x K) + constant background. w: per-pixel weights (0 = masked)."""
    h = K // 2
    cols = []
    for dy in range(-h, h + 1):
        for dx in range(-h, h + 1):
            cols.append(np.roll(np.roll(ref, dy, 0), dx, 1))
    cols.append(np.ones_like(ref))
    sl = (slice(h, -h), slice(h, -h))
    A = np.stack([c[sl].ravel() for c in cols], 1)
    y = img[sl].ravel()
    ww = w[sl].ravel()
    m = ww > 0
    sw = np.sqrt(ww[m])
    coef, *_ = np.linalg.lstsq(A[m] * sw[:, None], y[m] * sw, rcond=None)
    model = np.zeros_like(ref)
    for c, col in zip(coef, cols):
        model += c * col
    kern = coef[:-1].reshape(K, K)
    return kern, coef[-1], model


def build_psf(ref, xs, ys, fl, mask, half=7, over=1, nmax=60):
    """Empirical PSF from bright isolated stars on the reference image, unit sum inside R_NORM."""
    tr = cKDTree(np.c_[xs, ys])
    order = np.argsort(-fl)
    stamps = []
    ny, nx = ref.shape
    for k in order:
        x, y = xs[k], ys[k]
        if not (half + 2 < x < nx - half - 3 and half + 2 < y < ny - half - 3):
            continue
        nb = tr.query_ball_point([x, y], 2.5 * half)
        if any(fl[j] > 0.05 * fl[k] for j in nb if j != k):
            continue
        ix, iy = int(round(x)), int(round(y))
        st = ref[iy - half - 2:iy + half + 3, ix - half - 2:ix + half + 3]
        if mask[iy - half - 2:iy + half + 3, ix - half - 2:ix + half + 3].any() or not np.isfinite(st).all():
            continue
        st = ndimage.shift(st, (iy - y, ix - x), order=3)[2:-2, 2:-2]
        bg = np.median(np.r_[st[0], st[-1], st[:, 0], st[:, -1]])
        st = st - bg
        yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
        s = st[np.hypot(xx, yy) <= R_NORM].sum()
        if s <= 0:
            continue
        stamps.append(st / s)
        if len(stamps) >= nmax:
            break
    if len(stamps) < 3:
        raise ValueError(f'only {len(stamps)} PSF stars')
    P = np.median(np.array(stamps), 0)
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
    P[np.hypot(xx, yy) > R_NORM + 1] = 0
    P /= P[np.hypot(xx, yy) <= R_NORM].sum()
    return P, len(stamps)


def psf_at(P, x, y):
    """PSF stamp centred at sub-pixel (x, y); returns stamp, (iy0, ix0) of its corner."""
    half = P.shape[0] // 2
    ix, iy = int(round(x)), int(round(y))
    st = ndimage.shift(np.pad(P, 2), (y - iy, x - ix), order=3)[2:-2, 2:-2]
    return st, iy - half, ix - half


def fit_amp(img, w, st, iy0, ix0, bg=False):
    h, wd = st.shape
    ny, nx = img.shape
    if iy0 < 0 or ix0 < 0 or iy0 + h > ny or ix0 + wd > nx:
        return np.nan, np.nan
    sub = img[iy0:iy0 + h, ix0:ix0 + wd]
    ws = w[iy0:iy0 + h, ix0:ix0 + wd]
    ok = (ws > 0) & np.isfinite(sub) & (st > 1e-4 * st.max())
    if (st[ok].sum() < 0.6):  # too much of the PSF masked
        return np.nan, np.nan
    if bg:
        A = np.c_[st[ok], np.ones(ok.sum())]
        sw = np.sqrt(ws[ok])
        c, *_ = np.linalg.lstsq(A * sw[:, None], sub[ok] * sw, rcond=None)
        cov = np.linalg.pinv((A * ws[ok][:, None]).T @ A)
        return float(c[0]), float(np.sqrt(cov[0, 0]))
    den = np.sum(ws[ok] * st[ok] ** 2)
    return float(np.sum(ws[ok] * st[ok] * sub[ok]) / den), float(1 / np.sqrt(den))


def run(z, ref_frame=None, K=5, satur_frac=0.02):
    data, err, dq = z['data'].astype(np.float64), z['err'].astype(np.float64), z['dq']
    nf = len(data)
    fr, cx, cy, cf = z['cat_frame'], z['cat_x_psf'], z['cat_y_psf'], z['cat_psf_flux']
    cflag = z['cat_psf_flags']
    npf = np.bincount(fr, minlength=nf)
    if ref_frame is None:
        ref_frame = int(np.argmax(npf))
    A = np.c_[cx[fr == ref_frame], cy[fr == ref_frame]]
    off = np.array([vote_offset(np.c_[cx[fr == k], cy[fr == k]], A) for k in range(nf)])
    good = np.isfinite(off[:, 0]) & (off[:, 2] >= max(5, 0.3 * np.median(off[:, 2])))
    bad = ~np.isfinite(data) | ((dq & 1) != 0) | ~np.isfinite(err) | (err <= 0)
    R = np.zeros_like(data)
    M = np.ones(data.shape, bool)
    for k in np.where(good)[0]:
        R[k], M[k] = shift_masked(data[k], bad[k], off[k, 0], off[k, 1])
    E = np.array([shift_masked(err[k], bad[k], off[k, 0], off[k, 1])[0] if good[k] else err[k] for k in range(nf)])
    ref, nref = clipped_mean(R[good], M[good])
    refmask = (nref < max(3, 0.5 * good.sum())) | ~np.isfinite(ref)
    ref = np.where(refmask, np.nanmedian(ref), ref)
    # reference star list: catalogue of the reference frame (positions on the reference grid)
    s0 = fr == ref_frame
    xs, ys, fl, fg = cx[s0], cy[s0], cf[s0], cflag[s0]
    P, npsf = build_psf(ref, xs, ys, np.where(fg == 0, fl, 0), refmask)
    D = np.full_like(data, np.nan)
    W = np.zeros_like(data)
    scale = np.full(nf, np.nan)
    bgk = np.full(nf, np.nan)
    for k in np.where(good)[0]:
        w = np.where(M[k] | refmask, 0.0, 1.0 / np.maximum(E[k], 1e-6) ** 2)
        # exclude the brightest pixels (saturation / nonlinearity) from the kernel fit
        hi = ref > np.nanpercentile(ref, 100 * (1 - satur_frac))
        kern, bg, model = fit_kernel(ref, R[k], np.where(hi, 0, w), K)
        scale[k], bgk[k] = kern.sum(), bg
        D[k] = (R[k] - model) / kern.sum()
        W[k] = w * kern.sum() ** 2
    # photometry
    ns = len(xs)
    dF = np.full((ns, nf), np.nan)
    eF = np.full((ns, nf), np.nan)
    Fref = np.full(ns, np.nan)
    eref = np.full(ns, np.nan)
    wref = np.where(refmask, 0, 1.0 / np.maximum(np.nanmedian(E[good], 0), 1e-6) ** 2 * good.sum())
    for i in range(ns):
        st, iy0, ix0 = psf_at(P, xs[i], ys[i])
        Fref[i], eref[i] = fit_amp(ref, wref, st, iy0, ix0, bg=True)
        for k in np.where(good)[0]:
            dF[i, k], eF[i, k] = fit_amp(D[k], W[k], st, iy0, ix0)
    return dict(t=z['t_bjd'], x=xs, y=ys, cat_flux=fl, cat_flag=fg, Fref=Fref, eFref=eref, dF=dF, eF=eF,
                f=1 + dF / Fref[:, None], ef=eF / np.abs(Fref[:, None]), offsets=off, good_frames=good,
                scale=scale, bg=bgk, psf=P, n_psf_stars=npsf, ref=ref.astype(np.float32),
                D=D.astype(np.float32), ref_frame=ref_frame)


def catalogue_lc(z, ref_frame, off):
    """Baseline for comparison: the catalogue's own per-frame PSF fluxes, matched to the reference list."""
    fr, cx, cy, cf, fg = z['cat_frame'], z['cat_x_psf'], z['cat_y_psf'], z['cat_psf_flux'], z['cat_psf_flags']
    nf = len(z['t_bjd'])
    s0 = fr == ref_frame
    tr = cKDTree(np.c_[cx[s0], cy[s0]])
    F = np.full((s0.sum(), nf), np.nan)
    for k in range(nf):
        if not np.isfinite(off[k, 0]):
            continue
        s = (fr == k) & (fg == 0)
        d, j = tr.query(np.c_[cx[s] - off[k, 0], cy[s] - off[k, 1]], distance_upper_bound=0.3)
        ok = np.isfinite(d)
        F[j[ok], k] = cf[s][ok]
    return F / np.nanmedian(F, 1)[:, None]
