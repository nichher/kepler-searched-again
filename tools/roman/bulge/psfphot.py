"""Forced PSF photometry on a Roman WFI cutout time series, on the native (not resampled) frames.

Why not only difference imaging: F146 is undersampled (FWHM ~1.2 px) and the frames are dithered by a few
pixels, so resampling every frame onto a reference grid (diffphot.py) leaves aliasing residuals that dominated
the error budget on the 1054 test cutout (1.5% rms vs 0.25% formal). Here nothing is resampled:
  1. Star list: peaks of the stacked reference image (the L2 catalogue is shallow and incomplete in the bulge:
     ~120 sources per 256x256 px, missing the saturated stars and adding detections in bright-star halos).
  2. Frame offsets: catalogue offset voting (diffphot.vote_offset), then refined per frame by a global
     shift fitted to the PSF-model residuals (Gauss-Newton on dx, dy).
  3. Oversampled empirical PSF (ePSF, Anderson & King 2000 style): every good frame of every bright,
     unsaturated, moderately isolated star samples the PSF at a different sub-pixel phase; samples are
     binned on a grid oversampled `over` times and median-combined, then the fluxes are refitted and the
     ePSF rebuilt (`niter` times).
  4. Each frame: all stars' fluxes and a bilinear background (nodes every `bg_step` px) are fitted together
     by weighted linear least squares (weights 1/err^2, bad / saturated pixels weight 0). Crowded neighbours
     are therefore deblended instead of leaking into each other's apertures.
Formal per-star errors are 1/sqrt(sum w psf^2) (neighbour covariance ignored); lc.py replaces them with the
empirical scatter and a correlated-noise factor, so the search never uses the formal errors as they are.
"""
import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

BAD_DQ = 1 | 2  # Roman DQ: bit 0 DO_NOT_USE, bit 1 SATURATED


def robust_sd(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if x.size else np.nan


def detect(ref, mask, nsig=5.0, bg_size=25, min_sep=1.5, noise=None, bg=None):
    """Peaks of a background-subtracted, lightly smoothed image. noise: per-pixel 1-sigma of `ref` (default: robust
    scatter of the smoothed image, which crowding inflates). Returns x, y, peak (bg-subtracted)."""
    r = np.where(mask, np.nan, ref)
    fill = np.nanmedian(r)
    if bg is None:
        bg = ndimage.median_filter(np.where(np.isfinite(r), r, fill), bg_size)
    s = ndimage.gaussian_filter(np.where(np.isfinite(r), r - bg, 0.0), 0.7)
    # a Gaussian of sigma 0.7 px lowers white pixel noise by 1 / (2 sqrt(pi) 0.7) = 0.40
    sd = robust_sd(s[~mask]) if noise is None else 0.40 * noise
    pk = (s == ndimage.maximum_filter(s, 3)) & (s > nsig * sd) & ~ndimage.binary_dilation(mask, iterations=1)
    pk[:2] = pk[-2:] = False
    pk[:, :2] = pk[:, -2:] = False
    iy, ix = np.nonzero(pk)
    # 3x3 centroid refinement on the smoothed image
    dx = np.zeros(len(ix))
    dy = np.zeros(len(ix))
    wsum = np.zeros(len(ix))
    for oy in (-1, 0, 1):
        for ox in (-1, 0, 1):
            v = np.maximum(s[iy + oy, ix + ox], 0)
            dx += ox * v
            dy += oy * v
            wsum += v
    x, y = ix + dx / wsum, iy + dy / wsum
    p = s[iy, ix]
    if len(p) == 0:
        return x, y, p
    # merge peaks closer than min_sep (keep the brighter)
    order = np.argsort(-p)
    keep = np.ones(len(p), bool)
    tr = cKDTree(np.c_[x, y])
    for k in order:
        if not keep[k]:
            continue
        for j in tr.query_ball_point([x[k], y[k]], min_sep):
            if j != k and p[j] <= p[k]:
                keep[j] = False
    return x[keep], y[keep], p[keep]


class EPSF:
    """Oversampled PSF on a grid of (2*half*over+1)^2 nodes, unit total flux."""

    def __init__(self, grid, half, over):
        self.g, self.half, self.over = grid, half, over

    def __call__(self, u, v):
        """PSF value at pixel offsets (u, v) from the star centre (arrays)."""
        c = self.half * self.over
        return ndimage.map_coordinates(self.g, [v * self.over + c, u * self.over + c], order=1, cval=0.0)

    def grad(self, u, v, h=0.05):
        return ((self(u + h, v) - self(u - h, v)) / (2 * h), (self(u, v + h) - self(u, v - h)) / (2 * h))


def _stamps(x, y, half, shape):
    """Pixel index grids (n, m) of the (2h+1)^2 stamps around each star, and an in-image mask."""
    o = np.arange(-half, half + 1)
    oy, ox = np.meshgrid(o, o, indexing='ij')
    ix = np.rint(x)[:, None].astype(int) + ox.ravel()[None]
    iy = np.rint(y)[:, None].astype(int) + oy.ravel()[None]
    inside = (ix >= 0) & (ix < shape[1]) & (iy >= 0) & (iy < shape[0])
    return np.clip(ix, 0, shape[1] - 1), np.clip(iy, 0, shape[0] - 1), inside


def build_epsf(frames, wts, xs, ys, offs, flux, sel, half=6, over=4, smooth=0.6):
    """frames/wts: (nf, ny, nx); xs, ys: reference positions; offs: (nf, 2) frame offsets; flux: per-star
    flux estimates; sel: indices of PSF stars. Returns an EPSF normalised to unit total."""
    n = 2 * half * over + 1
    U, V, Z = [], [], []
    for k in range(len(frames)):
        x, y = xs[sel] + offs[k, 0], ys[sel] + offs[k, 1]
        ix, iy, ins = _stamps(x, y, half + 1, frames[k].shape)
        val = frames[k][iy, ix]
        ok = ins & (wts[k][iy, ix] > 0) & np.isfinite(val)
        # local background: median of the stamp border ring
        ring = np.zeros((2 * half + 3) ** 2, bool).reshape(2 * half + 3, -1)
        ring[0] = ring[-1] = ring[:, 0] = ring[:, -1] = True
        ring = ring.ravel()
        bg = np.array([np.median(val[i][ring & ok[i]]) if (ring & ok[i]).sum() > 5 else np.nan for i in range(len(x))])
        u = ix - x[:, None]
        v = iy - y[:, None]
        z = (val - bg[:, None]) / flux[sel][:, None]
        g = ok & np.isfinite(z) & (np.abs(u) <= half) & (np.abs(v) <= half)
        # a star with any masked pixel near its core is dropped for this frame (saturation, cosmic ray)
        core = (np.abs(u) <= 1.5) & (np.abs(v) <= 1.5)
        g &= ((core & ~ok).sum(1) == 0)[:, None]
        U.append(u[g]); V.append(v[g]); Z.append(z[g])
    U, V, Z = np.concatenate(U), np.concatenate(V), np.concatenate(Z)
    c = half * over
    iu = np.rint(U * over).astype(int) + c
    iv = np.rint(V * over).astype(int) + c
    key = iv * n + iu
    grid = np.zeros(n * n)
    cnt = np.bincount(key, minlength=n * n)
    order = np.argsort(key, kind='stable')
    ks, zs = key[order], Z[order]
    starts = np.r_[0, np.cumsum(cnt)[:-1]]
    for b in np.nonzero(cnt >= 3)[0]:
        grid[b] = np.median(zs[starts[b]:starts[b] + cnt[b]])
    grid = grid.reshape(n, n)
    filled = (cnt >= 3).reshape(n, n)
    # fill empty nodes from neighbours, light smoothing on the oversampled grid
    if (~filled).any():
        gs = ndimage.gaussian_filter(np.where(filled, grid, 0.0), 1.0)
        ws = ndimage.gaussian_filter(filled.astype(float), 1.0)
        grid = np.where(filled, grid, gs / np.maximum(ws, 1e-6))
    if smooth:
        grid = ndimage.gaussian_filter(grid, smooth)
    yy, xx = (np.mgrid[0:n, 0:n] - c) / over
    grid[np.hypot(xx, yy) > half] = 0
    grid = np.maximum(grid, 0)
    grid /= grid.sum() / over ** 2  # unit total when sampled at pixel spacing
    return EPSF(grid, half, over)


def _bg_basis(shape, step):
    """Bilinear background basis: sparse (npix, nnodes)."""
    ny, nx = shape
    gy = np.arange(0, ny + step, step)
    gx = np.arange(0, nx + step, step)
    yy, xx = np.mgrid[0:ny, 0:nx]
    fy, fx = yy.ravel() / step, xx.ravel() / step
    j0, i0 = np.floor(fy).astype(int), np.floor(fx).astype(int)
    ty, tx = fy - j0, fx - i0
    rows, cols, vals = [], [], []
    pix = np.arange(ny * nx)
    for dj, di, w in ((0, 0, (1 - ty) * (1 - tx)), (0, 1, (1 - ty) * tx), (1, 0, ty * (1 - tx)), (1, 1, ty * tx)):
        rows.append(pix); cols.append((j0 + dj) * len(gx) + i0 + di); vals.append(w)
    return sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(ny * nx, len(gy) * len(gx)))


def fit_frame(img, w, x, y, psf, bgB, refine=2, want_grad=False):
    """Simultaneous fluxes of all stars + bilinear background on one frame; optional global shift refinement.
    Returns flux, formal error, (dx, dy) applied, model image."""
    ny, nx = img.shape
    h = psf.half
    sh = np.zeros(2)
    yv = np.where(np.isfinite(img), img, 0.0).ravel()
    wv = np.where(np.isfinite(img), w, 0.0).ravel()
    for it in range(refine + 1):
        xx, yy = x + sh[0], y + sh[1]
        ix, iy, ins = _stamps(xx, yy, h, img.shape)
        u, v = ix - xx[:, None], iy - yy[:, None]
        val = np.where(ins, psf(u.ravel(), v.ravel()).reshape(u.shape), 0.0)
        ns = len(x)
        rows = (iy * nx + ix).ravel()
        cols = np.repeat(np.arange(ns), val.shape[1])
        A = sparse.csr_matrix((val.ravel(), (rows, cols)), shape=(ny * nx, ns))
        A = sparse.hstack([A, bgB]).tocsr()
        Aw = A.multiply(wv[:, None]).tocsr()
        N = (A.T @ Aw).tocsc()
        b = Aw.T @ yv
        # tiny ridge keeps fully masked stars / nodes from making N singular (their fluxes are set to nan below)
        N = N + sparse.identity(N.shape[0], format='csc') * (1e-9 * N.diagonal().max())
        c = spsolve(N, b)
        F = c[:ns]
        model = A @ c
        if it == refine:
            break
        gu, gv = psf.grad(u.ravel(), v.ravel())
        gx = sparse.csr_matrix(((-gu.reshape(u.shape) * ins * F[:, None]).ravel(), (rows, cols)), shape=(ny * nx, ns)) @ np.ones(ns)
        gy = sparse.csr_matrix(((-gv.reshape(u.shape) * ins * F[:, None]).ravel(), (rows, cols)), shape=(ny * nx, ns)) @ np.ones(ns)
        G = np.c_[gx, gy]
        r = yv - model
        d = np.linalg.lstsq(G * np.sqrt(wv)[:, None], r * np.sqrt(wv), rcond=None)[0]
        sh += np.clip(d, -0.5, 0.5)
    # formal errors and coverage (fraction of the PSF on unmasked pixels)
    wp = np.where(ins, wv[(iy * nx + ix)], 0.0)
    if want_grad:
        # per-star position-update sums (Gauss-Newton on each star's x, y with its flux fixed): accumulated
        # over frames by the caller, because one frame alone cannot place faint stars
        gu, gv = psf.grad(u.ravel(), v.ravel())
        gu = -gu.reshape(u.shape) * F[:, None]
        gv = -gv.reshape(u.shape) * F[:, None]
        rr = np.where(ins, (yv - model)[(iy * nx + ix)], 0.0)
        G = np.c_[(wp * gu * rr).sum(1), (wp * gv * rr).sum(1), (wp * gu * gu).sum(1), (wp * gu * gv).sum(1), (wp * gv * gv).sum(1)]
        return G
    den = (wp * val ** 2).sum(1)
    cov = (val * (wp > 0)).sum(1) / np.maximum(val.sum(1), 1e-12)
    err = 1 / np.sqrt(np.maximum(den, 1e-30))
    F = np.where(cov > 0.6, F, np.nan)
    return F, err, sh, cov, model.reshape(ny, nx)


def run(z, half=6, over=4, bg_step=32, nsig=5.0, n_psf=150, niter=2, star_xy=None):
    """z: fetch_series.py npz (or dict with the same keys). Returns a dict of light-curve arrays.
    star_xy: optional (x, y) in reference-frame pixels to use instead of detection (tests)."""
    from diffphot import vote_offset, shift_masked, clipped_mean
    data = z['data'].astype(np.float64)
    err = z['err'].astype(np.float64)
    dq = z['dq']
    nf = len(data)
    bad = ~np.isfinite(data) | ((dq & BAD_DQ) != 0) | ~np.isfinite(err) | (err <= 0)
    W = np.where(bad, 0.0, 1.0 / np.maximum(err, 1e-6) ** 2)
    fr, cx, cy = z['cat_frame'], z['cat_x_psf'], z['cat_y_psf']
    npf = np.bincount(fr, minlength=nf)
    ref_frame = int(np.argmax(npf))
    A0 = np.c_[cx[fr == ref_frame], cy[fr == ref_frame]]
    off = np.array([vote_offset(np.c_[cx[fr == k], cy[fr == k]], A0) for k in range(nf)])
    good = np.isfinite(off[:, 0]) & (off[:, 2] >= max(5, 0.3 * np.nanmedian(off[:, 2])))
    offs = np.where(good[:, None], off[:, :2], 0.0)
    # stacked reference (used only for detection and initial fluxes)
    R = np.zeros_like(data)
    M = np.ones(data.shape, bool)
    for k in np.nonzero(good)[0]:
        R[k], M[k] = shift_masked(data[k], bad[k], offs[k, 0], offs[k, 1])
    ref, nref = clipped_mean(R[good], M[good])
    refmask = (nref < max(3, 0.5 * good.sum())) | ~np.isfinite(ref)
    ref = np.where(refmask, np.nanmedian(ref), ref)
    noise = np.nanmedian(np.where(W[good] > 0, 1 / np.sqrt(np.maximum(W[good], 1e-30)), np.nan), 0) / np.sqrt(good.sum())
    noise = np.where(np.isfinite(noise), noise, np.nanmedian(noise))
    if star_xy is None:
        xs, ys, pk = detect(ref, refmask, nsig=nsig, noise=noise)
        # saturated stars: masked blobs of >= 2 px in the reference (their wings are still fitted)
        lab, nl = ndimage.label(refmask)
        if nl:
            idx = np.arange(1, nl + 1)
            size = ndimage.sum(np.ones_like(lab), lab, idx)
            cyx = np.array(ndimage.center_of_mass(np.ones_like(lab), lab, idx))
            edge = (cyx[:, 0] < 1) | (cyx[:, 1] < 1) | (cyx[:, 0] > ref.shape[0] - 2) | (cyx[:, 1] > ref.shape[1] - 2)
            big = (size >= 2) & (size < 400) & ~edge
            xs = np.r_[xs, cyx[big, 1]]; ys = np.r_[ys, cyx[big, 0]]; pk = np.r_[pk, np.full(big.sum(), np.nanmax(pk) if len(pk) else 1.0)]
    else:
        xs, ys = map(np.asarray, star_xy)
        pk = ndimage.map_coordinates(ref - np.median(ref), [ys, xs], order=1)
    # initial fluxes: 2-px-radius aperture minus local median, on the reference
    bgl = ndimage.median_filter(ref, 25)
    ap = ndimage.uniform_filter(ref - bgl, 5) * 25
    flux0 = np.maximum(ndimage.map_coordinates(ap, [ys, xs], order=1), 1e-3)
    # PSF stars: bright, no masked pixels within 3 px on the reference, no neighbour > 20% within 4 px
    tr = cKDTree(np.c_[xs, ys])
    cand = []
    for i in np.argsort(-pk):
        if len(cand) >= n_psf:
            break
        if not (half + 3 < xs[i] < ref.shape[1] - half - 4 and half + 3 < ys[i] < ref.shape[0] - half - 4):
            continue
        iy, ix = int(round(ys[i])), int(round(xs[i]))
        if refmask[iy - 3:iy + 4, ix - 3:ix + 4].any() or M[good][:, iy, ix].mean() > 0.3:
            continue
        if any(pk[j] > 0.2 * pk[i] for j in tr.query_ball_point([xs[i], ys[i]], 4.0) if j != i):
            continue
        cand.append(i)
    cand = np.array(cand)
    gidx = np.nonzero(good)[0]
    psf = build_epsf(data[gidx], W[gidx], xs, ys, offs[gidx], flux0, cand, half, over)
    bgB = _bg_basis(data.shape[1:], bg_step)
    if star_xy is None:
        # deeper detection on the residual of a PSF fit to the reference (crowded field: faint stars sit in
        # the wings of bright ones and were missed by the first pass)
        Wref = np.where(refmask, 0.0, 1 / noise ** 2)
        for _ in range(2):
            F, _, _, _, model = fit_frame(ref, Wref, xs, ys, psf, bgB, refine=0)
            res = ref - model
            x2, y2, p2 = detect(res, refmask, nsig=nsig, noise=noise, bg=np.zeros_like(ref))
            if len(x2):
                d, _ = cKDTree(np.c_[xs, ys]).query(np.c_[x2, y2])
                new = d > 1.2
                xs, ys, pk = np.r_[xs, x2[new]], np.r_[ys, y2[new]], np.r_[pk, p2[new]]
                flux0 = np.r_[flux0, np.maximum(p2[new] * 2.5, 1e-3)]
            if not len(x2) or not new.any():
                break
        sat = np.zeros(len(xs), bool)
        iy, ix = np.clip(np.rint(ys).astype(int), 0, ref.shape[0] - 1), np.clip(np.rint(xs).astype(int), 0, ref.shape[1] - 1)
        sat = refmask[iy, ix]
    else:
        sat = np.zeros(len(xs), bool)
    for _ in range(niter):
        # refine every star's reference position with all good frames (frame offsets fixed); position errors
        # of 0.1 px change the fitted flux of an undersampled star by percents
        for _ in range(2):
            G = sum(fit_frame(data[k], W[k], xs + offs[k, 0], ys + offs[k, 1], psf, bgB, refine=0, want_grad=True) for k in gidx)
            det = G[:, 2] * G[:, 4] - G[:, 3] ** 2
            okd = det > 0
            ddx = np.where(okd, (G[:, 4] * G[:, 0] - G[:, 3] * G[:, 1]) / np.where(okd, det, 1), 0)
            ddy = np.where(okd, (G[:, 2] * G[:, 1] - G[:, 3] * G[:, 0]) / np.where(okd, det, 1), 0)
            lim = 0.3
            xs = xs + np.clip(ddx, -lim, lim)
            ys = ys + np.clip(ddy, -lim, lim)
        F = np.array([fit_frame(data[k], W[k], xs + offs[k, 0], ys + offs[k, 1], psf, bgB, refine=1)[0] for k in gidx[:min(len(gidx), 8)]])
        fl = np.nanmedian(F, 0)
        ok = np.isfinite(fl[cand]) & (fl[cand] > 0)
        psf = build_epsf(data[gidx], W[gidx], xs, ys, offs[gidx], np.where(np.isfinite(fl), fl, flux0), cand[ok], half, over)
    Fl = np.full((len(xs), nf), np.nan)
    eF = np.full((len(xs), nf), np.nan)
    cov = np.full((len(xs), nf), np.nan)
    shifts = np.full((nf, 2), np.nan)
    chi = np.full(nf, np.nan)
    for k in gidx:
        F, e, sh, c, model = fit_frame(data[k], W[k], xs + offs[k, 0], ys + offs[k, 1], psf, bgB, refine=2)
        Fl[:, k], eF[:, k], cov[:, k], shifts[k] = F, e, c, offs[k] + sh
        r = (data[k] - model) * np.sqrt(W[k])
        chi[k] = robust_sd(r[W[k] > 0])
    Fm = np.nanmedian(Fl, 1)
    return dict(t=np.asarray(z['t_bjd']), x=xs, y=ys, peak=pk, F=Fl, eF=eF, cov=cov, Fmed=Fm,
                f=Fl / Fm[:, None], ef=eF / np.abs(Fm[:, None]), offsets=shifts, good_frames=good,
                frame_chi=chi, saturated=sat, psf=psf.g, psf_half=half, psf_over=over, n_psf_stars=len(cand), ref=ref.astype(np.float32))


class FixedSolver:
    """Production mode for a fixed pointing (GBTDS keeps the same pointing through a season; no dithers):
    the design matrix (all stars' PSFs at fixed positions + bilinear background + two global-shift columns
    built from the reference fluxes, which absorb pointing jitter to first order) and its normal matrix are
    built and LU-factorised ONCE; each frame then costs one sparse product and one triangular solve.
    Pixels bad in a frame are replaced by the reference model (imputation, weights unchanged) and every star
    with an imputed pixel within 1.5 px of its centre is set to nan for that frame."""

    def __init__(self, shape, x, y, psf, flux_ref, w_ref, bg_step=32):
        from scipy.sparse.linalg import splu
        ny, nx = shape
        h = psf.half
        ix, iy, ins = _stamps(x, y, h, shape)
        u, v = ix - x[:, None], iy - y[:, None]
        val = np.where(ins, psf(u.ravel(), v.ravel()).reshape(u.shape), 0.0)
        gu, gv = psf.grad(u.ravel(), v.ravel())
        ns = len(x)
        rows = (iy * nx + ix).ravel()
        cols = np.repeat(np.arange(ns), val.shape[1])
        A = sparse.csr_matrix((val.ravel(), (rows, cols)), shape=(ny * nx, ns))
        fr = np.where(np.isfinite(flux_ref), flux_ref, 0.0)
        gx = sparse.csr_matrix(((-gu.reshape(u.shape) * ins * fr[:, None]).ravel(), (rows, cols)), shape=(ny * nx, ns)) @ np.ones(ns)
        gy = sparse.csr_matrix(((-gv.reshape(u.shape) * ins * fr[:, None]).ravel(), (rows, cols)), shape=(ny * nx, ns)) @ np.ones(ns)
        self.A = sparse.hstack([A, _bg_basis(shape, bg_step), sparse.csr_matrix(np.c_[gx, gy])]).tocsr()
        self.w = w_ref.ravel()
        self.Aw_T = self.A.multiply(self.w[:, None]).T.tocsr()
        N = (self.Aw_T @ self.A).tocsc()
        N = N + sparse.identity(N.shape[0], format='csc') * (1e-9 * N.diagonal().max())
        self.lu = splu(N)
        self.ns = ns
        core = np.where(ins & (np.abs(u) <= 1.5) & (np.abs(v) <= 1.5), rows.reshape(u.shape), -1)
        self.core = core
        self.err = 1 / np.sqrt(np.maximum((np.where(ins, self.w[(iy * nx + ix)], 0) * val ** 2).sum(1), 1e-30))
        self.model_ref = None

    def solve(self, img, bad):
        y = img.ravel().astype(np.float64)
        b = bad.ravel() | ~np.isfinite(y)
        if self.model_ref is not None:
            y = np.where(b, self.model_ref, y)
        else:
            y = np.where(b, 0.0, y)
        c = self.lu.solve(self.Aw_T @ y)
        F = c[:self.ns].copy()
        if self.model_ref is None:
            self.model_ref = self.A @ c
        hit = np.zeros(self.ns, bool)
        if b.any():
            badidx = np.nonzero(b)[0]
            hit = np.isin(self.core, badidx).any(1)
        F[hit] = np.nan
        return F, c[-2:]
