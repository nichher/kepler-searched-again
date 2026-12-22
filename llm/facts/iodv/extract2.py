"""Flux-conserving extraction of Keck/HIRES echelle orders for iodine velocities (v2).

Why: the v1 extraction resampled every detector row at fractional positions by linear interpolation and weighted it with a
profile smoothed over 64 rows. The star's trace crosses one (3x binned) spatial pixel every ~95 spectral pixels, so the
extracted flux carried a 2-4% peak-to-peak ripple with that period (measured: optimal/sum - 1 has 1.2-1.5% rms at S/N 200),
four to five times the photon noise. Here every native pixel is used with its exact geometric weight in a fixed aperture
around a smooth trace, so the result does not depend on where the trace falls on the pixel grid.

Steps: basic processing (PypeIt: overscan, trim, orient, gain) -> own pixel flat from the quartz frames of the night ->
trace of the star in every order from the science frame itself -> background from both sides of the trace -> cosmic rays
found against a super-sampled profile (built from the frame, with the true sub-pixel phase) and repaired -> weighted sum.
"""
import numpy as np
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.signal import find_peaks


def basic(raw_file, det=2):
    """Overscan-subtracted, trimmed, oriented image in electrons, its variance and good-pixel mask (PypeIt, no calibration frames)."""
    from pypeit.spectrographs.util import load_spectrograph
    from pypeit.images import buildimage
    spec = load_spectrograph('keck_hires'); fpar = spec.config_specific_par(raw_file)['scienceframe']
    for k in ('use_biasimage', 'use_pixelflat', 'use_illumflat', 'use_specillum', 'mask_cr'): fpar['process'][k] = False
    img = buildimage.buildimage_fromlist(spec, det, fpar, [raw_file])
    var = np.where(img.ivar > 0, 1.0 / np.where(img.ivar > 0, img.ivar, 1), np.inf)
    gpm = (img.fullmask.mask == 0) if hasattr(img, 'fullmask') else (img.ivar > 0)
    return np.asarray(img.image, float), var, gpm


def pixel_flat(images, win=41):
    """Pixel-to-pixel response from summed quartz frames: the sum divided by itself smoothed along the dispersion
    (running median then mean, `win` pixels). 1 where the flat is faint. Returns the flat and its expected noise."""
    S = np.sum(images, 0); sm = uniform_filter1d(median_filter(S, size=(win, 1), mode='nearest'), win // 2, axis=0, mode='nearest')
    lit = sm > 0.1 * np.percentile(sm, 95)
    pf = np.where(lit, S / np.where(lit, sm, 1), 1.0); pf = np.where((pf > 0.7) & (pf < 1.3), pf, 1.0)
    return pf, np.where(lit, 1 / np.sqrt(np.clip(sm, 1, None)), 0.0)


def trace_orders(sci, step=32, half=4.0, deg=5, min_frac=0.03):
    """Traces of the star in all orders: centroids in blocks of `step` rows, polynomial of degree `deg` along the order.
    Returns [norder, nrow] centres (spatial pixel), sorted by position."""
    nr, nc = sci.shape; mid = nr // 2
    cut = np.median(sci[mid - 40:mid + 40], 0); cut = cut - median_filter(cut, 25)
    pk, _ = find_peaks(cut, prominence=min_frac * np.percentile(cut, 99), distance=6)
    rows = np.arange(step // 2, nr, step); x = np.arange(nc); out = []
    B = np.array([np.median(sci[r - step // 2:r + step // 2], 0) for r in rows])
    for p in pk:
        c = np.full(len(rows), np.nan); i0 = len(rows) // 2
        for direction in (range(i0, len(rows)), range(i0 - 1, -1, -1)):
            cur = float(p)
            for i in direction:
                lo, hi = int(round(cur - half)), int(round(cur + half)) + 1
                if lo < 1 or hi > nc - 1: break
                y = B[i, lo:hi] - min(B[i, lo - 1:lo + 1].min(), B[i, hi - 1:hi + 1].min()); y = np.clip(y, 0, None)
                if y.sum() <= 0: break
                new = (y * x[lo:hi]).sum() / y.sum()
                if abs(new - cur) > 1.5: break
                c[i] = cur = new
        g = np.isfinite(c)
        if g.sum() < 0.6 * len(rows): continue
        t = (rows - mid) / mid
        for _ in range(3):
            co = np.polyfit(t[g], c[g], deg); res = c - np.polyval(co, t); sd = 1.4826 * np.nanmedian(np.abs(res[g])) + 1e-3; g = np.isfinite(c) & (np.abs(res) < 5 * sd)
        out.append(np.polyval(co, (np.arange(nr) - mid) / mid))
    return np.array(out)


def extract_order(sci, var, gpm, cen, ap=4.5, bg=(5.5, 8.5), nblock=96, sub=4, crsig=6.0, mism=0.08, rn=3.0):
    """Sum over a fixed aperture |x - cen| <= ap with exact fractional pixel weights; linear background from the two side
    windows; cosmic rays and bad pixels replaced by flux x super-sampled profile. Returns flux, sigma, number of repaired pixels."""
    nr, nc = sci.shape; h = int(np.ceil(bg[1])) + 1; k = np.arange(-h, h + 1); j0 = np.round(cen).astype(int)
    J = j0[:, None] + k[None]; ok = (J >= 0) & (J < nc); Jc = np.clip(J, 0, nc - 1); R = np.arange(nr)[:, None]
    D = sci[R, Jc]; V = var[R, Jc]; G = gpm[R, Jc] & ok & np.isfinite(D) & np.isfinite(V); s = J - cen[:, None]     # offset of each pixel from the trace
    # background: medians of the two side windows, linear in between
    L = (s < -bg[0]) & (s > -bg[1]) & G; Rr = (s > bg[0]) & (s < bg[1]) & G
    def side(m):
        with np.errstate(all='ignore'):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore'); return np.nanmedian(np.where(m, D, np.nan), 1), np.nanmean(np.where(m, s, np.nan), 1)
    bl, sl = side(L); br, sr = side(Rr)
    bl = np.where(np.isfinite(bl), bl, br); br = np.where(np.isfinite(br), br, bl); bl = np.nan_to_num(bl); br = np.nan_to_num(br)
    sl = np.where(np.isfinite(sl), sl, -7.0); sr = np.where(np.isfinite(sr), sr, 7.0)
    B = bl[:, None] + (br - bl)[:, None] * (s - sl[:, None]) / (sr - sl)[:, None]
    D = D - B
    w = np.clip(np.minimum(s + 0.5, ap) - np.maximum(s - 0.5, -ap), 0, 1)      # fraction of each pixel inside the aperture
    f0 = np.sum(np.where(G, w * D, 0), 1)
    # super-sampled profile: D / flux against the offset s, medians in bins of 1/sub px over blocks of rows
    nb = (2 * h + 1) * sub; b = np.clip(np.floor((s + h + 0.5) * sub).astype(int), 0, nb - 1)
    with np.errstate(all='ignore'): y = np.where(G & (f0[:, None] > 0), D / np.where(f0[:, None] > 0, f0[:, None], 1), np.nan)
    cents = np.arange(nblock // 2, nr, nblock // 2); Pss = np.zeros((len(cents), nb))
    for i, c in enumerate(cents):
        a, e = max(0, c - nblock), min(nr, c + nblock); yy = y[a:e].ravel(); bb = b[a:e].ravel(); m = np.isfinite(yy)
        o = np.argsort(bb[m], kind='stable'); ys = yy[m][o]; bs = bb[m][o]; edges = np.searchsorted(bs, np.arange(nb + 1))
        Pss[i] = [np.median(ys[edges[q]:edges[q + 1]]) if edges[q + 1] > edges[q] else 0.0 for q in range(nb)]
    # profile of every pixel: linear in block index and in the sub-pixel bin
    bi = np.clip((np.arange(nr) - cents[0]) / (cents[1] - cents[0]), 0, len(cents) - 1); i0 = np.clip(np.floor(bi).astype(int), 0, len(cents) - 2); fb = (bi - i0)[:, None]
    q = np.clip((s + h + 0.5) * sub - 0.5, 0, nb - 1); q0 = np.clip(np.floor(q).astype(int), 0, nb - 2); fq = q - q0
    def at(i): return Pss[i[:, None], q0] * (1 - fq) + Pss[i[:, None], q0 + 1] * fq
    Pm = at(i0) * (1 - fb) + at(i0 + 1) * fb
    f = f0.copy(); nrep = 0; inap = w > 0
    for _ in range(2):
        M = f[:, None] * Pm; Vm = np.clip(M + B, 0, None) + rn ** 2
        bad = inap & (~G | ((D - M) ** 2 > crsig ** 2 * (Vm + (mism * M) ** 2)))
        Dr = np.where(bad, M, D); f = np.sum(w * Dr, 1)
    nrep = int((bad & G).sum())
    # rows where most of the light had to be replaced are not trustworthy
    lost = np.sum(np.where(bad, w * np.clip(Pm, 0, None), 0), 1); f = np.where(lost > 0.5, np.nan, f)
    err = np.sqrt(np.sum(w ** 2 * np.where(np.isfinite(V) & inap, np.clip(Dr + B, 0, None) + rn ** 2, 0), 1))
    return f, err, nrep


def match_orders(spec, ref):
    """For every reference order (rows of `ref`, any flux scale) the index of the extracted order that resembles it most."""
    def norm(y):
        y = np.nan_to_num(y); c = median_filter(y, 151) + 1e-9; z = y / c - 1; return z - z.mean()
    S = np.array([norm(y)[200:-200] for y in spec]); out = []; cc = []
    for r in ref:
        z = norm(r)[200:-200]; c = S @ z / np.sqrt((S ** 2).sum(1) * (z ** 2).sum() + 1e-30); out.append(int(np.argmax(c))); cc.append(float(c.max()))
    return np.array(out), np.array(cc)


def extract_frame(raw_file, pflat, ref, det=2, traces=None, **k):
    """ref: [norder, nrow] spectra of the same frame (or its co-add) from the v1 extraction, used only to identify the orders.
    Returns flux [norder, nrow], sigma, traces used, order-match correlation."""
    sci, var, gpm = basic(raw_file, det); sci = sci / pflat; var = var / pflat ** 2
    tr = trace_orders(sci) if traces is None else traces
    F = []; E = []
    for c in tr:
        f, e, _ = extract_order(sci, var, gpm, c, **k); F.append(f); E.append(e)
    F = np.array(F); E = np.array(E); idx, cc = match_orders(F, ref)
    return F[idx], E[idx], tr[idx], cc
