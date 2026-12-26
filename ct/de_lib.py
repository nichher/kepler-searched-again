"""Tests D and E on one block of Scroll 1. Arrays are (z, y, x). Coarse grid = 4.8 um (the ink volume's), fine grid = 2.4 um (the scan's).
Only sums per cell leave this file: no positions, no pictures."""
import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
UM1, UM0 = 4.8, 2.4; CH = 10000
SHOW = lambda v, n=4: np.round(np.asarray(v, float), n).tolist()

def otsu(v):
    h = np.bincount(v.ravel()[::7], minlength=256).astype(float); h[0] = 0; p = h / max(h.sum(), 1); w = np.cumsum(p); m = np.cumsum(p * np.arange(256))
    with np.errstate(all='ignore'): s = (m[-1] * w - m) ** 2 / (w * (1 - w))
    return int(np.nanargmax(s)) if np.isfinite(s).any() else 0

def pool2(a, how):
    s = a.shape; a = a.reshape(s[0] // 2, 2, s[1] // 2, 2, s[2] // 2, 2); return a.max((1, 3, 5)) if how == 'max' else a.mean((1, 3, 5), dtype=np.float32)

def faces(sur, keep=8, seed=0):
    """points on the skin of the written-face slab, outward normals; keep 1 in `keep`"""
    e = sur & ~nd.binary_erosion(sur, border_value=1); g = nd.gaussian_filter(sur.astype(np.float32), 3.0); P = np.argwhere(e); r = np.random.default_rng(seed)
    P = P[r.random(len(P)) < 1 / keep]; q = np.clip(P, 1, np.array(sur.shape) - 2); n = np.empty((len(P), 3), np.float32)
    for a in range(3): d = np.eye(3, dtype=int)[a]; n[:, a] = g[tuple((q - d).T)] - g[tuple((q + d).T)]
    L = np.linalg.norm(n, axis=1); k = L > 1e-3; return P[k], n[k] / L[k][:, None]

def rays(V, P, n, um, z_um):
    """V sampled at P + z n (P in coarse voxels; um = voxel of V; voxel centres matched)"""
    f = UM1 / um; o = (P + .5) * f - .5; q = o[:, None] + (np.asarray(z_um, np.float32) / um)[None, :, None] * n[:, None]
    return nd.map_coordinates(V, q.reshape(-1, 3).T.astype(np.float32), order=1, mode='constant', cval=0, output=np.float32).reshape(len(P), -1)

def orient(ct0, P, n):
    """the outer face looks into the gap: darker just outside than just inside. One sign per block."""
    C = np.einsum('ij,ik->jk', n, n); w, v = np.linalg.eigh(C); n0 = v[:, 2]; c = n @ n0; near = np.abs(c) > .8; z = np.arange(10, 31, 5.); out = {}
    for s in (1, -1):
        k = np.flatnonzero(near & (np.sign(c) == s))[:20000]
        if len(k) < 200: return None
        d = rays(ct0, P[k], n[k], UM0, z).mean(1) - rays(ct0, P[k], n[k], UM0, -z).mean(1); out[s] = float(d.mean())
    s = 1 if out[1] < out[-1] else -1; return dict(sign=s, n0=n0, near=near, c=c, step_outer=out[s], step_inner=out[-s])

# ------------------------------------------------------------------ D
def holes(cent, P, n, um=UM1, side=48., reach=300.):
    """True where a component sits on the smooth continuation of the written face (a hole in the face map, not ink off the face)"""
    T = cKDTree(P); out = np.zeros(len(cent), bool)
    for i, c in enumerate(cent):
        k = T.query_ball_point(c, reach / um)
        if len(k) < 30: continue
        d = (c - P[k]); a = np.einsum('ij,ij->i', d, n[k]) * um; k2 = np.abs(a) < side
        if k2.sum() < 30: continue
        lat = d[k2] - (a[k2] / um)[:, None] * n[k][k2]; m = n[k][k2].mean(0); m /= np.linalg.norm(m) + 1e-9; e1 = np.cross(m, [1, 0, 0] if abs(m[0]) < .9 else [0, 1, 0]); e1 /= np.linalg.norm(e1); e2 = np.cross(m, e1)
        q = np.unique(np.floor((np.arctan2(lat @ e2, lat @ e1) + np.pi) / (np.pi / 4)).clip(0, 7)); out[i] = len(q) >= 5
    return out

def stroke_width(q):
    """width of a flat part seen face on: 4 x its mean distance to the edge (exact for a long strip; a round blob gives length/width 1.5)"""
    i = np.round(q - q.min(0)).astype(int) + 2; m = np.zeros(i.max(0) + 3, bool); m[tuple(i.T)] = True; m = nd.binary_closing(m, np.ones((3, 3))); return float(4 * nd.distance_transform_edt(m)[m].mean() - 2)

def test_d(ink, sur, ct1, P, n, t0, roll=(0, 0, 0), detail=True):
    m = np.roll(ink, roll, (0, 1, 2)) if any(roll) else ink; tot = int(m.sum())
    if tot < 2000: return None
    if 'dist' not in test_d.__dict__ or test_d.key is not sur: test_d.dist = nd.distance_transform_edt(~sur).astype(np.float32) * UM1; test_d.key = sur
    dist = test_d.dist; r = dict(ink_voxels=tot, share_beyond={str(t): float((dist[m] > t).mean()) for t in (0, 10, 24, 48, 100)}); far = m & (dist > 48)
    lab, N = nd.label(far, np.ones((3, 3, 3))); sz = np.bincount(lab.ravel())[1:] if N else np.zeros(0, int); big = np.flatnonzero(sz >= 30) + 1; r['far_parts'] = int(len(big)); r['far_in_small_parts'] = float(sz[sz < 30].sum() / tot)
    if not len(big): r['off_face'] = 0.; r['hole'] = 0.; r['length_width'] = 0.; return r
    sl = nd.find_objects(lab); ex = []; cent = []
    for b in big:
        w = np.argwhere(lab[sl[b - 1]] == b) + [s.start for s in sl[b - 1]]; cent.append(w.mean(0)); ev, U = np.linalg.eigh(np.cov(w.T) + np.eye(3) / 12); L3 = 4 * np.sqrt(ev[::-1]); ex.append((L3[0] * UM1, stroke_width((w - w.mean(0)) @ U[:, :0:-1]) * UM1, L3[2] * UM1))
    ex, cent, v = np.array(ex), np.array(cent), sz[big - 1].astype(float); h = holes(cent, P, n); lw = ex[:, 0] / np.maximum(ex[:, 1], UM1)
    r['hole'] = float(v[h].sum() / tot); k = ~h; r['off_face'] = float(v[k].sum() / tot)
    if k.any() and detail:
        o = np.argsort(lw[k]); cw = np.cumsum(v[k][o]); r['length_width'] = float(lw[k][o][np.searchsorted(cw, cw[-1] / 2)]); r['thickness_um'] = float(np.average(ex[k, 2], weights=v[k])); r['length_um'] = float(np.average(ex[k, 0], weights=v[k]))
        r['stroke_like'] = float(v[k][(lw[k] >= 3) & (ex[k, 0] >= 300)].sum() / tot); f = np.isin(lab, big[k]); r['off_face_on_papyrus'] = float((ct1[f] >= t0).mean()); r['ink_on_papyrus'] = float((ct1[m] >= t0).mean())
    else: r['length_width'] = 0.
    return r

# ------------------------------------------------------------------ E
ZF = np.arange(-48, 504.1, 4.8)
def first_run(b, start, n=2):
    """first index >= start (per row) from which b holds n samples in a row; -1 if none"""
    c = b.copy()
    for k in range(1, n): c[:, :-k] &= b[:, k:]; c[:, -k:] = False
    c &= np.arange(b.shape[1])[None] >= np.asarray(start)[:, None]; i = c.argmax(1); return np.where(c.any(1), i, -1)

def cross(C, i, t):
    """linear position (um) where C passes t between samples i-1 and i"""
    r = np.arange(len(C)); a, b = C[r, i - 1], C[r, i]; f = np.where(np.abs(b - a) > 1e-3, (t - a) / np.where(np.abs(b - a) > 1e-3, b - a, 1), 1); return ZF[i] - 4.8 * (1 - np.clip(f, 0, 1))

def ray_table(ct0, sur0, inkp, P, n, t0):
    """what a ray outward from each point of the written face meets"""
    C = rays(ct0, P, n, UM0, ZF); S = rays(sur0, P, n, UM0, ZF) > .5; I = rays(inkp, P, n, UM1, ZF); z0 = int(np.argmin(np.abs(ZF))); st = np.full(len(P), z0 + 2)
    out = first_run(~S, st, 2); ent = np.where(out >= 0, first_run(S, np.maximum(out, 0), 2), -1); ex = np.where(ent >= 0, first_run(~S, np.maximum(ent, 0), 3), -1); ok = (out >= 0) & (out <= z0 + 6) & (ent > 0) & (ex > 0)
    down = first_run(C < t0, np.full(len(P), z0), 2); gap = (down >= 0) & (down < ent); up = np.where(gap, first_run(C >= t0, np.maximum(down, 0), 2), -1); gap &= (up > 0) & (up <= ent + 2)
    e = np.maximum(ex, 1); a = np.maximum(ent, 1); u = np.maximum(up, 1); pitch = ZF[e] - 2.4; g = cross(C, u, t0); T = pitch - g; slab = ZF[e] - ZF[a]; w0 = (ZF >= -20) & (ZF <= 10)
    al = np.arange(-4, 13); idx = np.clip(u[:, None] + al[None], 0, len(ZF) - 1); r = np.arange(len(P))[:, None]
    return dict(ok=ok, gap=gap, pitch=pitch, g=g, T=T, slab=slab, C=C, I=I, ink0=I[:, w0].mean(1), inkmax=I[:, (ZF >= -30) & (ZF <= 20)].max(1), Cv=C[r, idx], Iv=I[r, idx], al=al * 4.8)

NAMES = ['pitch', 'gapped', 'gap', 'T', 'slab', 'ink_own', 'ink_next', 'ct_next', 'slab_behind', 'ct_own']   # one number per ray
def scalars(t, back):
    nan = np.nan; k = t['ok']; g = k & t['gap']; wide = g & (t['g'] >= 30); v = (t['al'] >= -5) & (t['al'] <= 20)
    c = [np.where(k, t['pitch'], nan), np.where(k, t['gap'] * 1., nan), np.where(g, t['g'], nan), np.where(g, t['T'], nan), np.where(k, t['slab'], nan), t['ink0'], np.where(wide, t['Iv'][:, v].mean(1), nan), np.where(wide, t['Cv'][:, v].mean(1), nan),
         np.where(back['ok'], back['slab'], nan), t['C'][:, (ZF >= -20) & (ZF <= 10)].mean(1)]
    return np.stack(c, 1).astype(np.float64)

BINS = ((30, 50), (50, 70), (70, 100), (100, 150))   # gap in um; under 30 um blur cannot be told from contact
CP = [f'{a}_{lo}' for lo, _ in BINS for a in ('own', 'next', 'back', 'air_own', 'air')] + ['far']; ZB = np.arange(-48, 254.1, 4.8)
def copy_columns(t, inkp, P, n, pool_g, rng):
    """per gap bin: ink on the own face; ink at the next sheet's back; ink as far behind the own face (blur without a next sheet's back there); and, on rays whose gap is at least
    45 um longer, ink at the same distance in free air. pool_g: gaps of the block, from which the air rays borrow their distance. 'far': ink at the next written face (shared lines)"""
    Ib = rays(inkp, P, -n, UM1, ZB); m = len(P); X = np.full((m, len(CP)), np.nan); ok = t['ok'] & t['gap']; g = t['g']
    def at(I, z, c):   # mean of I over [c - 5, c + 20] um, linear, per ray
        q = c[:, None] + np.arange(-5, 20.1, 5.)[None]; f = np.clip((q - z[0]) / 4.8, 0, len(z) - 1.001); i = f.astype(int); f = f - i; k = np.arange(len(c))[:, None]; return (I[k, i] * (1 - f) + I[k, i + 1] * f).mean(1)
    for b, (lo, hi) in enumerate(BINS):
        j = 5 * b; k = np.flatnonzero(ok & (g >= lo) & (g < hi)); X[k, j] = t['ink0'][k]; X[k, j + 1] = at(t['I'][k], ZF, g[k]); X[k, j + 2] = at(Ib[k], ZB, g[k]); pg = pool_g[(pool_g >= lo) & (pool_g < hi)]
        if len(pg) < 50: continue
        w = np.flatnonzero(ok & (g >= lo + 45)); d = pg[rng.integers(0, len(pg), len(w))]; q = g[w] >= d + 45; w, d = w[q], d[q]; X[w, j + 3] = t['ink0'][w]; X[w, j + 4] = at(t['I'][w], ZF, d)
    k = np.flatnonzero(t['ok']); c = t['pitch'][k]; X[k, -1] = at(t['I'][k], ZF, np.clip(c - 15, 0, 480)); return X

PIX, LAG = 25., 48     # correlation map: 25 um pixels, lags to 1.2 mm
def lag_maps(own, others, uv, comp):
    """slope of each other quantity on the ink of the own face, as a function of the shift along the winding (first axis) and in height; sums, so that blocks can be added.
    own, others[k]: one value per point (NaN = none)"""
    from scipy import fft as sf
    n = 2 * LAG + 1; A = np.zeros((len(others), 2, n, n)); V = np.zeros(2)
    for c in np.unique(comp):
        k = np.flatnonzero(comp == c); i = ((uv[k] - uv[k].min(0)) / PIX).astype(int); sh = i.max(0) + 1; ix = i[:, 0] * sh[1] + i[:, 1]; s = [sf.next_fast_len(max(int(v), LAG + 1) + LAG + 1, True) for v in sh]
        def grid(v): m = np.isfinite(v); w = np.bincount(ix[m], minlength=sh[0] * sh[1]).reshape(sh); g = np.bincount(ix[m], v[m], sh[0] * sh[1]).reshape(sh); return np.where(w > 0, g / np.maximum(w, 1), 0), w > 0
        a, ma = grid(own[k]); a = np.where(ma, a - a[ma].mean(), 0); V += [(a ** 2).sum(), ma.sum()]; FA, FM = np.conj(sf.rfft2(a, s)), np.conj(sf.rfft2(ma.astype(float), s)); take = lambda x: np.roll(sf.irfft2(x, s), (LAG, LAG), (0, 1))[:n, :n]
        for q, v in enumerate(others):
            b, mb = grid(v[k])
            if mb.sum() < 50: continue
            b = np.where(mb, b - b[mb].mean(), 0); A[q, 0] += take(FA * sf.rfft2(b, s)); A[q, 1] += take(FM * sf.rfft2(mb.astype(float), s))
    return A, V

def map_numbers(A, V):
    """slope map, place of its peak, widths at half height above the shelf at 0.7 to 1.2 mm along / in height"""
    B = A[0] / np.maximum(A[1], 1) / (V[0] / max(V[1], 1)); B = np.where(A[1] > A[1].max() * .02, B, np.nan); L = LAG; c = B[L - 12:L + 13, L - 12:L + 13]
    if not np.isfinite(c).any(): return None
    i = np.unravel_index(np.nanargmax(c), c.shape); far = lambda x: float(np.nanmean(np.r_[x[:21], x[-21:]])); al, he = B[:, L], B[L]
    def width(x, base):
        h = (x[L] + base) / 2; o = 0
        for d in (1, -1):
            j = L
            while 0 < j < 2 * L and x[j] > h: j += d
            o += abs(j - L) - .5
        return o * PIX
    return dict(zero=float(B[L, L]), peak=float(np.nanmax(c)), peak_at_um=[float((i[0] - 12) * PIX), float((i[1] - 12) * PIX)], shelf_along=far(al), shelf_height=far(he), width_along_um=width(al, far(al)), width_height_um=width(he, far(he)))

def back_table(sur0, P, n):
    """the slab behind (the sheet that lies behind the written sheet): control, ink cannot press on it through its own sheet"""
    S = rays(sur0, P, -n, UM0, ZF) > .5; z0 = int(np.argmin(np.abs(ZF))); out = first_run(~S, np.full(len(P), z0 + 1), 2); ent = np.where(out >= 0, first_run(S, np.maximum(out, 0), 2), -1); ex = np.where(ent >= 0, first_run(~S, np.maximum(ent, 0), 3), -1)
    return dict(ok=(out >= 0) & (ent > 0) & (ex > 0), slab=ZF[np.maximum(ex, 1)] - ZF[np.maximum(ent, 1)])

def status(inkmax, P, comp):
    """1 ink, 2 bare 0.15 to 1 mm from ink on the same piece of sheet, 0 neither"""
    s = np.zeros(len(P), np.uint8); s[inkmax >= 128] = 1
    for c in np.unique(comp):
        k = np.flatnonzero(comp == c); i = k[s[k] == 1]; b = k[inkmax[k] < 25]
        if len(i) < 20 or not len(b): s[i] = 0; continue
        d = cKDTree(P[i]).query(P[b])[0] * UM1; s[b[(d >= 150) & (d <= 1000)]] = 2
    return s

def moved1(s, uv, trees, rng, ax):
    """false map: the ink pattern moved along the winding only (ax 0: same height, text lines stay on themselves) or in height only (ax 1), wrapping, 0.4 mm or more; also turned over along that axis at random"""
    out = np.zeros_like(s)
    for k, q, lo, L, T in trees:
        w = q.copy()
        if rng.random() < .5: w[:, ax] = L[ax] - w[:, ax]
        h = min(400., L[ax] / 3); w[:, ax] = (w[:, ax] + rng.uniform(h, max(h + 1, L[ax] - h))) % L[ax]; d, j = T.query(w); r = s[k][j]; r[d > 40] = 0; out[k] = r
    return out

def moved(s, uv, comp, rng):
    """false map: the ink pattern of each piece of sheet moved inside that piece (wrapping), by 0.5 mm or more"""
    out = np.zeros_like(s)
    for c in np.unique(comp):
        k = np.flatnonzero(comp == c); q = uv[k]; lo, L = q.min(0), np.ptp(q, 0) + 1e-6; sh = rng.uniform(.5, max(.6, L.max() / 1000 - .5)) * 1000; a = rng.uniform(0, 2 * np.pi); fl = rng.choice([-1, 1], 2)
        w = ((q - lo) * fl + sh * np.array([np.cos(a), np.sin(a)])) % L; d, j = cKDTree(q - lo).query(w); r = s[k][j]; r[d > 40] = 0; out[k] = r
    return out

def cells(X, s, cell):
    """per cell and class: sums and counts of every column (NaN left out)"""
    u, b = np.unique(cell, return_inverse=True); S = np.zeros((2, len(u), X.shape[1])); N = np.zeros_like(S); F = np.isfinite(X); X0 = np.where(F, X, 0)
    for g in (0, 1):
        k = s == g + 1
        for c in range(X.shape[1]): S[g, :, c] = np.bincount(b[k], X0[k, c], len(u)); N[g, :, c] = np.bincount(b[k], F[k, c], len(u))
    return S, N

def pooled(S, N, minn=30):
    """weighted mean over cells of (ink mean - bare mean), standard error from the spread between cells"""
    C = S.shape[2]; D = np.full(C, np.nan); E = np.full(C, np.nan); K = np.zeros(C, int)
    for c in range(C):
        k = (N[:, :, c] >= minn).all(0); K[c] = k.sum()
        if K[c] < 8: continue
        d = S[0, k, c] / N[0, k, c] - S[1, k, c] / N[1, k, c]; w = N[0, k, c] * N[1, k, c] / (N[0, k, c] + N[1, k, c]); w = w / w.sum(); D[c] = w @ d; E[c] = np.sqrt((w ** 2) @ (d - D[c]) ** 2 * K[c] / (K[c] - 1))
    return D, E, K

def block(ct0, sur0, ink, seed=0, nnull=100, keep=8, cell_um=1000, log=print, do_d=True):
    """everything for one block; ct0, sur0 on the fine grid, ink on the coarse grid (uint8)"""
    sur1 = pool2(sur0 > 0, 'max'); ct1 = pool2(ct0, 'mean'); t0 = otsu(ct0[ct0 > 0]) if (ct0 > 0).any() else 0; r = dict(threshold=t0, papyrus_share=float((ct0 > 0).mean()), slab_share=float(sur1.mean())); P, n = faces(sur1, keep, seed); o = orient(ct0, P, n)
    if o is None: r['skip'] = 'no clear sheet direction'; return r, None
    r['step_outer'], r['step_inner'] = o['step_outer'], o['step_inner']; r['oriented'] = o['step_inner'] - o['step_outer'] >= 2; m = ink >= 128; r['ink_share'] = float(m.mean())
    k = o['near'] & (np.sign(o['c']) == o['sign']) if r['oriented'] else np.ones(len(P), bool); PA, nA = P[k], n[k]   # hole test: outer face only
    if not do_d: r['D'] = None
    else: r['D'] = test_d(m, sur1, ct1, PA, nA, t0)
    rng = np.random.default_rng(seed + 7); sh = int(1000 / UM1); r['D_shift'] = [] if not do_d else [test_d(m, sur1, ct1, PA, nA, t0, roll=tuple(int(v) for v in s), detail=False) for s in np.round(sh * (lambda v: v / np.linalg.norm(v, axis=1)[:, None])(rng.normal(size=(6, 3)))).astype(int)]; test_d.key = test_d.dist = None; log('D', r['D'] and {k: r['D'].get(k) for k in ('off_face', 'hole', 'length_width')})
    if not r['oriented']: r['skip'] = 'face direction not clear'; return r, None
    P, n = PA, nA; lab, _ = nd.label(sur1, np.ones((3, 3, 3))); comp = lab[tuple(P.T)]; del lab
    a = np.bincount(comp); k = a[comp] * keep * (UM1 * 1e-3) ** 2 >= 1; P, n, comp = P[k], n[k], comp[k]; r['points'], r['pieces'] = len(P), len(np.unique(comp))
    if len(P) < 1000: r['skip'] = 'too little written face'; return r, None
    n0 = o['n0'] * o['sign']; e1 = np.cross(n0, [1, 0, 0]); r['axis_clear'] = float(np.linalg.norm(e1))      # along the winding = square to the normal and to the scroll's long axis z
    if r['axis_clear'] < .5: r['skip'] = 'sheet square to the scroll axis'; return r, None
    e1 /= np.linalg.norm(e1); uv = np.stack([P @ e1, P @ np.cross(n0, e1)], 1) * UM1; X, Q, IM, Y = [], [], [], []; sf = (sur0 > 0).view(np.uint8); rg = np.random.default_rng([seed, 77]); q = np.sort(rg.permutation(len(P))[:CH]); t = ray_table(ct0, sf, ink, P[q], n[q], t0); pool_g = t['g'][t['ok'] & t['gap']]
    for i in range(0, len(P), CH):
        q = slice(i, i + CH); t = ray_table(ct0, sf, ink, P[q], n[q], t0); X.append(scalars(t, back_table(sf, P[q], n[q]))); Y.append(copy_columns(t, ink, P[q], n[q], pool_g, rg)); IM.append(t['inkmax']); g = (t['ok'] & t['gap'] & (t['g'] >= 30))[:, None]; Q.append(np.where(g, np.c_[t['Cv'], t['Iv']], np.nan).astype(np.float32)); al = t['al']; Q[-1] = np.c_[t['C'], t['I'], Q[-1]].astype(np.float32)
    X, Q, IM, Y = np.concatenate(X), np.concatenate(Q), np.concatenate(IM), np.concatenate(Y); s = status(IM, P, comp); r['n_ink'], r['n_bare'] = int((s == 1).sum()), int((s == 2).sum()); r['ray_ok'] = float(np.isfinite(X[:, 0]).mean()); r['gapped'] = float(np.nanmean(X[:, 1])); r['median'] = {c: float(np.nanmedian(X[:, i])) for i, c in enumerate(NAMES)}; r['gap_bins'] = [int(np.isfinite(Y[:, 5 * b]).sum()) for b in range(4)]
    cell = comp.astype(np.int64) * 10000 + np.floor((uv - uv.min(0)) / cell_um).astype(int) @ np.array([50, 1]); A, V = lag_maps(X[:, 5], [X[:, 5], X[:, 6], Y[:, -1]], uv, comp); X = np.c_[X, Y]; S, N = cells(X, s, cell); SQ, NQ = cells(Q, s, cell); del Q; trees = []
    for c in np.unique(comp): k = np.flatnonzero(comp == c); lo = uv[k].min(0); trees.append((k, uv[k] - lo, lo, np.ptp(uv[k], 0) + 1e-6, cKDTree(uv[k] - lo)))
    nul = {}
    for kind in ('any', 'along', 'height'):   # 'any' = the moves of the frozen rules
        H = []
        for i in range(nnull):
            g = np.random.default_rng([seed, i] if kind == 'any' else [seed, i, 1 + (kind == 'height')]); s2 = moved(s, uv, comp, g) if kind == 'any' else moved1(s, uv, trees, g, int(kind == 'height')); k = s2 > 0; a, b = np.zeros_like(S), np.zeros_like(N); u, ci = np.unique(cell, return_inverse=True); a0, b0 = cells(X[k], s2[k], ci[k]); w = np.unique(ci[k]); a[:, w], b[:, w] = a0, b0; H.append((a, b))
        nul['S_' + kind] = np.stack([a for a, _ in H]).astype(np.float32); nul['N_' + kind] = np.stack([b for _, b in H]).astype(np.int32)
    keepc = (N[:, :, 5] >= 1).all(0); D, E, K = pooled(S, N); r['E'] = {c: [float(D[i]), float(E[i]), int(K[i])] for i, c in enumerate(NAMES + CP)}; log('E', r['n_ink'], r['n_bare'], {c: SHOW(v, 2) for c, v in r['E'].items() if c in ('T', 'gap', 'ink_next')})
    return r, dict(S=S, N=N, SQ=SQ[:, keepc].astype(np.float32), NQ=NQ[:, keepc].astype(np.float32), A=A, V=V, **nul)
