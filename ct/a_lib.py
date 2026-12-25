"""Test A: alignment, blocked ink-minus-bare profile, matched filter. Depth is the last axis everywhere."""
import numpy as np
from scipy import ndimage as nd
from scipy.signal import fftconvolve

# ---------- alignment from CT only ----------
def bandpass(a, m, lo=1.0, hi=8.0):
    a = np.where(m, a, 0).astype(np.float32); m = m.astype(np.float32)
    g = lambda s: nd.gaussian_filter(a, s) / np.maximum(nd.gaussian_filter(m, s), 1e-3)
    return np.where(m > 0, g(lo) - g(hi), 0)

def warp(img, A, shape, order=1):
    """img sampled at A[:,:2]@(y,x)+A[:,2] for every target pixel (y,x)"""
    return nd.affine_transform(img, A[:, :2], A[:, 2], output_shape=shape, order=order, mode='constant', cval=0)

def tile_shifts(T, F, want, tile=128, step=64, R=16):
    """T target image, F source already on the target grid (nominal). Shift d: F(y+d) matches T(y)."""
    out = []; H, W = T.shape
    for y in range(R, H - tile - R, step):
        for x in range(R, W - tile - R, step):
            if want[y:y + tile, x:x + tile].mean() < .3: continue
            t = T[y:y + tile, x:x + tile]; f = F[y - R:y + tile + R, x - R:x + tile + R]
            if (t == 0).mean() > .3 or (f == 0).mean() > .3: continue
            t = t - t.mean(); n = t.size
            c = fftconvolve(f, t[::-1, ::-1], 'valid')
            k = np.ones((tile, tile), np.float32); s1 = fftconvolve(f, k, 'valid'); s2 = fftconvolve(f * f, k, 'valid')
            c = c / np.sqrt(np.maximum(s2 - s1 ** 2 / n, 1e-6) * (t ** 2).sum())
            i, j = np.unravel_index(c.argmax(), c.shape); p = c[i, j]
            if p < .25 or i in (0, 2 * R) or j in (0, 2 * R): continue
            q = lambda a, b, d: .5 * (a - d) / (a - 2 * b + d) if a - 2 * b + d < 0 else 0.
            dy = i + q(c[i - 1, j], p, c[i + 1, j]) - R; dx = j + q(c[i, j - 1], p, c[i, j + 1]) - R
            out.append((y + (tile - 1) / 2, x + (tile - 1) / 2, dy, dx, p))
    return np.array(out).reshape(-1, 5)

def align(T, Tm, F, Fm, ratio, want):
    """returns 2x3 matrix target pixel -> source pixel, tiles used, spread in pixels"""
    A = np.array([[ratio, 0, 0], [0, ratio, 0]], float); T = bandpass(T, Tm); Fb = bandpass(F, Fm); info = []
    for it in range(3):
        t = tile_shifts(T, warp(Fb, A, T.shape), want, R=24 if it == 0 else 10)
        if len(t) < 6: return A, len(t), 99., info
        X = np.c_[t[:, :2], np.ones(len(t))]; k = np.ones(len(t), bool)
        med = np.median(t[:, 2:4], 0); k = np.hypot(*(t[:, 2:4] - med).T) < 8
        for _ in range(8):
            if k.sum() < 6: return A, int(k.sum()), 99., info
            B = np.linalg.lstsq(X[k], t[k, 2:4], rcond=None)[0]; r = np.hypot(*(t[:, 2:4] - X @ B).T)
            k = r < max(1.0, 3 * np.median(r[k]))
        # source = A @ (p + d(p)), d = X B
        D = np.array([[1 + B[0, 0], B[1, 0], B[2, 0]], [B[0, 1], 1 + B[1, 1], B[2, 1]], [0, 0, 1.]])
        A = (np.vstack([A, [0, 0, 1]]) @ D)[:2]; rms = float(np.sqrt((r[k] ** 2).mean()))
        info.append((len(t), int(k.sum()), rms, float(np.abs(t[k, 2:4]).max()), float(np.median(t[k, 4]))))
    return A, int(k.sum()), rms, info

# ---------- label classes ----------
def classes(ink, sup, px_um):
    """1 = ink core, 2 = bare ring, 3 = other supervised, 0 = ignore"""
    d_in = nd.distance_transform_edt(ink) * px_um; d_out = nd.distance_transform_edt(~ink) * px_um
    c = np.zeros(ink.shape, np.uint8); c[sup] = 3
    c[ink & (d_in > 20)] = 1; c[sup & ~ink & (d_out >= 300) & (d_out <= 1000)] = 2
    return c

def centre_shift(V, ok, z_um, px_um):
    """depth index of the local sheet centre minus the middle (integer steps)"""
    nz = V.shape[2]; mid = (nz - 1) / 2; R = int(round(37 / z_um)); lo, hi = int(np.floor(mid)) - R, int(np.ceil(mid)) + R + 1
    pad = 2 * int(np.ceil(19 / z_um)); a, b = max(0, lo - pad), min(nz, hi + pad)
    out = np.empty(ok.shape, np.int16); step, ov = 512, int(np.ceil(5 * 28 / px_um))                 # row slabs keep memory low
    for r0 in range(0, len(V), step):
        a0, a1 = max(0, r0 - ov), min(len(V), r0 + step + ov); v, o = V[a0:a1], ok[a0:a1]
        w = np.maximum(nd.gaussian_filter(o.astype(np.float32), 28 / px_um), 1e-3); s = np.empty(o.shape + (b - a,), np.float32)
        for k in range(a, b): s[..., k - a] = nd.gaussian_filter(np.where(o, v[..., k], 0).astype(np.float32), 28 / px_um) / w
        s = nd.gaussian_filter1d(s, 19 / z_um, axis=2)[r0 - a0:r0 - a0 + step]; out[r0:r0 + step] = s[..., lo - a:hi - a].argmax(2) + lo - int(round(mid))
    return out

# ---------- blocked profile ----------
def cols(V, y, x, shift=None):
    if shift is None: return V[y, x].astype(np.float32)
    nz = V.shape[2]; z = np.clip(np.arange(nz)[None] + shift[y, x][:, None], 0, nz - 1); return V[y[:, None], x[:, None], z].astype(np.float32)

def profile(C, cls, by, bx, nb, minpx=50):
    """C (n,nz); cls 1/2; block ids. returns D, SE, number of blocks, block residual table"""
    b = by.astype(np.int64) * nb + bx; u, b = np.unique(b, return_inverse=True); n = len(u); nz = C.shape[1]
    S = np.zeros((2, n, nz)); N = np.zeros((2, n))
    for g in (0, 1):
        k = cls == g + 1; N[g] = np.bincount(b[k], minlength=n)
        o = np.argsort(b[k], kind='stable'); cc = np.cumsum(np.vstack([np.zeros((1, nz)), C[k][o]]), 0, dtype=np.float64)
        e = np.concatenate([[0], np.cumsum(N[g]).astype(int)]); S[g] = cc[e[1:]] - cc[e[:-1]]
    good = (N >= minpx).all(0)
    if good.sum() < 5: return None
    D = S[0][good] / N[0][good][:, None] - S[1][good] / N[1][good][:, None]; w = N[0][good] * N[1][good] / (N[0][good] + N[1][good]); w = w / w.sum()
    m = w @ D; nbk = int(good.sum()); se = np.sqrt((w ** 2) @ (D - m) ** 2 * nbk / (nbk - 1))
    return m, se, nbk, (u[good], D - m, w)

def block_corr(res, nb):
    u, R, w = res; pos = {int(k): i for i, k in enumerate(u)}; a = []; R = R / R.std(0)
    for k, i in pos.items():
        for q in (k + 1, k + nb):
            if q in pos and not (q == k + 1 and q % nb == 0): a.append((R[i] * R[pos[q]]).mean())
    return (float(np.mean(a)), len(a)) if a else (0., 0)

def points(cls, stride):
    y, x = np.nonzero(cls[::stride, ::stride]); y, x = y * stride, x * stride; return y, x, cls[y, x]

def false_map(rng, kind, y, x, H, W, px_um):
    """moves label points: 0 shift, 1 mirror+shift, 2 rotation+shift"""
    cy, cx = y.mean(), x.mean(); a, b = y - cy, x - cx
    if kind == 1:
        if rng.random() < .5: a = -a
        else: b = -b
    if kind == 2:
        k = rng.integers(1, 4)
        for _ in range(k): a, b = b, -a
    r = np.sqrt(rng.uniform(1.5 ** 2, 12 ** 2)) * 1000 / px_um; t = rng.uniform(0, 2 * np.pi)
    y2, x2 = np.round(a + cy + r * np.sin(t)).astype(int), np.round(b + cx + r * np.cos(t)).astype(int)
    k = (y2 >= 0) & (y2 < H) & (x2 >= 0) & (x2 < W); return y2, x2, k

def draw_false(rng, kind, y, x, ok, px_um, need=.7, tries=400):
    for _ in range(tries):
        y2, x2, k = false_map(rng, kind, y, x, *ok.shape, px_um); k2 = k.copy(); k2[k] = ok[y2[k], x2[k]]
        if k2.mean() >= need: return y2, x2, k2
    return None

# ---------- features and matched filter ----------
def zpool(nz, z_um):
    f = max(1, int(round(9.0 / z_um))); n = nz // f; a = (nz - n * f) // 2; return [(a + i * f, a + (i + 1) * f) for i in range(n)]

class Feat:
    """box means are prepared once for the whole target grid"""
    def __init__(s, V, thr, z_um):
        s.V, s.thr, s.zb = V, thr, zpool(V.shape[2], z_um); s.off = [(a, b) for a in (-6, -3, 0, 3, 6) for b in (-6, -3, 0, 3, 6)]
    def cells(s, y, x, what, thr):
        """n x 25 x nz"""
        out = np.empty((len(y), 25, len(s.zb)), np.float32); H, W = s.V.shape[:2]
        pap_s = pap_n = None
        if what == 'bright': pap_s = np.zeros((len(y), 25), np.float32); pap_n = np.zeros((len(y), 25), np.float32)
        for i, (a, b) in enumerate(s.off):
            acc = 0
            for dy in (-1, 0, 1):
                for dx in (-1, 0, 1):
                    c = s.V[np.clip(y + a + dy, 0, H - 1), np.clip(x + b + dx, 0, W - 1)]
                    if what == 'bright': m = c > thr; pap_s[:, i] += (c * m).sum(1, dtype=np.float32); pap_n[:, i] += m.sum(1)
                    elif what == 'shape': acc = acc + (c > thr).astype(np.float32)
                    else: acc = acc + c.astype(np.float32)
            if what != 'bright': out[:, i] = np.stack([acc[:, p:q].mean(1) for p, q in s.zb], 1) / 9
        return pap_s / np.maximum(pap_n, 1) if what == 'bright' else out
    def get(s, y, x, name):
        n = len(y)
        if name == 'BRIGHT': return s.cells(y, x, 'bright', s.thr)
        if name.startswith('SHAPE'): return s.cells(y, x, 'shape', s.thr + (int(name[5:]) if len(name) > 5 else 0)).reshape(n, -1)
        if name == 'BOTH': return np.c_[s.get(y, x, 'BRIGHT'), s.get(y, x, 'SHAPE')]
        g = s.cells(y, x, 'grey', 0)
        if name == 'FULL': return g.reshape(n, -1)
        if name == 'COL3': return g[:, 12]
        if name == 'COL15': return g.mean(1)
        raise ValueError(name)

def lda(X, t, lam=.1):
    mu, sd = X.mean(0), X.std(0) + 1e-6; Z = (X - mu) / sd; a, b = Z[t == 1], Z[t == 0]; ma, mb = a.mean(0), b.mean(0)
    C = (a - ma).T @ (a - ma) + (b - mb).T @ (b - mb); C = C / len(Z); d = np.sqrt(np.diag(C)) + 1e-6; C = C / d[:, None] / d[None]
    w = np.linalg.solve(C + lam * np.eye(len(C), dtype=C.dtype), (ma - mb) / d)
    w = w / np.sqrt(max(float(w @ C @ w), 1e-12)) / d   # unit within-class spread, so folds can be pooled
    return mu, sd, w
def apply(m, X): return ((X - m[0]) / m[1]) @ m[2]

def auc(s, t, w=None):
    """rank AUC with ties and optional weights"""
    o = np.argsort(s, kind='stable'); s, t = s[o], t[o].astype(bool); w = np.ones(len(s)) if w is None else w[o]
    e = np.flatnonzero(np.r_[True, s[1:] != s[:-1]]); wn = np.add.reduceat(np.where(t, 0, w), e); wp = np.add.reduceat(np.where(t, w, 0), e)
    P, N = wp.sum(), wn.sum(); return float((wp * (np.cumsum(wn) - wn / 2)).sum() / (P * N)) if P > 0 and N > 0 else np.nan

def boot(scores, t, bid, rng, n=400):
    """block bootstrap; scores: dict name -> array. returns dict name -> n values (same resamples for all)"""
    u, b = np.unique(bid, return_inverse=True); out = {k: [] for k in scores}
    for _ in range(n):
        w = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))[b].astype(float)
        for k, s in scores.items(): out[k].append(auc(s, t, w))
    return {k: np.array(v) for k, v in out.items()}

def folds(y, x, px_um, seed=1, side_um=4200, nf=4):
    """square blocks with balanced random folds; distance to the test squares gives the buffer"""
    q = side_um / px_um; a, b = (y // q).astype(int), (x // q).astype(int); nb = b.max() + 2; u, inv = np.unique(a * nb + b, return_inverse=True)
    f = np.random.default_rng(seed).permutation(np.arange(len(u)) % nf); return f[inv], q

def cv(X, t, y, x, fold, q, buf=16, fit=lda, app=apply, nf=4):
    out = np.full(len(t), np.nan)
    A, B = (y // q).astype(int), (x // q).astype(int); fm = {(int(i), int(j)): int(k) for i, j, k in zip(A, B, fold)}
    # training pixel is dropped for fold k if any corner of its buffer square lies in a square of fold k
    near = np.zeros((len(t), nf), bool)
    for dy in (-buf, 0, buf):
        for dx in (-buf, 0, buf):
            ka, kb = ((y + dy) // q).astype(int), ((x + dx) // q).astype(int)
            key = ka * 100000 + kb; u, inv = np.unique(key, return_inverse=True); f = np.array([fm.get((int(v) // 100000, int(v) % 100000), -1) for v in u])[inv]
            for k in range(nf): near[:, k] |= f == k
    for k in range(nf):
        te = fold == k; tr = ~near[:, k] & (t >= 0)
        if te.sum() == 0 or (t[tr] == 1).sum() < 50 or (t[tr] == 0).sum() < 50: continue
        s = app(fit(X[tr], t[tr]), X[te]); ref = t[tr]; out[te] = s
    return out

def otsu(V, ok):
    h = np.bincount(V[::4, ::4][ok[::4, ::4]].ravel(), minlength=256).astype(float); h[0] = 0; p = h / h.sum(); w = np.cumsum(p); m = np.cumsum(p * np.arange(256))
    with np.errstate(all='ignore'): v = (m[-1] * w - m) ** 2 / (w * (1 - w))
    return int(np.nanargmax(v))
