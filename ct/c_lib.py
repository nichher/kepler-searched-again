"""Test C: registration, Fourier shell correlation, filters made afterwards, paired ink statistics. Volumes are (z, y, x)."""
import numpy as np
from scipy import fft as sf, ndimage as nd
import a_lib as L
WORKERS = 8

def ncc(a, b): a = a - a.mean(); b = b - b.mean(); return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-20))

def find_shift(F, T, R):
    """T (n^3) is matched inside F ((n + 2R)^3): F[R + d + x] ~ T[x]. Sub-voxel d, best match."""
    n = np.array(T.shape); t = (T - T.mean()).astype(np.float32); s = [sf.next_fast_len(int(v), True) for v in F.shape]; f = (F - F.mean()).astype(np.float32); FF = sf.rfftn(f, s, workers=WORKERS)
    c = sf.irfftn(FF * np.conj(sf.rfftn(t, s, workers=WORKERS)), s, workers=WORKERS)[:2 * R + 1, :2 * R + 1, :2 * R + 1]
    k = np.zeros(s, np.float32); k[:n[0], :n[1], :n[2]] = 1; K = np.conj(sf.rfftn(k, s, workers=WORKERS)); box = lambda x: sf.irfftn(sf.rfftn(x, s, workers=WORKERS) * K, s, workers=WORKERS)[:2 * R + 1, :2 * R + 1, :2 * R + 1]
    v = np.maximum(box(f * f) - box(f) ** 2 / t.size, 1e-12); c = c / np.sqrt(v * float((t * t).sum())); i = np.unravel_index(c.argmax(), c.shape); d = np.array(i, float) - R
    edge = any(v in (0, 2 * R) for v in i); best = float(c[i])
    if edge: return d, best, True
    g = np.stack(np.meshgrid(*[np.arange(v, dtype=np.float32) for v in n], indexing='ij')); co = nd.spline_filter(f, 3, output=np.float32)
    for _ in range(6):   # least squares T = a F(d) + b + a grad F . step: exact below a voxel also when the pattern is layered
        m = nd.map_coordinates(co, g + (R + d)[:, None, None, None].astype(np.float32), order=3, prefilter=False, mode='nearest', output=np.float32); G = np.gradient(m); k = (slice(1, -1),) * 3; X = np.stack([m[k].ravel(), np.ones(m[k].size, np.float32)] + [v[k].ravel() for v in G], 1)
        q = np.linalg.solve(X.T.astype(np.float64) @ X + 1e-9 * np.eye(5), X.T.astype(np.float64) @ t[k].ravel()); st = np.clip(q[2:] / q[0] if abs(q[0]) > 1e-3 else np.zeros(3), -.5, .5); d = d + st
        if np.abs(st).max() < .01: break
    if np.abs(d + R - np.array(i)).max() > 1.5: return d, best, True      # ran away
    return d, ncc(m, t), False

def coarse(big, small, R):
    """whole-voxel offset d with big[R + d + x] ~ small[x] for a wide search R = (z, y, x), and the match there"""
    s = [sf.next_fast_len(int(v), True) for v in big.shape]; t = (small - small.mean()).astype(np.float32); f = (big - big.mean()).astype(np.float32); W_ = tuple(slice(0, 2 * r + 1) for r in R); FF = sf.rfftn(f, s, workers=WORKERS); k = np.zeros(s, np.float32); k[tuple(slice(0, v) for v in t.shape)] = 1; K = np.conj(sf.rfftn(k, s, workers=WORKERS))
    c = sf.irfftn(FF * np.conj(sf.rfftn(t, s, workers=WORKERS)), s, workers=WORKERS)[W_]; b = lambda x: sf.irfftn(sf.rfftn(x, s, workers=WORKERS) * K, s, workers=WORKERS)[W_]; v = np.maximum(b(f * f) - b(f) ** 2 / t.size, 1e-3 * float((t * t).sum())); c = c / np.sqrt(v * float((t * t).sum())); i = np.unravel_index(c.argmax(), c.shape); return np.array(i) - np.array(R), float(c[i])

def fit_shift(P, D, order=1):
    """D ~ a + B (P - mean); robust. order 0: constant. Axes along which the points spread under 150 voxels get no slope."""
    m = P.mean(0); s = np.ptp(P, axis=0) >= 150; cols = [np.ones(len(P))] + ([(P[:, a] - m[a]) for a in range(3) if s[a]] if order and len(P) >= 15 else []); X = np.stack(cols, 1); k = np.ones(len(P), bool)
    for _ in range(6): B = np.linalg.lstsq(X[k], D[k], rcond=None)[0]; r = np.linalg.norm(D - X @ B, axis=1); k = r < max(.3, 3 * np.median(r[k]))
    M = np.zeros((4, 3)); M[0] = B[0]; j = 1
    if len(cols) > 1:
        for a in range(3):
            if s[a]: M[a + 1] = B[j]; j += 1
    f = lambda q: (M[0] + (np.asarray(q, np.float32) - m.astype(np.float32)) @ M[1:]).astype(np.float32); return f, dict(shift=M[0].round(3).tolist(), slope=M[1:].round(6).tolist(), used=int(k.sum()), of=len(P), spread_vox=float(np.sqrt((r[k] ** 2).mean() / 3)))

def shells(shape):
    f = np.meshgrid(sf.fftfreq(shape[0]), sf.fftfreq(shape[1]), sf.rfftfreq(shape[2]), indexing='ij'); r = np.sqrt(sum(a * a for a in f)); n = min(shape) // 2; b = np.round(r * 2 * n).astype(int); b[b > n] = n + 1
    ax = np.abs(f[0]) / np.maximum(r, 1e-9); w = np.full(r.shape, 2.); w[..., 0] = 1; w[..., -1] = 1 if shape[2] % 2 == 0 else 2; return b, ax, w, n

class FSC:
    """sums over cubes of |A|^2, |B|^2, Re AB* per shell; all directions, near the slice plane, near the axis"""
    def __init__(s, n): s.b, ax, s.w, s.m = shells((n,) * 3); h = np.hanning(n + 2)[1:-1].astype(np.float32); s.win = h[:, None, None] * h[None, :, None] * h[None, None]; s.part = [np.ones_like(ax, bool), ax < .5, ax > np.sqrt(.75)]; s.sum = {}
    def ft(s, a): a = a - (a * s.win).sum() / s.win.sum(); return sf.rfftn((a * s.win).astype(np.float32), workers=WORKERS)
    def add(s, name, A, B):
        v = np.stack([np.stack([np.bincount(s.b[p], (s.w * x)[p], s.m + 2)[:s.m + 1] for x in (np.abs(A) ** 2, np.abs(B) ** 2, (A * np.conj(B)).real)]) for p in s.part]); s.sum.setdefault(name, []).append(v)
    def curve(s, name, part=0, ix=None):
        v = np.array(s.sum[name]); v = (v if ix is None else v[ix]).sum(0)[part]; return v[2] / np.sqrt(v[0] * v[1] + 1e-30)
    def boot(s, name, part=0, n=200, seed=1):
        N = len(s.sum[name]); r = np.random.default_rng(seed); return np.array([s.curve(name, part, r.integers(0, N, N)) for _ in range(n)])
def full(c): return 2 * c / (1 + c)      # share of signal power in the volume from all angles, when c is the correlation of its two halves

def crossing(c, t):
    """first shell where the curve goes under t and stays there for 2 shells, linear between shells; nan if never"""
    for i in range(2, len(c) - 1):
        if c[i] < t and c[i + 1] < t: return i - 1 + (c[i - 1] - t) / max(c[i - 1] - c[i], 1e-9)
    return np.nan

# ---------- filters made afterwards on the finished volume (Fourier slice theorem: a round filter on every picture = the same round filter in 3D)
PF = dict(kev=113.0, dist=1.2, um=9.362)
def response(wz, wr, db, coeff=4., sigma=1.2, kev=PF['kev'], dist=PF['dist'], um=PF['um']):
    l = np.sqrt(1.239842e-3 / kev * dist * 1e6 * db * np.pi) / um; pf = 2 * (l / (2 * np.pi)) ** 2; wr = np.minimum(wr, np.pi)
    return (1 + coeff - coeff * np.exp(-sigma ** 2 * (wz ** 2 + wr ** 2) / 2)) / (1 + (2 - np.cos(wz) - np.cos(wr)) * pf)
FILTERS = {'delta_beta_100': dict(db=100), 'delta_beta_300': dict(db=300), 'delta_beta_3000': dict(db=3000), 'no_sharpening': dict(db=1000, coeff=0.)}

def refilter(V, hole=None, pad=24, **kw):
    """V made with the published filter -> what another filter would have given. hole: True where V holds nothing (filled with the mean first)"""
    V = V.astype(np.float32)
    if hole is not None: V = np.where(hole, V[~hole].mean() if (~hole).any() else 0, V)
    s = [sf.next_fast_len(n + 2 * pad, True) for n in V.shape]; m = V.mean(); F = sf.rfftn(np.pad(V - m, [(pad, t - n - pad) for n, t in zip(V.shape, s)], mode='reflect' if min(V.shape) > max(t - n - pad for n, t in zip(V.shape, s)) else 'edge'), workers=WORKERS)
    wz = 2 * np.pi * sf.fftfreq(s[0]).astype(np.float32); wy = 2 * np.pi * sf.fftfreq(s[1]).astype(np.float32); wx = 2 * np.pi * sf.rfftfreq(s[2]).astype(np.float32); wr = np.sqrt(wy[:, None] ** 2 + wx[None] ** 2)
    for i, z in enumerate(wz): F[i] *= (response(z, wr, **kw) / response(z, wr, 1000)).astype(np.float32)
    return sf.irfftn(F, s, workers=WORKERS)[tuple(slice(pad, pad + n) for n in V.shape)] + m

# ---------- ink statistics on the same pixels and blocks for all versions
def paired(C, c, by, bx, nb, ref, n=1000, seed=2):
    """C: name -> (points, depths). 't' at the depth where version `ref` is strongest, noise share, ratios with block resampling"""
    T = {}
    for k, v in C.items():
        p = L.profile(v, c, by, bx, nb)
        if p is None: return None
        m, se, nbk, (u, res, w) = p; T[k] = dict(m=m, se=se, B=res + m, w=w)
    w = T[ref]['w']; z = int(np.abs(T[ref]['m'] / T[ref]['se']).argmax()); nbk = len(w); r = np.random.default_rng(seed)
    def stat(ix):
        q = w[ix] / w[ix].sum(); o = {}
        for k, t in T.items(): b = t['B'][ix]; m = q @ b; se = np.sqrt((q ** 2) @ (b - m) ** 2 * len(ix) / (len(ix) - 1)); o[k] = (m, se)
        return o
    def numbers(o):
        t = {k: np.abs(m / se) for k, (m, se) in o.items()}; e = {}
        if 'H0' in t: e['all_over_half'] = 2 * t['ALL'][z] / (t['H0'][z] + t['H1'][z]); v = {k: (o[k][1] ** 2).sum() for k in ('ALL', 'H0', 'H1', 'NOISE')}; e['error_half_over_all'] = np.sqrt((v['H0'] + v['H1']) / 2 / v['ALL']); e['noise_share_of_error'] = v['NOISE'] / v['ALL']
        for k in t:
            if k not in ('H0', 'H1', 'NOISE', 'ALL') and 'ALL' in t: e[k + '_over_all'] = t[k].max() / t['ALL'].max()
        return e
    a = numbers(stat(np.arange(nbk))); B = [numbers(stat(r.integers(0, nbk, nbk))) for _ in range(n)]
    return dict(blocks=nbk, z=z, t={k: float(np.abs(t['m'] / t['se'])[z]) for k, t in T.items()}, max_t={k: float(np.abs(t['m'] / t['se']).max()) for k, t in T.items()}, D={k: t['m'].round(3).tolist() for k, t in T.items()}, SE={k: t['se'].round(3).tolist() for k, t in T.items()},
                numbers={k: [float(v)] + np.nanquantile([b[k] for b in B], [.025, .975]).round(4).tolist() for k, v in a.items()})

def noise_table(A, N, by_scale=(1, 3, 5, 9, 15), grid=None):
    """share of noise in the spread between bare pixels, after averaging over s x s pixels. A, N: (H, W) maps at one depth, grid: True where usable"""
    o = {}
    for s in by_scale:
        m = nd.uniform_filter(grid.astype(np.float32), s); k = m > .999; f = lambda a: nd.uniform_filter(np.where(grid, a, 0).astype(np.float32), s)[k]
        if k.sum() > 1000: o[str(s)] = float(f(N).var() / f(A).var())
    return o
