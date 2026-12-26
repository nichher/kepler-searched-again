"""Does a surface stay on one papyrus sheet? Two judges look along lines drawn on the surface.
Judge CT: the scan itself, straightened along the line; free-standing papyrus sheets are followed from node to node.
Judge HX: HerculeX sheet pieces crossing the surface normal; the piece under the surface is followed.
All lengths inside are in voxels; a node is one step of STEP voxels along a line. Rules: RULES_SHEET.md."""
import numpy as np, numba as nb
from scipy.ndimage import gaussian_filter1d, uniform_filter1d
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
STEP = 8.0; K = 44                  # node spacing; profile half length
SMIN, SMAX = 5.0, 60.0              # accepted distances between neighbouring sheets
JUMP = 0.6                          # of the local sheet spacing: the surface has left its sheet

# ---------- geometry
def normals(P, ok):
    Q = np.where(ok[..., None], P, np.nan).astype(np.float64)
    n = np.cross(np.gradient(Q, axis=0), np.gradient(Q, axis=1)); L = np.linalg.norm(n, axis=-1, keepdims=True)
    return n / np.where(L > 0, L, np.nan)
def lines_of(P, n, g, brk=110.0, c0=0):
    """one line of grid nodes -> pieces resampled every STEP voxels; list of (xyz, normal, running grid index)"""
    out = []; idx = np.nonzero(g)[0]
    if len(idx) < 3: return out
    p, m = P[idx].astype(np.float64), n[idx]; d = np.linalg.norm(np.diff(p, axis=0), axis=1)
    for s in np.split(np.arange(len(idx)), np.nonzero(d > brk)[0] + 1):
        if len(s) < 3: continue
        q, v, ci = p[s], m[s], idx[s] + float(c0); dd = np.linalg.norm(np.diff(q, axis=0), axis=1); keep = np.r_[True, dd > 0.5]; q, v, ci = q[keep], v[keep], ci[keep]
        a = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]
        if a[-1] < 40 * STEP: continue
        t = np.arange(0, a[-1], STEP); x = np.stack([np.interp(t, a, q[:, i]) for i in range(3)], 1); w = np.stack([np.interp(t, a, v[:, i]) for i in range(3)], 1)
        w /= np.maximum(np.linalg.norm(w, axis=1, keepdims=True), 1e-9); out.append((x.astype(np.float32), w.astype(np.float32), np.interp(t, a, ci).astype(np.float32)))
    return out
def make_lines(meshes, vox_mm, row_mm=0.6, col_mm=2.0, join=True):
    """meshes: list of grids (rows = scroll height, columns = along the winding), consecutive windings.
    H lines run along the winding, joined from one winding to the next where the ends meet; V lines run along the height."""
    G = []
    for P in meshes:
        ok = np.isfinite(P).all(-1) & (P[..., 2] > 0); n = normals(P, ok); g = ok & np.isfinite(n).all(-1); G.append((P, n, g))
    H, V = [], []
    med = lambda A, ax: float(np.nanmedian(np.linalg.norm(np.diff(np.where(A[2][..., None], A[0], np.nan), axis=ax), axis=-1)))
    w0 = np.r_[0, np.cumsum([a[0].shape[1] for a in G])]
    dr = max(1, int(round(row_mm / vox_mm / med(G[0], 0)))); same = len({p[0].shape[0] for p in G}) == 1
    if join and same:
        for r in range(dr // 2, G[0][0].shape[0], dr):
            P = np.concatenate([a[0][r] for a in G]); n = np.concatenate([a[1][r] for a in G]); g = np.concatenate([a[2][r] for a in G]); H += [(r, 0) + l for l in lines_of(P, n, g)]
    else:
        for w, (P, n, g) in enumerate(G):
            dr = max(1, int(round(row_mm / vox_mm / med(G[w], 0)))); H += [(r, w) + l for r in range(dr // 2, P.shape[0], dr) for l in lines_of(P[r], n[r], g[r], c0=w0[w])]
    for w, (P, n, g) in enumerate(G):
        dc = max(1, int(round(col_mm / vox_mm / med(G[w], 1)))); V += [(c + int(w0[w]), w) + l for c in range(dc // 2, P.shape[1], dc) for l in lines_of(P[:, c], n[:, c], g[:, c])]
    return H, V
def pack(L):
    X = np.concatenate([l[2] for l in L]); N = np.concatenate([l[3] for l in L]); off = np.r_[0, np.cumsum([len(l[2]) for l in L])]; return X, N, off, np.concatenate([l[4] for l in L])

# ---------- judge CT
@nb.njit(parallel=True, cache=False)
def sample_layer(X, N, I, slot, C, cz):
    """nearest voxel; fills only samples whose slice lies in chunk layer cz"""
    ny, nx = slot.shape
    for i in nb.prange(len(X)):
        z0 = X[i, 2]; a = z0 - abs(N[i, 2]) * K; b = z0 + abs(N[i, 2]) * K
        if b < cz * 128 - 1 or a > cz * 128 + 129: continue
        for k in range(-K, K + 1):
            z = int(np.floor(z0 + k * N[i, 2] + .5))
            if z >> 7 != cz: continue
            y = int(np.floor(X[i, 1] + k * N[i, 1] + .5)); x = int(np.floor(X[i, 0] + k * N[i, 0] + .5))
            if y < 0 or x < 0 or (y >> 7) >= ny or (x >> 7) >= nx: continue
            s = slot[y >> 7, x >> 7]
            if s >= 0: I[i, k + K] = C[s, z & 127, y & 127, x & 127]
def needed(X, N, cz):
    """chunks (y, x) of layer cz touched by the profiles"""
    s = np.zeros((1, 2), np.int64); out = set()
    m = (X[:, 2] > cz * 128 - K - 1) & (X[:, 2] < cz * 128 + 128 + K + 1); X, N = X[m], N[m]
    for k in range(-K, K + 1, 11):
        q = np.floor(X + k * N + .5).astype(np.int64); g = (q[:, 2] >> 7) == cz; out |= set(map(tuple, np.unique(q[g][:, 1::-1] >> 7, axis=0)))
    return {(y, x) for y, x in out if y >= 0 and x >= 0}
@nb.njit(parallel=True)
def _bands(A, thr, air, lo, hi, out, cnt):
    """papyrus runs of one profile: centre of every run with both edges inside the profile and a thickness of lo..hi voxels"""
    for i in nb.prange(len(A)):
        p = A[i]; n = 0; s = -1.0
        for k in range(1, len(p)):
            if p[k - 1] <= thr[i] < p[k]: s = k - 1 + (thr[i] - p[k - 1]) / (p[k] - p[k - 1])
            elif p[k] <= thr[i] < p[k - 1] and s >= 0:
                e = k - 1 + (p[k - 1] - thr[i]) / (p[k - 1] - p[k])
                m1 = p[max(0, int(s) - 3):int(s) + 1].min(); m2 = p[k:k + 4].min(); lim = (thr[i] + air) / 2
                if lo <= e - s <= hi and n < out.shape[1] and m1 < lim and m2 < lim: out[i, n, 0] = (s + e) / 2 - K; out[i, n, 1] = e - s; n += 1
                s = -1.0
        cnt[i] = n
def otsu(v):
    """threshold between air and papyrus, and the mean grey value of air"""
    h = np.bincount(np.clip(v, 0, 255).astype(np.uint8).ravel(), minlength=256).astype(float); h[0] = 0; w = np.cumsum(h); m = np.cumsum(h * np.arange(256)); t = w[-1]
    if t == 0: return 0.0, 0.0
    q = (m[-1] * w / t - m) ** 2 / np.maximum(w * (t - w), 1e-9); k = int(q.argmax()); return float(k), float((h[:k + 1] * np.arange(k + 1)).sum() / max(h[:k + 1].sum(), 1))
def bands(I, off, thr, air, lo=2.5, hi=None):
    """(node, piece, offset) of single papyrus sheets that stand free (air on both sides). Pressed sheets give thick runs, which are left out: there the scan judge stays silent.
    hi: thickest run still taken for ONE sheet = 1.6 times the median run; runs link from node to node when their centres differ by at most 3 voxels"""
    A = np.empty(I.shape, np.float32)
    for a, b in zip(off, off[1:]): A[a:b] = uniform_filter1d(gaussian_filter1d(I[a:b].astype(np.float32), .8, axis=1, mode='nearest'), 3, axis=0, mode='nearest')
    out = np.zeros((len(A), 10, 2), np.float32); cnt = np.zeros(len(A), np.int64); _bands(A, np.full(len(A), thr, np.float32), air, lo, 30.0, out, cnt); m = np.arange(10)[None] < cnt[:, None]; med = float(np.median(out[..., 1][m])) if m.any() else np.nan
    if hi is None: hi = 1.6 * med
    m &= out[..., 1] <= hi; node, k = np.nonzero(m); d = out[node, k, 0]; idx = np.full(m.shape, -1); idx[node, k] = np.arange(len(node)); first = np.zeros(len(A), bool); first[off[:-1]] = True; E = []
    for g in (1, 2):                                      # one missing node is allowed
        for x in range(10):
            for y in range(10):
                p, q = idx[:-g, x], idx[g:, y]; o = (p >= 0) & (q >= 0) & ~first[g:] & (True if g == 1 else ~first[1:-1]); p, q = p[o], q[o]; o = np.abs(d[p] - d[q]) <= 3; E.append(np.c_[p[o], q[o]])
    E = np.concatenate(E); lab = connected_components(coo_matrix((np.ones(len(E), np.int8), (E[:, 0], E[:, 1])), shape=(len(node),) * 2), directed=False)[1]; return node, lab, d, med, hi

# ---------- judge HX
class Cloud:
    """HerculeX points of the band, sorted into bins of 32 voxels"""
    def __init__(s, X, r, c, B=32):
        s.B = B; s.lo = np.floor(X.min(0) / B).astype(np.int64) - 2; s.dim = np.floor(X.max(0) / B).astype(np.int64) + 3 - s.lo
        k = s.key(np.floor(X / B).astype(np.int64)); o = np.argsort(k, kind='stable'); s.X, s.r, s.c = X[o], r[o], c[o]; s.st = np.zeros(int(np.prod(s.dim)) + 1, np.int64); np.add.at(s.st, k + 1, 1); s.st = np.cumsum(s.st)
    def key(s, q): q = np.clip(q - s.lo, 0, s.dim - 1); return (q[:, 0] * s.dim[1] + q[:, 1]) * s.dim[2] + q[:, 2]
    def near(s, X, N):
        k = np.unique(np.concatenate([s.key(np.floor((X + a * N + e) / s.B).astype(np.int64)) for a in (-36, -12, 12, 36) for e in ((-6, -6, -6), (6, 6, 6), (0, 0, 0))])); a, b = s.st[k], s.st[k + 1]; n = b - a
        return np.repeat(a - np.r_[0, np.cumsum(n)[:-1]], n) + np.arange(n.sum()) if n.sum() else np.zeros(0, np.int64)
def crossings(X, N, cl, S0, W=10**6):
    """(node, piece, offset) of HerculeX pieces that cross the normals of these nodes within 40 voxels"""
    k = cl.near(X, N)
    if not len(k): return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float32)
    dd, j = cKDTree(X).query(cl.X[k], distance_upper_bound=42); g = np.isfinite(dd); k, j = k[g], j[g]; v = cl.X[k] - X[j]; d = np.einsum('ij,ij->i', v, N[j]); l2 = (v ** 2).sum(1) - d * d; g = (l2 <= 81) & (np.abs(d) <= 40); k, j, d = k[g], j[g], d[g]
    if not len(k): return j, k, d.astype(np.float32)
    key = cl.r[k].astype(np.int64) * W + cl.c[k]; o = np.argsort(key); ks = key[o]; E = []
    for st in (1, W):
        w = np.searchsorted(ks, ks + st); g = w < len(ks); g[g] = ks[w[g]] == ks[g] + st; a, b = o[g], o[w[g]]; q = (np.linalg.norm(cl.X[k[a]] - cl.X[k[b]], axis=1) <= 16) & (np.abs(d[a] - d[b]) <= .25 * S0); E.append(np.c_[a[q], b[q]])
    E = np.concatenate(E); lab = connected_components(coo_matrix((np.ones(len(E), np.int8), (E[:, 0], E[:, 1])), shape=(len(k),) * 2), directed=False)[1]
    u, inv = np.unique(j.astype(np.int64) * (lab.max() + 1) + lab, return_inverse=True); m = np.bincount(inv, d) / np.bincount(inv); return u // (lab.max() + 1), u % (lab.max() + 1), m.astype(np.float32)
def spacing_hx(node, d, n, block=64):
    o = np.lexsort((d, node)); a, b = node[o], d[o]; y = np.diff(b); g = (np.diff(a) == 0) & (y >= SMIN) & (y <= SMAX); a, y = a[:-1][g], y[g]; m = float(np.median(y)) if len(y) else np.nan; S = np.full(n, m, np.float32)
    for i in range(0, n, block):
        p, q = np.searchsorted(a, [i - block, i + 2 * block]); 
        if q - p >= 20: S[i:i + block] = np.median(y[p:q])
    return S, m
@nb.njit
def _follow(st, lab, d, S, n, pos, ev, back, wait):
    """follow the piece under the surface; hand over to another piece only at the same offset and within `wait` nodes; otherwise start again on the nearest piece (a break)"""
    F = -1; cur = 0.0; miss = 0; seg = 0; hist = np.zeros(n, np.float32); hl = np.full(n, -1)
    for t in range(n):
        ev[t] = 0; a, b = st[t], st[t + 1]
        if F >= 0:
            f = -1
            for i in range(a, b):
                if lab[i] == F: f = i
            if f >= 0 and t >= back and hl[t - back] == F and abs(d[f] - hist[t - back]) > .5 * S[t]:
                mv = d[f] - hist[t - back]; sm = 0.0; ns = 0          # did the other pieces move too?
                for i in range(a, b):
                    if lab[i] == F: continue
                    for k in range(st[t - back], st[t - back + 1]):
                        if lab[k] == lab[i]: sm += (d[i] - d[k]) / mv; ns += 1
                if ns > 0 and sm / ns < .3: cur = hist[t - back]; f = -1; F = 1 << 40   # only this piece moved: HerculeX jumped, not the surface
            if f < 0:
                e = .3 * S[t]
                for i in range(a, b):
                    if abs(d[i] - cur) <= e: e = abs(d[i] - cur); f = i
            if f >= 0: F = lab[f]; cur = d[f]; miss = 0; ev[t] = seg
            else:
                miss += 1
                if miss > wait: F = -1
        if F < 0 and b > a:
            e = .5 * S[t]; f = -1                              # only a sheet the surface really lies on (nearer than half a spacing)
            for i in range(a, b):
                if abs(d[i]) <= e: e = abs(d[i]); f = i
            if f >= 0: F = lab[f]; cur = d[f]; seg += 1; miss = 0; ev[t] = seg
        pos[t] = cur; hist[t] = cur; hl[t] = F if ev[t] > 0 else -1
def follow_all(node, lab, d, S, off, back, wait):
    n = off[-1]; st = np.searchsorted(node, np.arange(n + 1)); pos = np.zeros(n, np.float32); ev = np.zeros(n, np.int32)
    for a, b in zip(off, off[1:]): _follow(st[a:b + 1], lab, d, S[a:b], b - a, pos[a:b], ev[a:b], back, wait)
    return pos, ev

def drop_short(ev, off, n):
    """tracks shorter than n nodes are left out"""
    ev = ev.copy()
    for a, b in zip(off, off[1:]):
        e = ev[a:b]; c = np.bincount(e); c[0] = n; e[c[e] < n] = 0
    return ev
# ---------- verdicts
@nb.njit
def events(pos, ev, S, off, hold, ref_n, gap):
    """1 where the surface has left the sheet it was on: more than JUMP*S away for `hold` nodes. When the followed piece ends and another begins within `gap` nodes,
    the offset is carried over as a phase: the surface is taken to have moved by less than half a spacing in between. After a longer silence the count starts anew"""
    out = np.zeros(len(pos), np.uint8)
    for l in range(len(off) - 1):
        seg = 0; ref = 0.0; n = 0; run = 0; last = -10 ** 9; pl = 0.0
        for t in range(off[l], off[l + 1]):
            if ev[t] == 0: continue
            if ev[t] != seg:
                seg = ev[t]
                if t - last > gap: ref = pos[t]; n = 0; run = 0
                else: d = pos[t] - pl; d -= np.round(d / S[t]) * S[t]; ref = pos[t] - d - (pl - ref)
            last = t; pl = pos[t]
            if n < ref_n: ref = (ref * n + pos[t]) / (n + 1); n += 1; continue
            if abs(pos[t] - ref) > JUMP * S[t]: run += 1
            else: run = 0
            if run >= hold: out[t - hold + 1] = 1; ref = pos[t]; run = 0
    return out
def longest_gap(e):
    z = np.r_[0, np.cumsum(e)]; _, c = np.unique(z[1:][~e], return_counts=True) if (~e).any() else (0, np.array([0])); return int(c.max())
def stretches(off, E, J, n, gap):
    """cut every line into pieces of n nodes. 0 clean, 1 switched, 2 not enough evidence. E: evidence, J: events (all judges together)"""
    R = []
    for l, (a, b) in enumerate(zip(off, off[1:])):
        m = (b - a) // n; s = a + ((b - a) - m * n) // 2
        for i in range(m):
            q = slice(s + i * n, s + (i + 1) * n); e = E[q]; R.append((l, s + i * n, 1 if J[q].any() else 0 if e.mean() >= .8 and longest_gap(e) <= gap else 2))
    return np.array(R, np.int64).reshape(-1, 3)
def share(R): n = len(R); return dict(n=n, clean=round(100 * float((R[:, 2] == 0).mean()), 1), switched=round(100 * float((R[:, 2] == 1).mean()), 1), unknown=round(100 * float((R[:, 2] == 2).mean()), 1)) if n else dict(n=0)
