"""follow one sheet from the seed inside a slab of the m7 prediction around a traced patch.  refine(M, X, v, seed) -> dict(X new nodes every 4 voxels, v, d depth, m margin)"""
import ctypes, os, numpy as np
from scipy import ndimage as nd
_d = os.path.dirname(os.path.abspath(__file__)); L = ctypes.CDLL(_d + '/libfollow.so'); R = 40; U = 5
def up(A, v):
    """bilinear, 5 times finer nodes"""
    H, W = v.shape; r = np.arange((H - 1) * U + 1) / U; c = np.arange((W - 1) * U + 1) / U; i = np.minimum(r.astype(int), H - 2); j = np.minimum(c.astype(int), W - 2); a = (r - i)[:, None, None]; b = (c - j)[None, :, None]; I, J = i[:, None], j[None]
    return A[I, J] * (1 - a) * (1 - b) + A[I + 1, J] * a * (1 - b) + A[I, J + 1] * (1 - a) * b + A[I + 1, J + 1] * a * b, v[I, J] & v[I + 1, J] & v[I, J + 1] & v[I + 1, J + 1]
def refine(M, X, v, seed, node_normals, off=12, slope=2, base=1):
    N, mk = node_normals(np.where(v[..., None], X, 0), v, 2.5); P, ok = up(X.astype(float), v); n, o2 = up(N, mk & (np.linalg.norm(N, axis=-1) > 0)); ok &= o2; n /= np.maximum(np.linalg.norm(n, axis=-1), 1e-9)[..., None]; h, w = ok.shape; K = 2 * R + 1; S = np.zeros((h, w, K), bool); ks = np.arange(-R, R + 1)
    for a in range(0, h, 40):
        o = ok[a:a + 40]; q = (P[a:a + 40][o][:, None] + ks[None, :, None] * n[a:a + 40][o][:, None])[..., ::-1]; S[a:a + 40][o] = M.at(np.rint(q).astype(np.int64))
    # cost of a voxel: 0 on the predicted sheet, rising to `off` at 3 voxels from it (distance along the normal)
    D = np.where(S, 0, 4).astype(np.int8)
    for t in (1, 2, 3): D[..., t:] = np.minimum(D[..., t:], np.where(S[..., :-t], t, 4)); D[..., :-t] = np.minimum(D[..., :-t], np.where(S[..., t:], t, 4))
    C = (base + np.minimum(D, 3) * off // 3).astype(np.uint8); e = np.where(ok, ((P - np.asarray(seed, float)) ** 2).sum(-1), 1e18); si, sj = np.unravel_index(e.argmin(), e.shape); ds = float(((np.asarray(seed) - P[si, sj]) * n[si, sj]).sum()); sk = int(np.clip(round(ds) + R, 0, K - 1))
    z = np.flatnonzero(S[si, sj]); sk = int(z[abs(z - sk).argmin()]) if len(z) else sk; T = np.empty((h, w, K), np.int32); C2 = np.ascontiguousarray(C); assert L.follow(C2.ctypes.data_as(ctypes.c_void_p), np.ascontiguousarray(ok.astype(np.uint8)).ctypes.data_as(ctypes.c_void_p), h, w, K, int(si), int(sj), sk, slope, T.ctypes.data_as(ctypes.c_void_p)) == 0
    k = T.argmin(-1); t0 = T.min(-1); far = abs(np.arange(K)[None, None] - k[..., None]) >= 7; t1 = np.where(far, T, 0x3fffffff).min(-1); m = np.where(ok & (t0 < 0x3fffffff), t1 - t0, 0); edge = (k <= 1) | (k >= K - 2)
    # local mean over plateau: centre of the predicted sheet at the chosen depth
    k2 = nd.median_filter(k, 5); return dict(P=P, n=n, ok=ok & ~edge & (t0 < 0x3fffffff), d=(k2 - R).astype(np.float32), draw=k - R, m=m.astype(np.int32), t=t0, on=np.take_along_axis(D, k[..., None], -1)[..., 0], seed=(int(si), int(sj), sk - R))
