"""node normals and the follow step (copied from peek.py and select_.py)"""
import numpy as np
from scipy import ndimage as nd
def node_normals(X, v, sigma=1.5):
    """unit normals on the node grid from valid neighbours, smoothed; zero where unknown"""
    from scipy import ndimage as nd
    def diff(ax):
        a = np.roll(X, -1, ax); b = np.roll(X, 1, ax); va = np.roll(v, -1, ax); vb = np.roll(v, 1, ax)
        e = np.zeros(v.shape, bool); idx = [slice(None)] * 2; idx[ax] = 0; e[tuple(idx)] = True; e2 = np.zeros(v.shape, bool); idx[ax] = -1; e2[tuple(idx)] = True
        va &= ~e2; vb &= ~e
        d = np.where((va & vb)[..., None], (a - b) / 2, np.where((va & v)[..., None], a - X, np.where((vb & v)[..., None], X - b, 0)))
        return d, v & (va | vb)
    du, mu = diff(0); dv, mv = diff(1); n = np.cross(du, dv); m = mu & mv; l = np.linalg.norm(n, axis=-1); m &= l > 1e-6
    n = np.where(m[..., None], n / np.maximum(l, 1e-9)[..., None], 0)
    w = np.maximum(nd.gaussian_filter(m.astype(float), sigma), 1e-6); n = np.stack([nd.gaussian_filter(n[..., k], sigma) for k in range(3)], -1) / w[..., None]
    l = np.linalg.norm(n, axis=-1); return np.where((l > .3)[..., None], n / np.maximum(l, 1e-9)[..., None], 0), m

def followed(M, X, v, seed, loose=True):
    """the traced patch moved onto the one predicted sheet that is reached from the seed (follow.py); nodes every 8 voxels. Good: on the prediction on at least 70 % of the surrounding 2 mm, no tear (depth step above 3 voxels per 4), next wrap clearly costlier (margin at least 8)"""
    import follow
    r = follow.refine(M, X, v, np.array(seed)[::-1], node_normals); ok = r['ok']; dd = r['d']; f = lambda a: nd.uniform_filter(np.where(ok, a, 0).astype(float), 51, mode='constant') / np.maximum(nd.uniform_filter(ok.astype(float), 51, mode='constant'), 1e-3)
    tear = np.zeros(ok.shape, bool); a = abs(np.diff(dd, axis=0)) > 3; tear[1:] |= a; tear[:-1] |= a; a = abs(np.diff(dd, axis=1)) > 3; tear[:, 1:] |= a; tear[:, :-1] |= a
    on = f(r['on'] <= 1); mg = f(np.minimum(r['m'], 40)); g = ok & ~tear & (on >= .7) & (mg >= 8); w = np.maximum(nd.gaussian_filter((ok & ~tear).astype(float), 1.5), 1e-3); ds = nd.gaussian_filter(np.where(ok & ~tear, dd, 0), 1.5) / w; Y = r['P'] + ds[..., None] * r['n']; Y = Y[::2, ::2]; V = ok[::2, ::2]; strict = g[::2, ::2]; G = (ok & ~tear)[::2, ::2] if loose else strict; G = G[:-1, :-1] & G[1:, :-1] & G[:-1, 1:] & G[1:, 1:]; G = nd.binary_opening(nd.binary_closing(G, np.ones((3, 3))) & V[:-1, :-1] & V[1:, 1:] & V[1:, :-1] & V[:-1, 1:], np.ones((9, 9)))
    return dict(S=strict[:-1, :-1], X=Y.astype('f4'), v=V, G=G, stat=(float(ok.mean()), float((r['on'] <= 1)[ok].mean()), float(tear[ok].mean()), float(np.median(r['m'][ok])), float(g.mean())))
