"""quality.py DATA UM OUT   for every seed in OUT/s{seed}_{program}.npz (made by run.py): area, area that passes the strict sheet test (follow.py), and how far each surface lies from the one of program 0"""
import json, sys, numpy as np, blosc2, geom
from functools import lru_cache
from pathlib import Path
from scipy.spatial import cKDTree
class Mask:
    def __init__(s, path): s.p = Path(path) / '0'; m = json.loads((s.p / '.zarray').read_text()); s.sh = np.array(m['shape']); s.c = m['chunks'][0]; s.get = lru_cache(400)(s._get)
    def _get(s, k):
        f = s.p / f'{k[0]}/{k[1]}/{k[2]}'
        return np.frombuffer(blosc2.decompress(f.read_bytes()), 'u1').reshape(s.c, s.c, s.c) > 0 if f.exists() and f.stat().st_size else None
    def at(s, q):
        sh = q.shape[:-1]; q = q.reshape(-1, 3); ok = ((q >= 0) & (q < s.sh)).all(1); out = np.zeros(len(q), bool); i = np.nonzero(ok)[0]; c = q[i] // s.c; key = c[:, 0] * 1000000 + c[:, 1] * 1000 + c[:, 2]; o = np.argsort(key, kind='stable'); key = key[o]; i = i[o]
        for a, b in zip(*(lambda e: (np.r_[0, e], np.r_[e, len(key)]))(np.nonzero(np.diff(key))[0] + 1)) if len(key) else ():
            k = int(key[a]); B = s.get((k // 1000000, k // 1000 % 1000, k % 1000)); j = i[a:b]
            if B is not None: r = q[j] % s.c; out[j] = B[r[:, 0], r[:, 1], r[:, 2]]
        return out.reshape(sh)
def fine(X, v, U=5):
    """the surface every 4 voxels, with normals"""
    import follow
    P, ok = follow.up(X, v); du, dv = np.gradient(P, axis=0), np.gradient(P, axis=1); n = np.cross(du, dv); l = np.linalg.norm(n, axis=-1); ok &= np.isfinite(l) & (l > 1e-6); return P[ok], (n[ok] / l[ok][:, None])
D, um, out = Path(sys.argv[1]), float(sys.argv[2]), Path(sys.argv[3]); M = Mask(D / 'v.zarr'); runs = json.load(open(out / 'runs.json')); V = runs['variants']; R = {}
for f in sorted(out.glob('s*_*.npz'), key=lambda f: [int(a) for a in f.stem[1:].split('_')]):
    i, k = map(int, f.stem[1:].split('_')); z = np.load(f); X = z['X'].transpose(1, 2, 0).astype(float); v = X[..., 0] > 0; Q = geom.followed(M, X, v, z['seed'][::-1]); r = dict(X=X, v=v, area=float((v[:-1, :-1] & v[1:, 1:]).sum() * (20 * um * 1e-4) ** 2), strict=float(Q['S'].sum() * (8 * um * 1e-4) ** 2), on=Q['stat'][1], tear=Q['stat'][2]); R[i, k] = r
    if k:
        P, n = fine(R[i, 0]['X'], R[i, 0]['v']); t = cKDTree(P); d, j = t.query(X[v], distance_upper_bound=40); ok = np.isfinite(d); e = np.full(len(d), 40.); e[ok] = abs(((X[v][ok] - P[j[ok]]) * n[j[ok]]).sum(1)); e[ok & (d > 6)] = d[ok & (d > 6)]; both = v & R[i, 0]['v'] if v.shape == R[i, 0]['v'].shape else None
        r.update(med=float(np.median(e)), p90=float(np.quantile(e, .9)), far=float((e > 5).mean()), near=float((e < .5).mean()), node=float(np.median(np.linalg.norm(X - R[i, 0]['X'], axis=-1)[both])) if both is not None else -1)
    print(i, V[k], {a: round(b, 4) for a, b in r.items() if a not in 'Xv'}, flush=True)
L = ['', '| program | seeds | area cm2 | strict area cm2 | strict, against first, by seed (min, median, max) | on the prediction | distance to first surface: median of medians, share under 0.5 voxel, share over 5 voxels |', '|---|---|---|---|---|---|---|']; ids = sorted({i for i, _ in R})
for k, n in enumerate(V):
    r = [R[i, k] for i in ids if (i, k) in R]; q = [R[i, k]['strict'] / max(R[i, 0]['strict'], 1e-6) for i in ids if (i, k) in R and R[i, 0]['strict'] > .2] or [0]
    L.append(f"| {n} | {len(r)} | {sum(a['area'] for a in r):.2f} | {sum(a['strict'] for a in r):.2f} | {min(q):.2f} {np.median(q):.2f} {max(q):.2f} | {np.mean([a['on'] for a in r]):.3f} | " + (f"{np.median([a['med'] for a in r]):.3f}, {np.mean([a['near'] for a in r]):.2f}, {np.mean([a['far'] for a in r]):.3f} |" if k else '- |'))
json.dump({f'{i}_{k}': {a: b for a, b in r.items() if a not in 'Xv'} for (i, k), r in R.items()}, open(out / 'quality.json', 'w')); open(out / 'table.md', 'a').write('\n'.join(L) + '\n'); print('\n'.join(L))
