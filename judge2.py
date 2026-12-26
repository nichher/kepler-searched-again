"""judge2.py FITDIR SENSE OUT.json : corrected judge. The first one cut the winding numbers at scan angle 0; the fitter cuts them at angle 0 of its OWN bent space,
and nodes outside the fitted height were counted as wrong. Here a fitted node carries a running number W = winding + column/columns, which has no cut. On one sheet W minus the turns made along the human winding is constant.
wobble = how far the two angle scales differ (turns); above 0.35 the numbers are not trustworthy."""
import sys, json, numpy as np
from scipy.spatial import cKDTree
import prep
from judge import fit
def cloud(F):
    X, N, W = [], [], []
    for k, P in F.items():
        w = np.broadcast_to(k + np.arange(P.shape[1]) / max(P.shape[1] - 1, 1), P.shape[:2])[..., None]; Q = np.concatenate([P, w], -1).astype(np.float32)
        for ax in (0, 1): A = np.moveaxis(Q, ax, 0); B = np.empty((2 * len(A) - 1,) + A.shape[1:], A.dtype); B[::2] = A; B[1::2] = (A[1:] + A[:-1]) / 2; Q = np.moveaxis(B, 0, ax)
        n = np.cross(np.gradient(Q[..., :3], axis=0), np.gradient(Q[..., :3], axis=1)); L = np.linalg.norm(n, axis=-1, keepdims=True); n = n / np.where(L > 0, L, np.nan); g = np.isfinite(n).all(-1) & np.isfinite(Q).all(-1); X.append(Q[g][:, :3]); N.append(n[g]); W.append(Q[g][:, 3])
    return np.concatenate(X), np.concatenate(N), np.concatenate(W)
def turns(T, sense):
    ok = np.isfinite(T).all(-1); y, x = prep.at(np.where(ok, T[..., 2], 0)); th = np.arctan2(T[..., 1] - y, T[..., 0] - x); th = th if sense == 'CW' else np.pi - th; U = np.full(ok.shape, np.nan); r0 = int(ok.sum(1).argmax())
    for r in list(range(r0, len(th))) + list(range(r0 - 1, -1, -1)):
        j = np.nonzero(ok[r])[0]
        if len(j) < 5: continue
        u = np.unwrap(th[r, j]); ref = U[r - 1] if r > r0 else U[r + 1] if r < r0 else None
        if ref is not None and np.isfinite(ref[j]).any(): u = u - 2 * np.pi * np.round(np.nanmedian(u - ref[j]) / 2 / np.pi)
        U[r, j] = u
    return U / 2 / np.pi
def number(C, T, sense, zr):
    X, N, W, tree = C; U = turns(T, sense); ok = np.isfinite(U) & (T[..., 2] > zr[0]) & (T[..., 2] < zr[1]); D = np.full(U.shape, np.nan); O = np.full(U.shape, np.nan)
    d, i = tree.query(T[ok], distance_upper_bound=60); f = np.isfinite(d); q = np.minimum(i, len(X) - 1); D[ok] = np.where(f, W[q] - U[ok], np.nan); O[ok] = np.where(f, np.abs(np.einsum('ij,ij->i', T[ok] - X[q], N[q])), np.nan); return D, O, ok
def report(F, sense):
    X, N, W = cloud(F); C = (X, N, W, cKDTree(X)); zr = (np.percentile(X[:, 2], .1) + 40, np.percentile(X[:, 2], 99.9) - 40); R = dict(height_judged=[round(float(v)) for v in zr]); K = {}; G = {}; S = {w: number(C, prep.human(w), sense, zr) for w in ('w058', 'w060', 'w062')}
    a = np.concatenate([s[0][np.isfinite(s[0])] for s in S.values()]); c = float(np.angle(np.exp(2j * np.pi * a).mean()) / 2 / np.pi)   # common phase of the two angle scales
    for w, (D, O, ok) in S.items():
        f = np.isfinite(D); n = np.round(D - c); v, m = np.unique(n[f], return_counts=True)
        if not len(v): R[w] = dict(n=0); continue
        top = v[m.argmax()]; same = f & (n == top); h = f[:, 1:] & f[:, :-1]; T = prep.human(w); st = np.linalg.norm(np.diff(T, axis=1), axis=-1); K[w] = n; G[w] = T
        # the straightest possible reading of "one sheet": blocks of 5 mm of height, 60 % of the nodes keep the number
        zz = T[..., 2]; b = np.floor((zz - zr[0]) * prep.VOX / 2000); good = [bool(same[(b == s) & ok].mean() >= .6) for s in range(int(np.nanmax(b[ok])) + 1) if ((b == s) & ok).sum() > 20]; run = best = 0
        for g in good: run = run + 1 if g else 0; best = max(best, run)
        R[w] = dict(nodes=int(ok.sum()), same_number_pct=round(100 * float(same[ok].mean()), 1), same_and_within_6_pct=round(100 * float((same & (O <= 6))[ok].mean()), 1), numbers={str(int(x - top)): round(100 * float(y / m.sum()), 1) for x, y in zip(v, m) if y > .02 * m.sum()}, wobble_p90=round(float(np.percentile(np.abs(D[f] - c - n[f]), 90)), 2), changes_per_100mm=round(float((np.abs(n[:, 1:] - n[:, :-1])[h] > 0).sum() / (st[h].sum() * prep.VOX / 1e5)), 2), median_offset=round(float(np.nanmedian(O)), 1), one_sheet_mm=2 * best)
    for p, q in (('w058', 'w060'), ('w060', 'w062')):         # locally: are neighbouring human windings two numbers apart, as they must be?
        if p in K and q in K: g = np.isfinite(K[p]) ; h = np.isfinite(K[q]); d, i = cKDTree(G[q][h]).query(G[p][g], distance_upper_bound=90); e = np.isfinite(d); z = K[q][h][np.minimum(i, h.sum() - 1)][e] - K[p][g][e]; U1 = turns(G[p], sense)[g][e]; U2 = turns(G[q], sense)[h][np.minimum(i, h.sum() - 1)][e]; z = z + np.round(U2 - U1); R[p + '-' + q] = dict(two_apart_pct=round(100 * float((z == 2).mean()), 1), mean=round(float(z.mean()), 2))
    return R
if __name__ == '__main__': r = report(fit(sys.argv[1]), sys.argv[2]); json.dump(r, open(sys.argv[3], 'w'), indent=1); print(json.dumps(r))
