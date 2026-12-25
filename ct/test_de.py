"""Self-test of D and E on made-up sheets: planted dent, copy and off-face strokes must be found; without them nothing may appear."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
import sys, time
import numpy as np
from scipy import ndimage as nd
import de_lib as L

def make(seed, dent=0., copy=0., orphan=False, H=512, W=512, Z=232):
    """sheets 206 um apart, 91 um thick, normal along +z; the upper 43 um of each is 'written face'; strokes 14 um high on it. Fine grid 2.4 um."""
    r = np.random.default_rng(seed); g = lambda *a: (nd.gaussian_filter(r.normal(size=a), 30) * 60).astype(np.float32); per, th, sl = 86, 38, 18; ct = np.full((Z, H, W), 25, np.float32); sur = np.zeros((Z, H, W), np.uint8); inkf = np.zeros((Z // 2, H // 2, W // 2), np.float32)
    wav = g(H, W) * 1.5; z = np.arange(Z)[:, None, None]; prev = None
    def strokes():
        m = np.zeros((H, W), bool)
        for y0 in range(40, H, 300):
            for x0 in range(r.integers(0, 200), W, 440): m[y0:y0 + 40, x0:x0 + 170] = True; m[y0:y0 + 170, x0 + 60:x0 + 100] = True
        return m
    for i, base in enumerate(range(-20, Z + 40, per)):
        lo = base + wav + g(H, W); m = strokes(); lo2 = lo + (dent / 2.4 * prev.astype(np.float32) if prev is not None else 0); hi = lo + th; body = (z >= lo2) & (z < hi); ct[body] = 110; sur[(z >= hi - sl) & (z < hi)] = 255; k = (z >= hi - 2) & (z < hi + 4) & m; inkf = np.maximum(inkf, k.reshape(Z // 2, 2, H // 2, 2, W // 2, 2).mean((1, 3, 5)) * 400)
        if copy and prev is not None: k = (z >= lo2 - 2) & (z < lo2 + 6) & prev; inkf = np.maximum(inkf, k.reshape(Z // 2, 2, H // 2, 2, W // 2, 2).mean((1, 3, 5)) * 255 * copy)
        if orphan and i == 1: k = (z >= lo - 6) & (z < lo) & np.roll(m, 130, 1); inkf = np.maximum(inkf, k.reshape(Z // 2, 2, H // 2, 2, W // 2, 2).mean((1, 3, 5)) * 400)
        prev = m
    ct = nd.gaussian_filter(ct, 1.2) + nd.gaussian_filter(r.standard_normal(ct.shape, np.float32), 3) * 150 + r.standard_normal(ct.shape, np.float32) * 5
    if orphan: sur[:, 300:380, 300:380] = 0        # a hole in the face map: ink there must be called 'hole', not 'off the face'
    return np.clip(ct, 1, 255).astype(np.uint8), sur, np.clip(inkf, 0, 255).astype(np.uint8)

if __name__ == '__main__':
    bad = 0; import warnings; warnings.simplefilter('ignore')
    for name, kw in (('nothing', {}), ('planted', dict(dent=6., copy=.3, orphan=True))):
        t = time.time(); r, q = L.block(*make(3, **kw), seed=1, nnull=20, keep=6, cell_um=500, log=lambda *a: None); e = r['E']; D, E, K = L.pooled(q['S'], q['N'], 20); i = L.NAMES.index; nT = [L.pooled(a, b, 20)[0] for a, b in zip(q['nS'], q['nN'])]; z = lambda c: (D[i(c)] - 0) / E[i(c)]; sd = np.nanstd([n[i('T')] for n in nT])
        print(name, '%.0f s' % (time.time() - t), 'orient', round(r['step_outer'], 1), round(r['step_inner'], 1), 'points', r['points'], 'pieces', r['pieces'], 'ink', r['n_ink'], 'bare', r['n_bare'], 'median', L.SHOW(list(r['median'].values()), 1)); print('  D', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r['D'].items()}, 'shift', [round(s['off_face'], 3) for s in r['D_shift'] if s]); print('  E', {c: (round(D[i(c)], 3), round(E[i(c)], 3), int(K[i(c)])) for c in L.NAMES}, 'null sd T', round(float(sd), 3))
        if name == 'nothing': bad += abs(D[i('T')]) > 1.5 or r['D']['off_face'] > .01 or D[i('ink_next')] > .02 * D[i('ink_own')]
        else: bad += not (-9 < D[i('T')] < -3) or D[i('ink_next')] < .05 * D[i('ink_own')] or r['D']['off_face'] < .05 or r['D']['length_width'] < 2 or r['D']['hole'] <= 0
    print('D/E self-test', 'FAILED' if bad else 'passed'); sys.exit(bool(bad))
