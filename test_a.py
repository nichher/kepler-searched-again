"""Self-test of A on made-up data: planted effect must be found, zero effect must not, alignment must recover a known shift."""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np, a_lib as L, a_run as R
from scipy import ndimage as nd
def make(eff, seed, H=1100, W=1100, nz=28):
    r = np.random.default_rng(seed); g = nd.gaussian_filter(r.normal(size=(H, W, nz)).astype(np.float32), (4, 4, 1.5)); g /= g.std(); V = 75 + 25 * g
    V += 15 * np.exp(-((np.arange(nz) - 13.5) / 4) ** 2)
    ink = np.zeros((H, W), bool); sup = np.zeros((H, W), bool); sup[200:900, 200:900] = True
    for y in range(280, 850, 250):
        for x in range(280, 850, 250): ink[y:y + 35, x:x + 130] = True; ink[y:y + 130, x + 50:x + 85] = True
    V[ink] += eff * 25 * np.exp(-((np.arange(nz) - 18) / 1.5) ** 2); V += r.normal(size=V.shape) * 5
    return np.clip(V, 1, 255).astype(np.uint8), ink, sup
if __name__ == '__main__':
    for eff in (0.5, 0.0):
        V, ink, sup = make(eff, 1 + int(eff * 10)); res = {}
        R.run_scan('coarse', V, 9.362, 9.362, ink, sup, res, 40, 6, 2); r = res['coarse']
        print(eff, r['raw']['max_abs_t'], r['raw']['z_peak'], r['raw']['null']['p'], {k: v['auc'] for k, v in r['auc'].items()})
        if eff: assert r['raw']['null']['p'] < .05 and abs(r['raw']['z_peak'] - 18) <= 1 and r['auc']['FULL']['auc'] > .6
        else: assert r['raw']['max_abs_t'] < 5 and abs(r['auc']['FULL']['auc'] - .5) < .1
    r = np.random.default_rng(3); a = nd.gaussian_filter(r.normal(size=(900, 900)), 2).astype(np.float32); A = np.array([[1.02, .003, 5.3], [-.002, .99, -6.1]])
    b = L.warp(a, A, (800, 800)); m = b != 0; B, n, rms, _ = L.align(b, m, a, np.ones_like(a, bool), 1.0, m); print('align', n, rms, np.abs(B - A).max()); g = np.array([400, 400, 1]); assert np.abs((B - A) @ g).max() < .3
    print('A self-test passed')
