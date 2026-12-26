"""Self-test of D and E on made-up sheets. The ink map is smeared through depth as the real one is. 'blur' (shared text lines, no transfer) must not be called a copy or a dent;
'transfer' (dent, copy, off-face strokes, a hole in the face map) must be found. Runs the driver's own table and verdict code for few and for enough blocks."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
import sys, time, json, tempfile, shutil, warnings
T = tempfile.mkdtemp(dir='/dev/shm' if os.path.isdir('/dev/shm') else None); os.environ.update(CT_WORK=T + '/w', CT_OUT=T + '/o', NOPRIOR='1'); warnings.simplefilter('ignore')
import numpy as np
from scipy import ndimage as nd
import de_lib as L, de_run as R

def make(seed, dent=0., copy=0., orphan=False, H=448, W=448, Z=192, per=55, th=29):
    """sheets about 132 um apart, 70 um thick, normal along x; height = axis 0; strokes sit on common lines on all sheets. Fine grid 2.4 um."""
    r = np.random.default_rng(seed); sm = lambda s, a: (lambda x: x / x.std() * a)(nd.gaussian_filter(r.standard_normal((H, W), np.float32), s, mode='wrap')); sl = 17; ct = np.full((Z, H, W), 25, np.float32); sur = np.zeros((Z, H, W), np.uint8); own = np.zeros((Z // 2, H // 2, W // 2), np.float32); z = np.arange(Z, dtype=np.float32)[:, None, None]; prev = None; w0 = sm(40, 4); y0 = int(r.integers(20, 120))
    zc = (np.arange(Z // 2, dtype=np.float32) + .5)[:, None, None] * 2
    for i, base in enumerate(range(-10, Z + 40, per)):
        m = np.zeros((H, W), bool)
        for x0 in range(int(r.integers(0, 90)), W, 210): m[y0:y0 + 40, x0:x0 + 100] = True; m[y0:y0 + 150, x0 + 30:x0 + 66] = True
        lo = base + w0 + sm(45, 9); hi = lo + th; lo2 = lo - (dent / 2.4) * prev if prev is not None else lo; ct[(z >= lo2) & (z < hi)] = 105; sur[(z >= hi - sl) & (z < hi)] = 255; h2, m2 = hi[::2, ::2][None], m[::2, ::2][None]; u = (zc - h2) * 2.4; np.maximum(own, 255 * m2 * (.85 * np.exp(-.5 * (u / 24) ** 2) + .15 * np.exp(-np.abs(u) / 60)), out=own)
        if copy and prev is not None: u = (zc - lo[::2, ::2][None]) * 2.4; np.maximum(own, 255 * copy * prev[::2, ::2][None] * np.exp(-.5 * (u / 14) ** 2), out=own)
        if orphan and i == 1: u = (zc - lo[::2, ::2][None]) * 2.4; np.maximum(own, 255. * ((u > -14) & (u < 0)) * np.roll(m, 105, 1)[::2, ::2][None], out=own)
        prev = m
    ct = nd.gaussian_filter(ct, 1.2, output=np.float32); ct += nd.gaussian_filter(r.standard_normal(ct.shape, np.float32), 3, output=np.float32) * 120; ct += r.standard_normal(ct.shape, np.float32) * 5
    if orphan: sur[:, 100:260, 150:310] = 0
    f = lambda a: np.ascontiguousarray(a.transpose(1, 2, 0)); return f(np.clip(ct, 1, 255).astype(np.uint8)), f(sur), f(np.clip(own, 0, 255).astype(np.uint8))

if __name__ == '__main__':
    bad = 0; one = L.block; n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    for name, kw in (('blur', {}), ('transfer', dict(dent=6., copy=.6))):
        shutil.rmtree(T); os.makedirs(T + '/w'); os.makedirs(T + '/o'); json.dump([[0, 0, 0]] * n, open(T + '/w/blocks.json', 'w')); L.block = lambda *a, **k: one(*a, **dict(k, nnull=99, keep=4, cell_um=360)); t = time.time()
        for i in range(n):
            v = make(100 + i + 50 * len(kw), **kw)
            class Fake:
                def __init__(s, p, l): s.a = v[0] if p == R.CT else v[1] if p == R.SUR else v[2]
                def read(s, lo, hi, workers=1): return s.a
            R.Box = Fake; R.log = lambda *a: None; R.one((i, [0, 0, 0])); R.final()   # the table is made after every block, as in the real run (this step crashed once)
            f = json.load(open(f'{T}/o/DE_B{i + 1:02d}.json')); assert 'failed' not in f, f
        d = json.load(open(T + '/o/DE_summary.json')); e = d['E']; c = e['copy']; print(name, '%.0f s' % (time.time() - t), 'points', f['points'], 'ink', f['n_ink'], 'bare', f['n_bare'], 'gap bins', f['gap_bins'], 'skipped', d['skipped']); print('  D', d['D']['verdict'], 'off face', round(d['D']['off_face'], 4), 'hole', round(d['D']['hole'], 4), 'length/width', round(d['D']['length_width'], 2))
        g = lambda v: v if v is None else round(v, 4)
        for a, b in c['shares'].items(): print('  ', a, {q: g(v) for q, v in b.items()})
        print('   gaps', {a: {q: g(v) for q, v in b.items()} for a, b in c['by_gap_um'].items()}); print('   maps', e['maps']); print('  ', e['verdict'], c['tests'], 'T', e['dent'], 'first rows', {q: g(e['table']['T'][q]) for q in ('p', 'p_along', 'p_height')})
        ok = (c['verdict'].startswith(('BLUR', 'NOT DECIDED', 'LINES')) and not e['dent']['verdict'].startswith('DENT') and d['D']['off_face'] < .02) if name == 'blur' else (c['verdict'] == 'TRANSFER' and e['dent']['verdict'] == 'DENT' and abs(e['dent']['T'] - 6) < 2)
        print('  ', 'as planted' if ok else 'WRONG'); bad += not ok
    x = one(*make(7, orphan=True, per=90, th=50), seed=1, nnull=1, keep=6, cell_um=330, log=lambda *a: None)[0]['D']; print('off-face strokes and a hole planted:', {k: round(x[k], 4) for k in ('off_face', 'hole', 'length_width')}); bad += not (x['off_face'] > .05 and x['hole'] > 0 and x['length_width'] >= 3)
    shutil.rmtree(T); print('D/E self-test', 'FAILED' if bad else 'passed'); sys.exit(bool(bad))
