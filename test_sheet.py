"""Self-test on an invented scroll piece (no download): flat pack of wavy sheets with free and pressed places. Under 1 GB, about 1 minute."""
import sys, json, resource, tempfile, numpy as np, job
from sheet_lib import *
rng = np.random.default_rng(5); S0 = 14.0; VX = 9.362e-3; NX = 24500; Z0 = 1000; HZ = 1500
wave = lambda x, z: 6 * np.sin(x / 700) + 3 * np.sin(x / 190 + z / 400)
def height(k, x, z): return 400 + S0 * k + wave(x, z) + .8 * np.sin(x / 90 + 1.7 * k)
pressed = lambda x: (np.sin(x / 1300) > .75)              # here the scan shows one thick mass
def ct(X):
    x, y, z = X.T; k = np.round((y - 400 - wave(x, z)) / S0); d = np.abs(y - height(k, x, z)); v = np.where((d < 3.2) | pressed(x), 120.0, 30.0); return np.clip(v + rng.normal(0, 8, len(v)), 1, 255).astype(np.uint8)
def fake_profiles(name, X, N, only=None):
    I = np.empty((len(X), 2 * K + 1), np.uint8)
    for k in range(-K, K + 1): I[:, k + K] = ct(X + k * N)
    return I
def surface(slide):
    x = np.arange(0, NX, 25.0); z = np.arange(Z0, Z0 + HZ, 25.0); xx, zz = np.meshgrid(x, z); return np.stack([xx, height(0, xx, zz) + slide(xx), zz], -1).astype(np.float32)
def cloud(jumps=False, holes=.05, broken=False):
    X, r, c = [], [], []
    for k in range(-4, 5):
        x = np.arange(0, NX, 8.0); z = np.arange(Z0 - 20, Z0 + HZ + 20, 8.0); xx, zz = np.meshgrid(x, z); kk = k + (np.floor(xx / 3000 + .37 * k) % 5 == 0) * 1.0 * np.clip((xx / 3000 + .37 * k) % 1 * 60, 0, 1) if jumps else k
        y = height(kk, xx, zz) + rng.normal(0, .5, xx.shape); g = (rng.random(xx.shape) > holes) & (np.floor(xx / 2600 + .21 * k) != np.floor((xx + 40) / 2600 + .21 * k) - 1); g &= ~(broken & (np.sin(xx / 47 + 2.1 * k + 3 * np.sin(xx / 610)) > .35)); i, j = np.nonzero(g); X.append(np.stack([xx[g], y[g], zz[g]], 1)); r.append(i + 1000 * (k + 4)); c.append(j)
    return Cloud(np.concatenate(X).astype(np.float32), np.concatenate(r).astype(np.int32), np.concatenate(c).astype(np.int32))
import io, tifffile
def reader_test():
    H, W = 700, 900; zz = np.repeat((20000 - 8.0 * np.arange(H))[:, None], W, 1).astype('f4'); F = {}; x = np.tile(np.arange(W) + 1.0, (H, 1)).astype('f4'); zz[:, ::7] = -1
    for k, v in dict(x=x, y=2 * x, z=zz).items(): b = io.BytesIO(); tifffile.imwrite(b, v, rowsperstrip=H, metadata=None); F[k] = b.getvalue()
    old = job.get; job.get = lambda u, rng=None, **k: F[u[-5]] if rng is None else F[u[-5]][rng[0]:rng[1] + 1]; cl = job.herculex('PHerc1545', 17000., 17400.); job.get = old
    want = (zz > 16950) & (zz < 17450); assert len(cl.X) == want.sum() and np.allclose(cl.X[:, 1], 2 * cl.X[:, 0]) and np.allclose(cl.X[:, 2], 20000 - 8.0 * cl.r) and np.allclose(cl.X[:, 0], cl.c + 1); print('reader ok')
reader_test(); job.profiles = fake_profiles; out = tempfile.mkdtemp(); R = {}
steps = lambda every, w: (lambda x: S0 * np.clip((x - every / 2) % every / w - 0, 0, 1) + S0 * np.floor((x - every / 2) / every))
def do(tag, slide, **k): R[tag] = job.run('PHerc1545', out, M=[surface(slide)], cl=cloud(**k)); return R[tag]
a = do('good', lambda x: 0 * x); A = a['rate_along']; assert A['per_100mm'] <= .1 and A['visible_pct'] >= 80, A
assert a['planted']['3']['found_pct'] >= 85 and a['planted']['10']['found_pct'] >= 85, a['planted']; q = a['on_sheet_pct']['HX']; assert q['real'] > 85 and q['half_shift'] < 15, q
b = do('slides', steps(8000.0, 800.0)); B = b['rate_along']; assert 1.0 <= B['per_100mm'] <= 1.8, B          # truth: one switch every 75 mm = 1.34 per 100 mm
c = do('hx_jumps', lambda x: 0 * x, jumps=True); C = c['rate_along']; assert C['per_100mm'] <= .2, C
d = do('next_sheet', lambda x: 0 * x + S0); assert d['rate_along']['per_100mm'] <= .1, d['rate_along']   # a constant move by one winding is still ONE sheet: a continuity test cannot and must not fail it
pressed = lambda x: (np.sin(x / 300) > 0)
e = do('broken', steps(8000.0, 800.0), broken=True); Q = e['rate_along']; assert .9 <= Q['per_100mm'] / (Q['visible_pct'] and 1) <= 2.6, Q     # pieces of about 2 mm with 1 mm of silence between them
f = do('broken_good', lambda x: 0 * x, broken=True); assert f['rate_along']['per_100mm'] <= .1, f['rate_along']
for k, v in R.items(): print(k, v['rate_along'], v['rate_up'], v['planted'], v['judges'])
print('SELF-TEST PASSED, peak MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024)
