"""Self-test of C's own mathematics on made-up data (no download)."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
from scipy import ndimage as nd, fft as sf
import c_lib as C, sheet as S
r = np.random.default_rng(1); g = lambda n, s: nd.gaussian_filter(r.standard_normal(n, np.float32), s, mode='wrap')
# shift + slope recovered
V = g((230, 230, 230), 1.5); P = np.array([[z, y, x] for z in (30, 110, 190) for y in (30, 110, 190) for x in (30, 110, 190)], float); true = lambda p: np.array([1.3, -.7, .4]) + (p - 115) @ np.diag([.004, -.003, .002]); D = []
for p in P:
    c = p.astype(int); gr = np.stack(np.meshgrid(*[np.arange(a - 12, a + 12) for a in c], indexing='ij'), -1).reshape(-1, 3).astype(float); T = nd.map_coordinates(V, (gr + true(gr)).T, order=3).reshape(24, 24, 24); d, m, e = C.find_shift(V[tuple(slice(a - 16, a + 16) for a in c)], T, 4); D.append(d); assert m > .9 and not e
f, info = C.fit_shift(P, np.array(D), 1); assert info['spread_vox'] < .15 and np.abs(f(P) - true(P)).max() < .7, info; print('shift', info)
# FSC of two halves gives the signal share of their mean
sig = g((96, 96, 96), 1.0); sig /= sig.std(); N = 96; F = C.FSC(N); K = 0
for i in range(6):
    s = np.roll(sig, 13 * i, 0); a, b = [s + 1.0 * r.standard_normal(s.shape, np.float32) for _ in (0, 1)]; A, B, M, T = map(F.ft, (a, b, (a + b) / 2, s)); F.add('half', A, B); F.add('true', M, T)
h = C.full(F.curve('half')); t = F.curve('true') ** 2; assert np.abs(h - t)[3:].max() < .07, (h - t); print('shell correlation: signal share from halves against truth, largest difference %.3f' % np.abs(h - t)[3:].max())
s0 = C.FSC(96)
for _ in range(4): s0.add('n', s0.ft(r.standard_normal((96,) * 3, np.float32)), s0.ft(r.standard_normal((96,) * 3, np.float32)))
assert np.abs(s0.curve('n')[4:]).max() < .1
# refilter = filtering each picture before a 2D reconstruction-free check: filter then unfilter is identity; one filter against direct transfer
W = g((64, 80, 96), 1.0); q = C.refilter(W, db=100); wz, wy, wx = [2 * np.pi * x for x in np.meshgrid(sf.fftfreq(64), sf.fftfreq(80), sf.rfftfreq(96), indexing='ij')]; wr = np.hypot(wy, wx); d = sf.irfftn(sf.rfftn(W) * C.response(wz, wr, 100) / C.response(wz, wr, 1000), W.shape); assert C.ncc(q[12:-12, 12:-12, 12:-12], d[12:-12, 12:-12, 12:-12]) > .995
# paired statistics: noise-limited data must give 1.41, pattern-limited data 1.0
for name, sn, tex, want in (('noise', 60., 0., (1.25, 1.6)), ('pattern', 5., 25., (.97, 1.05))):
    H = 900; ink = np.zeros((H, H), bool)
    for y in range(60, H, 160): ink[y:y + 40] = True
    tx = np.stack([nd.gaussian_filter(r.standard_normal((H, H), np.float32), 40) * 142 * tex * .5 for _ in range(6)], -1); base = 70 + tx + ink[..., None] * np.array([0, 0, 3, 6, 3, 0.]); h0, h1 = [base + sn * r.standard_normal(base.shape, np.float32) for _ in (0, 1)]; y, x = [v.ravel()[::7] for v in np.mgrid[:H, :H]]; c = np.where(ink[y, x], 1, 2)
    o = C.paired({'ALL': ((h0 + h1) / 2)[y, x], 'H0': h0[y, x], 'H1': h1[y, x], 'NOISE': ((h0 - h1) / 2)[y, x]}, c, y // 100, x // 100, 20, 'ALL', 200); n = o['numbers']; print(name, {k: np.round(v, 3).tolist() for k, v in n.items()}, 'blocks', o['blocks']); assert want[0] < n['all_over_half'][0] < want[1]; assert (n['noise_share_of_error'][0] > .8) == (name == 'noise')
# sampling along a tilted sheet
Z = np.arange(60)[:, None, None]; vol = np.broadcast_to((np.arange(80)[None, :, None] * 1. + .3 * Z), (60, 80, 60)).astype(np.float32); M = np.zeros((3, 3, 3), np.float32)
for a in range(3):
    for b in range(3): M[:, a, b] = (5 + 20 * a, 40, 10 + 20 * b)
p, n, k = S.flat(M, np.ones((3, 3), bool), np.arange(5, 30), np.full(25, 15)); s = S.sample(vol, (0, 0, 0), p, n); assert k.all() and np.allclose(np.abs(np.diff(s, axis=1)), 1, atol=1e-3); print('C self-test passed')
