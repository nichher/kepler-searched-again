import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools', 'analysis'))
import numpy as np
from vet_periodic import transform_lc

qs = [1, 5, 9, 13, 17]
lens = {1: 10, 5: 12, 9: 8, 13: 11, 17: 6}
t, qt, pdc, q = [], [], [], []
t0 = 0.0
for qq in qs:
    n = lens[qq]; t.append(t0 + np.arange(n)); t0 += 100; qt.append(np.full(n, qq))
    pdc.append(np.full(n, 1.0 + qq / 1000)); q.append(np.zeros(n, int))
lc = {k: np.concatenate(v) for k, v in dict(t=t, qt=qt, pdc=pdc, sap=pdc, q=q, cx=pdc, cy=pdc, crowd=pdc).items()}
inv = transform_lc(lc, 'invert')
assert np.allclose(inv['pdc'] + lc['pdc'], 2) and np.array_equal(inv['t'], lc['t'])
s = transform_lc(lc, 'scramble')
assert np.array_equal(s['t'], lc['t']) and np.array_equal(s['qt'], lc['qt'])
def slot(a, qq): return a[lc['qt'] == qq]
assert np.allclose(slot(s['pdc'], 1), 1.013)                      # Q1 slot <- Q13 data (11 -> truncated to 10)
v = slot(s['pdc'], 13); assert np.allclose(v[:10], 1.001) and np.isnan(v[10]) and slot(s['q'], 13)[10] != 0
v = slot(s['pdc'], 5); assert np.allclose(v[:8], 1.009) and np.isnan(v[8:]).all()   # Q5 <- Q9 (8 long), padded
assert np.allclose(slot(s['pdc'], 9), 1.005)                      # Q9 <- Q5 truncated
assert np.allclose(slot(s['pdc'], 17), 1.017)                     # Q17 untouched
assert transform_lc(lc, '') is lc
print('vet transform ok')
