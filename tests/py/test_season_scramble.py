import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools'))
import numpy as np
from season_scramble import dest_quarter, scramble_cols

# mapping: same season, years reversed, an involution, Q0/Q17 fixed
assert [dest_quarter(q) for q in (0, 1, 2, 4, 5, 8, 9, 13, 16, 17)] == [0, 13, 14, 16, 9, 12, 5, 1, 4, 17]
assert all(dest_quarter(dest_quarter(q)) == q for q in range(0, 18))
assert all((dest_quarter(q) - 1) % 4 == (q - 1) % 4 for q in range(1, 17))

# quarters of unequal length, a gap cadence (-1), a missing quarter (Q6 absent -> Q10's slot empty)
lens = {q: 10 + q for q in range(0, 18) if q != 6}
qtr = np.concatenate([np.full(lens[q], q) for q in sorted(lens)] + [np.full(3, -1)])
flux = np.arange(qtr.size, dtype=float)
present = np.ones(qtr.size, bool); present[-3:] = False
out = scramble_cols(qtr, {'flux': flux, 'present': present}, {'flux': np.nan, 'present': False})
f, p = out['flux'], out['present']
def rng(q):
    c = np.flatnonzero(qtr == q); return c.min(), c.max() + 1
for q in (0, 17):                         # untouched
    a, b = rng(q); assert np.array_equal(f[a:b], flux[a:b])
a, b = rng(10); assert np.isnan(f[a:b]).all() and not p[a:b].any()          # source Q6 missing
a, b = rng(1); s0, s1 = rng(13)            # Q1 slot (11 long) gets Q13 data (23 long): truncated
assert np.array_equal(f[a:b], flux[s0:s0 + (b - a)])
a, b = rng(13); s0, s1 = rng(1)            # Q13 slot (23 long) gets Q1 data (11 long): rest are gaps
n = s1 - s0
assert np.array_equal(f[a:a + n], flux[s0:s1]) and np.isnan(f[a + n:b]).all() and not p[a + n:b].any()
assert np.array_equal(f[-3:], flux[-3:])   # cadences in no quarter untouched
# input arrays not modified
assert np.array_equal(flux, np.arange(qtr.size, dtype=float))
print('season_scramble ok')
