"""seeds.py SCROLL DATA N   the public seed, then N random voxels of the predicted surface (fixed random numbers) -> DATA/seeds.json, x y z"""
import json, sys, numpy as np, blosc2
from pathlib import Path
scroll, D, N = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]); C = 192; rng = np.random.default_rng(20261226)
first, box = {'PHerc0332': ((2786, 2595, 4898), ((1000, 7400), (900, 3000), (900, 3000))), 'PHercParis4': ((6432, 3744, 9888), ((3000, 16000), (3494, 3994), (6182, 6682)))}[scroll]
S = [list(first)]
while len(S) <= N:
    p = np.array([int(rng.integers(*b)) for b in box]); f = D / 'v.zarr/0' / '/'.join(str(v) for v in p // C)
    if not f.exists() or not f.stat().st_size: continue
    a = np.frombuffer(blosc2.decompress(f.read_bytes()), 'u1').reshape(C, C, C); q = np.argwhere(a > 0)
    if len(q) < 3000: continue
    q = q[rng.integers(len(q))] + p // C * C
    if all(b[0] <= v < b[1] for v, b in zip(q, box)): S.append([int(v) for v in q[::-1]])
json.dump(S, open(D / 'seeds.json', 'w')); print(S)
