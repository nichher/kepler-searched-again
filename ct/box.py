"""Reads any box of a zarr v2 volume (raw or blosc chunks) from the public bucket."""
import json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import zio

class Box:
    def __init__(s, path, level):
        s.p = f'{path}/{level}'; m = json.loads(zio.get(s.p + '/.zarray')); s.shape, s.ch, s.comp = m['shape'], m['chunks'], m['compressor']
        assert m['dtype'] == '|u1' and m['order'] == 'C' and m['dimension_separator'] == '/'
    def read(s, lo, hi, workers=16):
        """uint8 array for [lo, hi) (z, y, x); outside the volume and missing chunks are 0"""
        lo, hi = np.array(lo, int), np.array(hi, int); out = np.zeros(hi - lo, np.uint8); a = np.maximum(lo, 0) // s.ch; b = (np.minimum(hi, s.shape) - 1) // s.ch
        L = [(i, j, k) for i in range(a[0], b[0] + 1) for j in range(a[1], b[1] + 1) for k in range(a[2], b[2] + 1)]
        def one(c):
            d = zio.get(f'{s.p}/{c[0]}/{c[1]}/{c[2]}', missing_ok=True)
            if d is None: return
            if s.comp:
                import blosc2; d = blosc2.decompress(d)
            d = np.frombuffer(d, np.uint8).reshape(s.ch); o = np.array(c) * s.ch; p, q = np.maximum(lo, o), np.minimum(np.minimum(hi, o + s.ch), s.shape)
            if (q > p).all(): out[tuple(slice(*t) for t in zip(p - lo, q - lo))] = d[tuple(slice(*t) for t in zip(p - o, q - o))]
        with ThreadPoolExecutor(workers) as ex: list(ex.map(one, L))
        return out
