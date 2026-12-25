"""Small readers for the public bucket: zarr v2 raw chunks (surface volumes) and zarr v3 sharded blosc 2D labels. No login."""
import json, time, urllib.request, urllib.error, os, re, urllib.parse
from concurrent.futures import ThreadPoolExecutor
import numpy as np
U = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'

def get(key, missing_ok=False, tries=6):
    for t in range(tries):
        try:
            return urllib.request.urlopen(U + urllib.parse.quote(key), timeout=90).read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404) and missing_ok: return None
            if t == tries - 1: raise
        except Exception:
            if t == tries - 1: raise
        time.sleep(1.5 ** t)

def ls(prefix):
    out, tok = [], None
    while True:
        q = {'list-type': '2', 'prefix': prefix}
        if tok: q['continuation-token'] = tok
        x = urllib.request.urlopen(U + '?' + urllib.parse.urlencode(q), timeout=90).read().decode()
        out += [(k, int(s)) for k, s in re.findall(r'<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>', x, re.S)]
        m = re.search(r'<NextContinuationToken>([^<]*)<', x)
        if not m: return out
        tok = m[1].replace('&amp;', '&')

def label2d(path, level=0):
    """zarr v3, one shard, blosc inner chunks -> full 2D uint8 array"""
    import blosc2
    m = json.loads(get(f'{path}/{level}/zarr.json')); H, W = m['shape']
    outer = m['chunk_grid']['configuration']['chunk_shape']; c = m['codecs'][0]
    assert c['name'] == 'sharding_indexed' and [k['name'] for k in c['configuration']['codecs']] == ['bytes', 'blosc']
    inner = c['configuration']['chunk_shape']; ny, nx = outer[0] // inner[0], outer[1] // inner[1]
    out = np.full((H, W), m['fill_value'], np.uint8)
    for i in range((H - 1) // outer[0] + 1):
        for j in range((W - 1) // outer[1] + 1):
            b = get(f'{path}/{level}/c/{i}/{j}', missing_ok=True)
            if b is None: continue
            n = ny * nx * 16; idx = np.frombuffer(b[-n - 4:-4], '<u8').reshape(ny, nx, 2)
            for a in range(ny):
                for q in range(nx):
                    o, s = idx[a, q]
                    if o == 2**64 - 1: continue
                    t = np.frombuffer(blosc2.decompress(b[int(o):int(o + s)]), np.uint8).reshape(inner)
                    y, x = i * outer[0] + a * inner[0], j * outer[1] + q * inner[1]
                    h, w = min(inner[0], H - y), min(inner[1], W - x)
                    if h > 0 and w > 0: out[y:y + h, x:x + w] = t[:h, :w]
    return out

class Vol:
    """zarr v2, uncompressed uint8, chunks (nz,128,128), '/' separator"""
    def __init__(s, path, level=0, cache=None):
        s.p, s.l, s.cache = path, level, cache
        m = json.loads(get(f'{path}/{level}/.zarray')); s.shape, s.ch = m['shape'], m['chunks']
        assert m['compressor'] is None and m['dtype'] == '|u1' and s.ch[0] == s.shape[0]
    def chunk(s, i, j):
        f = f'{s.cache}/{i}_{j}.bin' if s.cache else None
        if f and os.path.exists(f): b = open(f, 'rb').read()
        else:
            b = get(f'{s.p}/{s.l}/0/{i}/{j}', missing_ok=True)
            if b is None: b = b''
            if f: open(f, 'wb').write(b)
        return None if not b else np.frombuffer(b, np.uint8).reshape(s.ch)
    def read(s, want=None, workers=24):
        """dense array (H,W,nz), depth last; want: optional bool array over the chunk grid"""
        nz, H, W = s.shape; cy, cx = s.ch[1:]; out = np.zeros((H, W, nz), np.uint8)
        L = [(i, j) for i in range(-(-H // cy)) for j in range(-(-W // cx)) if want is None or want[i, j]]
        def one(c):
            a = s.chunk(*c)
            if a is None: return 0
            y, x = c[0] * cy, c[1] * cx; h, w = min(cy, H - y), min(cx, W - x)
            out[y:y + h, x:x + w] = a[:, :h, :w].transpose(1, 2, 0); return 1
        with ThreadPoolExecutor(workers) as ex: s.got = sum(ex.map(one, L))
        return out
