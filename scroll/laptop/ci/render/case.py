#!/usr/bin/env python3
"""One real segment with the chunks it needs from one real store, both from the public bucket.
    python3 case.py CASE STORE OUTDIR [layers, default 65]      python3 case.py list
Writes OUTDIR/mesh (tifxyz) and OUTDIR/vol.zarr (level 0 only, chunks as stored)."""
import concurrent.futures as cf, io, json, sys, time, urllib.error, urllib.parse, urllib.request
from pathlib import Path
import numpy as np
from PIL import Image
B = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
M7 = 'representations/predictions/surfaces/{}-surface-20260413222639-surface-m7-L0-th0.2.zarr'
# case: scroll, mesh, um per voxel, largest window in stored vertices (None: the whole mesh), stores
CASES = {
    'PHerc0211': ('PHerc0211', '20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um.tifxyz', 9.362, None,
                  {'ct': 'volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr', 'surface': M7.format('20250821151803')}),
    'PHerc0343': ('PHerc0343', '20261007213123-concat_w047-w048_R5B2_z9500-11000/mesh/20261007213123-on-20250521140437-8.64um.tifxyz', 8.64, None,
                  {'ct': 'volumes/20250521140437-8.640um-1.2m-116keV-masked.zarr', 'surface': M7.format('20250521140437')}),
    'PHerc0172': ('PHerc0172', '20251113152136-w074_20251113152136889_flatboi/mesh/20251113152136-on-20241024131838-7.91um.tifxyz', 7.91, 150,
                  {'ct': 'volumes/20241024131838-7.910um-53keV-masked.zarr'}),
    'PHerc1447': ('PHerc1447', '20250502183421-auto_grown_20250502161744358/mesh/20250502183421-on-20250521151220-8.64um.tifxyz', 8.64, None,
                  {'ct': 'volumes/20250521151220-8.640um-1.2m-116keV-masked.zarr', 'surface': M7.format('20250521151220')}),
    'Scroll1': ('PHercParis4', '20231210121321/mesh/20231210121321-on-20260411134726-2.4um.tifxyz', 2.4, 150,
                {'ct': 'volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr',
                 'ink3d': 'representations/predictions/ink-3d/20260411134726-ink3d-20260428123845-v3-78k-fullsup.zarr'}),
}


def get(key):
    for attempt in range(6):
        try:
            return urllib.request.urlopen(B + urllib.parse.quote(key), timeout=90).read()
        except urllib.error.HTTPError as error:
            if error.code in (403, 404):
                return None
        except OSError:
            pass
        time.sleep(2 ** attempt)
    raise RuntimeError(f'could not download {key}')


def main():
    if sys.argv[1] == 'list':
        print(*(f'{c} {s}' for c, v in CASES.items() for s in v[4]), sep='\n'); return
    case, which, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    layers = int(sys.argv[4]) if len(sys.argv) > 4 else 65
    scroll, mesh, um, window, stores = CASES[case]
    mesh, store = f'{scroll}/segments/{mesh}/', f'{scroll}/{stores[which]}/'
    meta = json.loads(get(mesh + 'meta.json'))
    xyz = np.stack([np.asarray(Image.open(io.BytesIO(get(f'{mesh}{a}.tif')))) for a in 'xyz'], -1)
    if window:                                 # the fullest window, nearest to the middle
        valid = (xyz > 0).all(-1).astype('f8'); s = np.pad(valid.cumsum(0).cumsum(1), ((1, 0), (1, 0))); w = window
        share = (s[w:, w:] - s[:-w, w:] - s[w:, :-w] + s[:-w, :-w]) / w ** 2
        r, c = np.nonzero(share == share.max()); k = np.argmin(np.hypot(r - share.shape[0] / 2, c - share.shape[1] / 2))
        xyz = xyz[r[k]:r[k] + w, c[k]:c[k] + w]
        meta['window'] = [int(r[k]), int(c[k]), w]
    valid = (xyz > 0).all(-1)
    seg, vol = out / 'mesh', out / 'vol.zarr'; seg.mkdir(parents=True, exist_ok=True)
    for i, a in enumerate('xyz'):
        Image.fromarray(np.ascontiguousarray(xyz[..., i]).astype('f4')).save(seg / f'{a}.tif')
    meta['bbox'] = [[float(v) for v in xyz[valid].min(0)], [float(v) for v in xyz[valid].max(0)]]
    meta.pop('area_vx2', None)
    (seg / 'meta.json').write_text(json.dumps(meta))
    # Chunks: every vertex moved along its normal through all layers, with a margin around each point.
    p = np.where(valid[..., None], xyz, np.nan).astype('f8')
    du, dv = (np.full_like(p, np.nan) for _ in range(2))
    du[1:-1] = p[2:] - p[:-2]; dv[:, 1:-1] = p[:, 2:] - p[:, :-2]
    n = np.cross(du, dv); n /= np.linalg.norm(n, axis=-1, keepdims=True)
    known = np.isfinite(n).all(-1); step = float(np.nanmedian(np.linalg.norm(dv, axis=-1))) / 2
    head = json.loads(get(store + '0/.zarray')); side = np.array(head['chunks']); shape = np.array(head['shape'])
    wanted, margin = set(), max(12.0, 0.75 * step)
    corners = np.array([(a, b, c) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)]) * margin

    def add(points):
        for corner in corners:
            q = points + corner
            wanted.update(map(tuple, np.unique(np.floor(np.clip(q[:, ::-1], 0, shape - 1) / side).astype(int), axis=0)))
    for d in np.arange(-(layers // 2) - 8, layers // 2 + 9, 8):
        add(p[known] + d * n[known])
    edge = p[valid & ~known]                   # no normal at the rim: a full cube of layers
    for d in np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]) * (layers // 2 + 8):
        add(edge + d)
    (vol / '0').mkdir(parents=True, exist_ok=True)

    def fetch(index):
        name = '0/' + head.get('dimension_separator', '.').join(map(str, index)); data = get(store + name)
        if data is None:
            return 0, 0
        path = vol / name; path.parent.mkdir(parents=True, exist_ok=True); path.write_bytes(data)
        return 1, len(data)
    with cf.ThreadPoolExecutor(32) as pool:
        done = list(pool.map(fetch, sorted(wanted)))
    (vol / '0/.zarray').write_text(json.dumps(head))
    (vol / '.zgroup').write_text('{"zarr_format": 2}')
    attrs = json.loads(get(store + '.zattrs'))
    attrs['multiscales'][0]['datasets'] = [d for d in attrs['multiscales'][0]['datasets'] if d['path'] == '0']
    (vol / '.zattrs').write_text(json.dumps(attrs))
    comp = head['compressor']
    info = dict(case=case, store=which, path=store, mesh=mesh, um=um, vertices=list(xyz.shape[:2]), valid=round(float(valid.mean()), 3),
                chunks=sum(d[0] for d in done), absent=sum(not d[0] for d in done), mb=round(sum(d[1] for d in done) / 1e6, 1),
                compressor='none' if comp is None else f"{comp['id']} {comp.get('cname', '')} shuffle {comp.get('shuffle')}")
    (out / 'case.json').write_text(json.dumps(info)); print(json.dumps(info))


main()
