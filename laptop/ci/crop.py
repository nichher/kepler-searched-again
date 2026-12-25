"""A small real volume: 48 neighbouring chunks of the public PHerc0211 surface prediction."""
import concurrent.futures as cf, json, sys, urllib.request
from pathlib import Path
BASE = ('https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/representations/predictions/surfaces/'
        '20250821151803-surface-20260413222639-surface-m7-L0-th0.2.zarr/')
Z, Y, X = range(50, 53), range(13, 17), range(14, 18)
root = Path(sys.argv[1])


def get(name):
    return urllib.request.urlopen(BASE + name, timeout=60).read()


def chunk(zyx):
    z, y, x = zyx
    path = root / f'0/{z - Z[0]}/{y - Y[0]}/{x - X[0]}'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(get(f'0/{z}/{y}/{x}'))


with cf.ThreadPoolExecutor(8) as pool:
    list(pool.map(chunk, [(z, y, x) for z in Z for y in Y for x in X]))
meta = json.loads(get('0/.zarray'))
# Not a whole number of chunks, so partial edge chunks are covered too.
meta['shape'] = [192 * len(Z) - 50, 192 * len(Y) - 7, 192 * len(X) - 101]
(root / '0/.zarray').write_text(json.dumps(meta))
(root / '.zgroup').write_bytes(get('.zgroup'))
(root / '.zattrs').write_bytes(get('.zattrs'))
