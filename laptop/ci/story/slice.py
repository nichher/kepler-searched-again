"""slice.py CT_URL OUT        the CT slice (level 2, 9.6 um) through the largest patch of OUT/patches.json, with a margin:
OUT/slice.png and OUT/slice.json. Chunks of the published CT are raw bytes, 128 x 128 x 128."""
import concurrent.futures as cf, json, sys, urllib.request
from pathlib import Path
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

url, out = sys.argv[1] + '/2', Path(sys.argv[2]); head = json.loads(urllib.request.urlopen(url + '/.zarray').read()); assert head['compressor'] is None and head['chunks'] == [128] * 3
rows = [r for r in json.loads((out / 'patches.json').read_text()) if r['same']]; row = max(rows, key=lambda r: next(iter(r['runs'].values()))['points']); run = next(iter(row['runs'].values()))
x, y, z = (np.asarray(Image.open(Path(run['path']) / f'{a}.tif')) for a in 'xyz'); level = int(row['seed'][2]); near = (x > 0) & (abs(z - level) < 12)
box = [int(max(0, x[near].min() - 150)), int(max(0, y[near].min() - 150)), int(min(head['shape'][2], x[near].max() + 150)), int(min(head['shape'][1], y[near].max() + 150))]; x0, y0, x1, y1 = box; image = np.zeros((y1 - y0, x1 - x0), 'u1')


def get(key):
    cy, cx = key
    for attempt in range(5):
        try: a = np.frombuffer(urllib.request.urlopen(f'{url}/{level // 128}/{cy}/{cx}', timeout=60).read(), 'u1').reshape(128, 128, 128)[level % 128]; break
        except urllib.error.HTTPError as e:
            if e.code in (403, 404): return
        except OSError: pass
    else: raise RuntimeError(key)
    ya, yb, xa, xb = max(y0, cy * 128), min(y1, cy * 128 + 128), max(x0, cx * 128), min(x1, cx * 128 + 128); image[ya - y0:yb - y0, xa - x0:xb - x0] = a[ya - cy * 128:yb - cy * 128, xa - cx * 128:xb - cx * 128]


with cf.ThreadPoolExecutor(32) as pool: list(pool.map(get, [(a, b) for a in range(y0 // 128, (y1 - 1) // 128 + 1) for b in range(x0 // 128, (x1 - 1) // 128 + 1)]))
Image.fromarray(image).save(out / 'slice.png'); (out / 'slice.json').write_text(json.dumps(dict(z=level, box=box, seed=row['seed'], path=run['path']))); (out / 'best').write_text(run['path']); print(level, box, run['path'])
