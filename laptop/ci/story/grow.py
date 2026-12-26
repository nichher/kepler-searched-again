"""grow.py VOLUME UM GENERATIONS OUT "x y z;x y z" NAME=GRIDS [NAME=GRIDS ...]
Every seed traced once with each set of grids, one thread, fixed random seed; x, y, z compared as bytes.
OUT/patches.json lists every seed, also failed ones; OUT/logs has what the tracer said."""
import concurrent.futures as cf, hashlib, json, os, subprocess, sys, time
from pathlib import Path
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

volume, um, generations, out, seeds = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4]), [s.split() for s in sys.argv[5].split(';')]
sets = dict(a.split('=', 1) for a in sys.argv[6:]); (out / 'logs').mkdir(parents=True, exist_ok=True)


def trace(i, name):
    target = out / 'patches' / f'{i}_{name}'; target.mkdir(parents=True); params = out / 'logs' / f'{i}_{name}.json'
    params.write_text(json.dumps(dict(mode='seed', normal_grid_path=sets[name], generations=generations, thread_limit=1, voxelsize=um, cache_size=2000000000, min_area_cm=0)))
    command = [os.environ['GROW'], '-v', volume, '-t', str(target), '-p', str(params), '--rng-seed', '1', '--seed', *seeds[i]]; start = time.time(); log = out / 'logs' / f'{i}_{name}.log'
    with open(log, 'w') as f: code = subprocess.run(command, stdout=f, stderr=f, env=dict(os.environ, OMP_NUM_THREADS='1')).returncode
    found = sorted(target.rglob('x.tif')); r = dict(code=code, seconds=round(time.time() - start, 1), last=log.read_text().strip().splitlines()[-1:])
    if found:
        folder = found[0].parent; xyz = np.stack([np.asarray(Image.open(folder / f'{a}.tif')) for a in 'xyz']); meta = json.loads((folder / 'meta.json').read_text()); ok = xyz[0] > 0
        r.update(path=str(folder), shape=xyz.shape[1:], points=int(ok.sum()), sha256=hashlib.sha256(xyz.tobytes()).hexdigest(), area_cm2=meta.get('area_cm2'), low=xyz[:, ok].min(1).tolist(), high=xyz[:, ok].max(1).tolist())
    return r


with cf.ThreadPoolExecutor(4) as pool:
    jobs = {(i, n): pool.submit(trace, i, n) for i in range(len(seeds)) for n in sets}
    rows = [dict(seed=s, runs={n: jobs[i, n].result() for n in sets}) for i, s in enumerate(seeds)]
for row in rows:
    h = [r.get('sha256') for r in row['runs'].values()]; row['same'] = None if None in h else len(set(h)) == 1
    print(*row['seed'], '| same:', row['same'], '|', {n: (r.get('points'), r.get('area_cm2'), r['seconds'], r['code'], r['last'] if 'sha256' not in r else '') for n, r in row['runs'].items()})
(out / 'patches.json').write_text(json.dumps(rows, indent=1))
sys.exit(any(r['same'] is False for r in rows) or not any(r['same'] for r in rows))
