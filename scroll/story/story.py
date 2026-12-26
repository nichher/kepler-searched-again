"""story.py patches GROW VOLUME UM OUT.json WORKDIR GRIDS_A [GRIDS_B]      story.py summary RESULTS
patches: 8 seeds on the surface of the prediction, drawn once from a fixed random list before any tracing; every seed is
reported, also failed ones. Each is traced with one thread and a fixed random seed (then the tracer is repeatable), once
with each set of grids and a second time with the first set (control). x, y and z of the patches are compared as arrays."""
import concurrent.futures as cf, json, math, os, random, shutil, subprocess, sys, time
from pathlib import Path


def pick(volume, count):
    import numcodecs, numpy as np
    head = json.loads((volume / '0/.zarray').read_text()); shape, chunk = head['shape'], head['chunks']; codec = numcodecs.get_codec(head['compressor']); rng = random.Random(20261226)
    grid = [math.ceil(a / b) for a, b in zip(shape, chunk)]; seeds = []
    while len(seeds) < count:
        key = [rng.randrange(int(grid[0] * .25), int(grid[0] * .75)), rng.randrange(grid[1]), rng.randrange(grid[2])]; path = volume / '0' / Path(*map(str, key))
        if not path.exists(): continue
        a = np.frombuffer(codec.decode(path.read_bytes()), 'u1').reshape(chunk); z, y, x = np.nonzero(a[64:128, 64:128, 64:128] >= 128)
        if len(z) < 2000: continue
        i = np.argmin((z - 32.) ** 2 + (y - 32.) ** 2 + (x - 32.) ** 2); seeds.append([int(key[2] * chunk[2] + 64 + x[i]), int(key[1] * chunk[1] + 64 + y[i]), int(key[0] * chunk[0] + 64 + z[i])])
    return seeds


def patches(grow, volume, um, out, work, *grids):
    import numpy as np; from PIL import Image
    volume, work = Path(volume), Path(work); shutil.rmtree(work, ignore_errors=True); work.mkdir(parents=True); seeds = pick(volume, 8)

    def trace(i, name, root):
        target = work / f'{i}_{name}'; target.mkdir(); params = work / f'{i}_{name}.json'
        params.write_text(json.dumps(dict(mode='seed', normal_grid_path=str(root), generations=200, thread_limit=1, voxelsize=float(um), cache_size=2000000000, min_area_cm=0)))
        command = [grow, '-v', str(volume), '-t', str(target), '-p', str(params), '--rng-seed', '1', '--seed', *map(str, seeds[i])]; start = time.time()
        with open(work / f'{i}_{name}.log', 'w') as log: code = subprocess.run(command, stdout=log, stderr=log, env=dict(os.environ, OMP_NUM_THREADS='1')).returncode
        found = sorted(target.rglob('x.tif')); result = dict(code=code, seconds=round(time.time() - start, 1), command=command, path=str(found[0].parent) if found else None)
        if found:
            xyz = np.stack([np.asarray(Image.open(found[0].parent / f'{a}.tif')) for a in 'xyz']); meta = json.loads((found[0].parent / 'meta.json').read_text()); result.update(points=int((xyz[0] > 0).sum()), area_cm2=meta.get('area_cm2'), stop=meta.get('stop_reason'), _xyz=xyz)
        return result
    runs = {'a': grids[0], 'a_again': grids[0]} | ({'b': grids[1]} if len(grids) > 1 else {}); rows = [dict(seed=s, runs={}) for s in seeds]
    with cf.ThreadPoolExecutor(4) as pool:           # 4 at a time: these seconds are not used as speed
        jobs = {(i, n): pool.submit(trace, i, n, r) for i in range(len(seeds)) for n, r in runs.items()}
        for (i, n), job in jobs.items(): rows[i]['runs'][n] = job.result()
    for row in rows:
        a = row['runs']['a'].get('_xyz')
        for n in list(runs)[1:]:
            b = row['runs'][n].get('_xyz'); row['same_' + n] = (a is None and b is None) if a is None or b is None else bool(a.shape == b.shape and a.tobytes() == b.tobytes())
    good = [r for r in rows if '_xyz' in r['runs']['a']]
    if good:
        best = max(good, key=lambda r: r['runs']['a']['points']); i = rows.index(best); alone = [trace(i, f'alone{k}', grids[-1])['seconds'] for k in range(3)]   # nothing else runs now
        best['alone_seconds'] = alone; (work / 'best.txt').write_text(best['runs']['a']['path']); c = list(best['runs']['a']['command']); t = work / 'perf_out'; t.mkdir(); c[c.index('-t') + 1] = str(t); (work / 'command.txt').write_text(' '.join(c))
    for r in rows:
        for x in r['runs'].values(): x.pop('_xyz', None)
    json.dump(rows, open(out, 'w'), indent=1); print(len(good), 'of', len(rows), 'seeds gave a patch;', {k: sum(r[k] for r in rows) for k in rows[0] if k.startswith('same_')})
    if not good or any(not r.get('same_b', True) for r in rows): sys.exit(1)


def times(results):
    path = Path(results) / 'times.txt'; return {a: float(b) for a, b in (l.split() for l in path.read_text().splitlines())} if path.exists() else {}


def totals(results, scroll):
    t = times(results); return {v: {d: t.get(f'grids_{scroll}_{v}_{d}') for d in ('xy', 'xz', 'yz')} for v in ('old', 'new')}


def summary(results):
    R = Path(results); print('# From a prediction to a patch\n'); same = (R / 'same.txt').read_text().split('\n') if (R / 'same.txt').exists() else []
    for scroll, name in (('0332', 'PHerc0332'), ('paris4', 'PHercParis4 (Scroll 1)')):
        g = totals(results, scroll); print(f'## {name}\n\n| Grids, seconds | xy | xz | yz | all |\n|---|---|---|---|---|')
        for v in ('old', 'new'): c = g[v].values(); print(f'| {v} |', ' | '.join('-' if x is None else f'{x:.0f}' for x in c), '|', f'{sum(c):.0f}' if None not in c else 'not finished', '|')
        both = [d for d in g['old'] if g['old'][d] and g['new'][d]]
        if both: print(f"\nDirections finished by both ({', '.join(both)}): {sum(g['old'][d] for d in both) / sum(g['new'][d] for d in both):.2f}x")
        print('\nCompared grids:', '; '.join(s for s in same if s.startswith(scroll)) or 'none'); p = R / f'patches_{scroll}.json'
        if p.exists():
            rows = json.loads(p.read_text()); print('\n| Seed x y z | Points | cm2 | Stopped by | Same with a repeat | Same with old and new grids |\n|---|---|---|---|---|---|')
            for r in rows:
                a = r['runs']['a']; area = a.get('area_cm2'); print('|', *r['seed'], '|', a.get('points', 'no patch'), '|', '-' if area is None else f'{area:.2f}', '|', a.get('stop', f"exit {a['code']}"), '|', r['same_a_again'], '|', r.get('same_b', 'not run'), '|')
            alone = next((r['alone_seconds'] for r in rows if 'alone_seconds' in r), None)
            if alone: print('\nLargest patch traced alone, one thread, three times:', alone, 's')
            if alone and len(both) == 3: m = sorted(alone)[1]; print(f"Wait from the prediction on disk to that first patch: old {sum(g['old'].values()) + m:.0f} s, new {sum(g['new'].values()) + m:.0f} s")
        print()
    for f in ('perf_grow', 'flatten'):
        p = R / f'logs/{f}.log'
        if p.exists(): print(f'## {f}\n```'); print('\n'.join(p.read_text(errors='replace').splitlines()[-25:])); print('```\n')
    print('## Steps\n```'); print((R / 'STATUS.txt').read_text() + '```')


if __name__ == '__main__':
    {'patches': patches, 'summary': summary}[sys.argv[1]](*sys.argv[2:])
