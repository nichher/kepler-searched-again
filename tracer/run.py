"""run.py DATA UM OUT REPS THREADS PARALLEL SEEDS GENS NAME[@KEY=VALUE,...] ...
Every seed with every program, REPS times, in turns. SEEDS: a-b or a,b (numbers in seeds.json). NAME: folder in tools/. x, y, z compared as bytes with the first program."""
import concurrent.futures as cf, hashlib, json, os, resource, subprocess, sys, time, statistics as st
from pathlib import Path
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
D, um, out, reps, th, par, sel, gens = Path(sys.argv[1]).resolve(), float(sys.argv[2]), Path(sys.argv[3]).resolve(), *map(int, sys.argv[4:7]), sys.argv[7], int(sys.argv[8]); V = sys.argv[9:]; T = Path(os.environ['TOOLS']).resolve()
S = json.load(open(D / 'seeds.json')); ids = [int(i) for i in sel.split(',')] if ',' in sel or '-' not in sel else list(range(int(sel.split('-')[0]), int(sel.split('-')[1]) + 1)); out.mkdir(parents=True, exist_ok=True); (out / 'log').mkdir(exist_ok=True)
def one(i, k, r, c=0):
    n, _, e = V[k].partition('@'); env = dict(os.environ, OMP_NUM_THREADS=str(th), OPENBLAS_NUM_THREADS='1', LD_LIBRARY_PATH=str(T / n)); rng = '1'; par_ = dict(mode='seed', normal_grid_path=str(D / 'g'), generations=gens, thread_limit=th, voxelsize=um, cache_size=1000000000, min_area_cm=0)
    for x in filter(None, e.split(',')):
        a, _, b = x.partition('=')
        if a == 'rng': rng = b; continue
        (par_.__setitem__(a[2:], float(b) if b[:1].isdigit() else b) if a.startswith('p.') else env.__setitem__(a, b))
    d = out / f'p/{i}_{k}_{r}_{c}'; d.mkdir(parents=True); pj = d.with_suffix('.json'); pj.write_text(json.dumps(par_)); lg = out / f'log/{i}_{k}_{r}_{c}.log'; t = time.time()
    with open(lg, 'w') as f: p = subprocess.Popen([str(T / n / 'vc_grow_seg_from_seed'), '-v', str(D / 'v.zarr'), '-t', str(d), '-p', str(pj), '--rng-seed', rng, '--seed', *map(str, S[i])], stdout=f, stderr=f, env=env); _, code, ru = os.wait4(p.pid, 0)
    q = dict(seed=i, v=k, rep=r, code=code, sec=round(time.time() - t, 2), cpu=round(ru.ru_utime + ru.ru_stime, 2), rss=round(ru.ru_maxrss / 1e6, 2)); F = sorted(d.rglob('x.tif'))
    if F:
        X = np.stack([np.asarray(Image.open(F[0].parent / f'{a}.tif')) for a in 'xyz']); m = json.loads((F[0].parent / 'meta.json').read_text()); q.update(sha=hashlib.sha256(X.tobytes()).hexdigest()[:16], pts=int((X[0] > 0).sum()), cm2=round(m.get('area_cm2', 0), 3))
        if r == 0: np.savez_compressed(out / f's{i}_{k}.npz', X=X, seed=S[i])
    else: q['last'] = lg.read_text()[-300:]
    subprocess.run(['rm', '-rf', str(d)]); print(q, flush=True); return q
J = [(i, k, r) for i in ids for r in range(reps) for k in (range(len(V)) if r % 2 == 0 else reversed(range(len(V))))]
with cf.ThreadPoolExecutor(par) as ex: R = list(ex.map(lambda j: one(*j[1], j[0]), enumerate(J)))
json.dump(dict(variants=V, threads=th, parallel=par, gens=gens, runs=R), open(out / 'runs.json', 'w')); g = lambda i, k, a: [q[a] for q in R if q['seed'] == i and q['v'] == k and a in q]
L = [f'threads {th}, at the same time {par}, generations {gens}, median of {reps}', '', '| program | ' + ' | '.join(f'seed {i} s' for i in ids) + ' | sum s | gain | same x y z | peak GB |', '|---|' + '---|' * (len(ids) + 4)]; b = None
for k, v in enumerate(V):
    t = [st.median(g(i, k, 'sec')) for i in ids]; b = b or sum(t); same = [set(g(i, k, 'sha')) == set(g(i, 0, 'sha')) and len(set(g(i, 0, 'sha'))) == 1 for i in ids]
    L.append(f'| {v} | ' + ' | '.join(f'{x:.1f}' for x in t) + f' | {sum(t):.1f} | {b / sum(t):.2f} | {sum(same)} of {len(ids)} | {max(sum((g(i, k, "rss") for i in ids), [])):.2f} |')
(out / 'table.md').write_text('\n'.join(L) + '\n'); print('\n'.join(L))
