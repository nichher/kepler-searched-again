"""Tests D and E on 12 blocks of Scroll 1.  python de_run.py select | run NPROC | final"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import sys, json, time, glob
import numpy as np
import de_lib as L
from box import Box
W, O = os.environ.get('CT_WORK', '/root/ctwork'), os.environ.get('CT_OUT', '/root/results'); T0 = time.time(); SEED = 20261225; N = 1024
R = 'PHercParis4/representations/predictions/'; INK = R + 'ink-3d/20260411134726-ink3d-20260926084000-student-v12A-25000-c7766be9-L1.zarr'; SUR = R + 'surfaces/20260411134726-surface-20260413141734-surface-recto-2um-ps256-L0-th0.45.zarr'; CT = 'PHercParis4/volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr'
log = lambda *a: print('%6.0fs' % (time.time() - T0), *a, flush=True)
def put(p, d): json.dump(d, open(p + '.tmp', 'w'), indent=1, default=lambda v: v.tolist() if hasattr(v, 'tolist') else str(v)); os.replace(p + '.tmp', p)

def select():
    """frozen rule: 2.46 mm cubes, ranked by summed ink in the coarsest ink level; the best 0.5% left out, the next 4.5% drawn from"""
    b = Box(INK, 4); a = b.read((0, 0, 0), b.shape, 32); s = [v // 32 for v in a.shape]; q = a[:s[0] * 32, :s[1] * 32, :s[2] * 32].reshape(s[0], 32, s[1], 32, s[2], 32).sum((1, 3, 5), dtype=np.int64); nz = np.argwhere(q > 0); v = q[tuple(nz.T)]; lo, hi = np.quantile(v, [.95, .995]); c = nz[(v >= lo) & (v <= hi)]
    r = np.random.default_rng(SEED); c = c[r.permutation(len(c))]; e = np.quantile(nz[:, 0], [0, 1 / 3, 2 / 3, 1]); e[-1] += 1; pick = [[], [], []]; P = Box(CT, 5)
    def draw(limit):   # goes down the same frozen list; the first pass gives the 12 blocks of the first run
        for p in c:
            t = int(np.searchsorted(e, p[0], 'right') - 1)
            if len(pick[t]) >= limit or any(np.abs(p - o).max() * 2.46 < 4 for g in pick for o in g): continue
            if (P.read(p * 32, p * 32 + 32) > 0).mean() < .98: continue
            pick[t].append(p)
            if min(map(len, pick)) >= limit: break
    draw(4); first = [g[i] for i in range(4) for g in pick if i < len(g)]; draw(8); order = first + [g[i] for i in range(4, 8) for g in pick if i < len(g)]; os.makedirs(W, exist_ok=True); json.dump([[int(x) * N for x in p] for p in order], open(W + '/blocks.json', 'w')); put(O + '/DE_blocks.json', dict(candidates=len(c), with_ink=len(nz), chosen=len(order), per_height_third=[len(g) for g in pick])); log('blocks', len(order), 'of', len(c))

HERE = os.path.dirname(os.path.abspath(__file__))
def prior(i): f = f'{HERE}/prior/DE_B{i + 1:02d}.json'; return json.load(open(f)) if os.path.exists(f) and 'NOPRIOR' not in os.environ else None

def one(a):
    i, lo = a; f = f'{O}/DE_B{i + 1:02d}.json'
    if os.path.exists(f): return
    try:
        t = time.time(); lo = np.array(lo); ct = Box(CT, 0).read(lo, lo + N); sur = Box(SUR, 0).read(lo, lo + N); ink = Box(INK, 0).read(lo // 2, lo // 2 + N // 2); td = time.time() - t; r, q = L.block(ct, sur, ink, seed=SEED + i, log=lambda *x: log(f'B{i + 1:02d}', *x), do_d=i < 12 and prior(i) is None); p = prior(i)
        if p:   # D of the first run is kept; the frozen numbers of E must come out the same again
            r['D'], r['D_shift'] = p['D'], p['D_shift']; r['same_as_first_run'] = bool(p.get('skip') == r.get('skip') and (not p.get('E') or all(abs(p['E'][c][0] - r['E'][c][0]) < 1e-3 for c in ('gap', 'T', 'ink_next', 'pitch'))))
        r['seconds'] = [round(td), round(time.time() - t - td)]
        if q: os.makedirs(O + '/cells', exist_ok=True); k = (q['N'] < 30).any(0); q['S'][:, k] = 0; q['N'][:, k] = 0; k = (q['NQ'] < 30).any(0); q['SQ'][:, k] = 0; q['NQ'][:, k] = 0; np.savez_compressed(f'{O}/cells/tmp_{i + 1:02d}.npz', **{k: v for k, v in q.items() if not k.startswith(('S_', 'N_'))}); os.replace(f'{O}/cells/tmp_{i + 1:02d}.npz', f'{O}/cells/cells_{i + 1:02d}.npz'); np.savez(f'{W}/null_{i + 1:02d}.npz', **{k: v for k, v in q.items() if k.startswith(('S_', 'N_'))})
        put(f, r)
    except Exception as e: put(f, dict(failed=repr(e)[:400])); log('block', i + 1, 'FAILED', repr(e)[:400])

def run(n):
    import multiprocessing as mp
    B = json.load(open(W + '/blocks.json'))
    with mp.get_context('spawn').Pool(n, maxtasksperchild=1) as p:
        for _ in p.imap_unordered(one, list(enumerate(B)), 1):
            try: final()
            except Exception as e: import traceback; log('table failed, blocks go on:', traceback.format_exc()[-600:])

def final():
    F = sorted(glob.glob(O + '/DE_B*.json')); J = {f[-8:-5]: json.load(open(f)) for f in F}; D = {k: v for k, v in J.items() if v.get('D') and int(k[1:]) <= 12}; o = dict(blocks=len(J), same_as_first_run={k: v['same_as_first_run'] for k, v in J.items() if 'same_as_first_run' in v}, skipped={k: v.get('skip') or v.get('failed') for k, v in J.items() if v.get('skip') or v.get('failed')}); r = np.random.default_rng(1)
    if D:
        w = np.array([v['D']['ink_voxels'] for v in D.values()], float); x = np.array([v['D']['off_face'] for v in D.values()]); lw = np.array([v['D']['length_width'] for v in D.values()]); m = w * x; nul = [np.mean([s['off_face'] for s in v['D_shift'] if s]) for v in D.values()]; b = [(lambda i: (w[i] * x[i]).sum() / w[i].sum())(r.integers(0, len(w), len(w))) for _ in range(2000)]
        g = lambda k: float((w * [v['D'].get(k, 0) for v in D.values()]).sum() / w.sum()); s = float((w * x).sum() / w.sum()); l = float(np.median(np.repeat(lw, np.maximum((1000 * m / max(m.sum(), 1)).astype(int), 0)))) if m.sum() else 0.; half = float((x >= .02).mean())
        o['D'] = dict(blocks=len(D), off_face=s, ci=np.quantile(b, [.025, .975]), length_width=l, blocks_over_2pct=half, hole=g('hole'), stroke_like=g('stroke_like'), off_face_on_papyrus=float(np.nansum(m * np.array([v['D'].get('off_face_on_papyrus', np.nan) for v in D.values()])) / max(m.sum(), 1)), shifted_1mm=float((w * nul).sum() / w.sum()), verdict='too few blocks' if len(D) < 6 else 'DEAD' if s < .02 or l < 3 else 'ALIVE' if half >= .5 else 'only in some blocks')
    F = sorted(glob.glob(O + '/cells/cells_*.npz'))
    if F: import e_verdict; o['E'] = e_verdict.table([dict(np.load(f)) for f in F], [dict(np.load(f'{W}/null_{f[-6:-4]}.npz')) for f in F])
    o = json.loads(json.dumps(o, default=lambda v: v.tolist() if hasattr(v, 'tolist') else str(v)).replace('NaN', 'null')); put(O + '/DE_summary.json', o); log('so far', len(J), 'blocks; D', o.get('D', {}).get('verdict'), 'E', o.get('E', {}).get('verdict'))

if __name__ == '__main__':
    os.makedirs(O, exist_ok=True); {'select': select, 'final': final, 'run': lambda: run(int(sys.argv[2]))}[sys.argv[1]]()
