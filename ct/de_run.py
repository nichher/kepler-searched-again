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
    for p in c:
        t = int(np.searchsorted(e, p[0], 'right') - 1)
        if len(pick[t]) >= 4 or any(np.abs(p - o).max() * 2.46 < 4 for g in pick for o in g): continue
        if (P.read(p * 32, p * 32 + 32) > 0).mean() < .98: continue
        pick[t].append(p)
        if min(map(len, pick)) >= 4: break
    order = [g[i] for i in range(4) for g in pick if i < len(g)]; os.makedirs(W, exist_ok=True); json.dump([[int(x) * N for x in p] for p in order], open(W + '/blocks.json', 'w')); put(O + '/DE_blocks.json', dict(candidates=len(c), with_ink=len(nz), chosen=len(order), per_height_third=[len(g) for g in pick])); log('blocks', len(order), 'of', len(c))

def one(a):
    i, lo = a; f = f'{O}/DE_B{i + 1:02d}.json'
    if os.path.exists(f): return
    try:
        t = time.time(); lo = np.array(lo); ct = Box(CT, 0).read(lo, lo + N); sur = Box(SUR, 0).read(lo, lo + N); ink = Box(INK, 0).read(lo // 2, lo // 2 + N // 2); td = time.time() - t; r, q = L.block(ct, sur, ink, seed=SEED + i, log=lambda *x: log(f'B{i + 1:02d}', *x)); r['seconds'] = [round(td), round(time.time() - t - td)]
        if q: np.savez(f'{W}/cells_{i + 1:02d}.npz', **q)
        put(f, r)
    except Exception as e: put(f, dict(failed=repr(e)[:400])); log('block', i + 1, 'FAILED', repr(e)[:400])

def run(n):
    import multiprocessing as mp
    B = json.load(open(W + '/blocks.json'))
    with mp.get_context('spawn').Pool(n, maxtasksperchild=1) as p:
        for _ in p.imap_unordered(one, list(enumerate(B)), 1): final()

def final():
    F = sorted(glob.glob(O + '/DE_B*.json')); J = {f[-8:-5]: json.load(open(f)) for f in F}; D = {k: v for k, v in J.items() if v.get('D')}; o = dict(blocks=len(J), skipped={k: v.get('skip') or v.get('failed') for k, v in J.items() if v.get('skip') or v.get('failed')}); r = np.random.default_rng(1)
    if D:
        w = np.array([v['D']['ink_voxels'] for v in D.values()], float); x = np.array([v['D']['off_face'] for v in D.values()]); lw = np.array([v['D']['length_width'] for v in D.values()]); m = w * x; nul = [np.mean([s['off_face'] for s in v['D_shift'] if s]) for v in D.values()]; b = [(lambda i: (w[i] * x[i]).sum() / w[i].sum())(r.integers(0, len(w), len(w))) for _ in range(2000)]
        g = lambda k: float((w * [v['D'].get(k, 0) for v in D.values()]).sum() / w.sum()); s = float((w * x).sum() / w.sum()); l = float(np.median(np.repeat(lw, np.maximum((1000 * m / max(m.sum(), 1)).astype(int), 0)))) if m.sum() else 0.; half = float((x >= .02).mean())
        o['D'] = dict(blocks=len(D), off_face=s, ci=np.quantile(b, [.025, .975]), length_width=l, blocks_over_2pct=half, hole=g('hole'), stroke_like=g('stroke_like'), off_face_on_papyrus=float(np.nansum(m * np.array([v['D'].get('off_face_on_papyrus', np.nan) for v in D.values()])) / max(m.sum(), 1)), shifted_1mm=float((w * nul).sum() / w.sum()), verdict='too few blocks' if len(D) < 6 else 'DEAD' if s < .02 or l < 3 else 'ALIVE' if half >= .5 else 'only in some blocks')
    C = [np.load(f) for f in sorted(glob.glob(W + '/cells_*.npz'))]
    if C:
        S, Q = np.concatenate([c['S'] for c in C], 1), np.concatenate([c['N'] for c in C], 1); d, e, k = L.pooled(S, Q); n0 = np.array([L.pooled(np.concatenate([c['nS'][i] for c in C], 1), np.concatenate([c['nN'][i] for c in C], 1))[0] for i in range(min(len(c['nS']) for c in C))]); p = [(1 + (np.abs(n0[:, j]) >= abs(d[j])).sum()) / (1 + np.isfinite(n0[:, j]).sum()) for j in range(len(d))]; i = L.NAMES.index
        E = dict(blocks=len(C), table={c: dict(ink_minus_bare=float(d[j]), error=float(e[j]), cells=int(k[j]), p=float(p[j]), shifted_sd=float(np.nanstd(n0[:, j]))) for j, c in enumerate(L.NAMES)}); T, eT = d[i('T')], e[i('T')]; bump = d[i('ink_next')] / d[i('ink_own')]; eb = e[i('ink_next')] / d[i('ink_own')]; E['second_bump_share'] = [float(bump), float(eb)]
        dent = abs(T) >= .5 and p[i('T')] <= .01 and abs(T) >= 4 * eT; copy = bump >= .01 and p[i('ink_next')] <= .01 and bump >= 4 * eb; sens = 3 * eT <= .5 and 3 * eb <= .01; ctl = abs(d[i('slab_behind')]) >= 4 * e[i('slab_behind')] and p[i('slab_behind')] <= .01
        E['verdict'] = 'too few blocks' if len(C) < 6 else 'VOID: the control behind the sheet moves too' if ctl and dent else 'ALIVE' + ' (dent)' * dent + ' (copy)' * copy if dent or copy else 'DEAD' if sens else 'NOT DECIDED: errors too large'
        SQ, NQ = np.concatenate([c['SQ'] for c in C], 1), np.concatenate([c['NQ'] for c in C], 1); a, b2, _ = L.pooled(SQ, NQ); z = len(L.ZF); E['profile'] = dict(from_own_face_um=L.ZF.tolist(), scan=[a[:z], b2[:z]], ink=[a[z:2 * z], b2[z:2 * z]], from_next_sheet_um=(np.arange(-4, 13) * 4.8).tolist(), scan_next=[a[2 * z:2 * z + 17], b2[2 * z:2 * z + 17]], ink_next=[a[2 * z + 17:], b2[2 * z + 17:]]); o['E'] = E
    o = json.loads(json.dumps(o, default=lambda v: v.tolist() if hasattr(v, 'tolist') else str(v)).replace('NaN', 'null')); put(O + '/DE_summary.json', o); log('so far', len(J), 'blocks; D', o.get('D', {}).get('verdict'), 'E', o.get('E', {}).get('verdict'))

if __name__ == '__main__':
    os.makedirs(O, exist_ok=True); {'select': select, 'final': final, 'run': lambda: run(int(sys.argv[2]))}[sys.argv[1]]()
