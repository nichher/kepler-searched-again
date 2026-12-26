"""Test C driver.  python c_run.py variants | slab [1|2|3] | measured | final   (folders by environment: CT_WORK, CT_OUT, CT_PROJ, CT_TOOL)"""
import os
for v in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import sys, json, time, glob, shutil, subprocess, resource
import numpy as np
from scipy import ndimage as nd
import zio, a_lib as L, a_run as A, sheet as S, c_lib as C
from box import Box
W, O = os.environ.get('CT_WORK', '/root/ctwork'), os.environ.get('CT_OUT', '/root/results'); PROJ = os.environ.get('CT_PROJ', '/root/proj'); TOOL = os.environ.get('CT_TOOL', '/root/build/vc_tomography_reconstruct')
LO, HI = -0.03, 0.145; SHAPE = (7057, 4196, 4196); PART = 256; PAD = 24; HALF = 26; END = float(os.environ.get('CT_END', '1e12')); C.WORKERS = max(1, os.cpu_count() // 2)
log = A.log
def put(name, d):
    p = f'{O}/{name}'; json.dump(d, open(p + '.tmp', 'w'), indent=1, default=lambda v: v.tolist() if hasattr(v, 'tolist') else str(v)); os.replace(p + '.tmp', p)

def ship_calibration():
    os.makedirs(W + '/cal', exist_ok=True)
    if not os.path.exists(W + '/cal/geometry.json'): shutil.copy(MEASURED, W + '/cal/geometry.json')

def keep_calibration():
    """the measured geometry goes into the results at once, so that no later run pays for it again; a geometry shipped with the job is used first"""
    if os.path.exists(W + '/cal/geometry.json') and not os.path.exists(O + '/calibration/geometry.json'):
        os.makedirs(O + '/calibration', exist_ok=True); shutil.copy(W + '/cal/geometry.json', O + '/calibration/geometry.json')
        for f in glob.glob(W + '/cal/**/*.json', recursive=True): shutil.copy(f, O + '/calibration/' + os.path.relpath(f, W + '/cal').replace('/', '_'))

SETTING = json.load(open(O + '/C_setting.json'))['sets'] if os.path.exists(O + '/C_setting.json') else {}   # chosen by `variants`, by the match with the published volume alone
MEASURED = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'geometry_measured.json')

def tool(tag, h0, h1, roi, sets=(), u8=False, heights=False, chunk=76, limit=7200):
    """one run of vc_tomography_reconstruct on the CPU; returns (array, view height of its first slice, lo)"""
    import tifffile; sets = dict(SETTING, **dict(sets)); bare = sets.get('mode') == 'legacy_reference'
    cmd = [TOOL, PROJ, '--device', 'cpu', '--cache_dir', W + '/cal', '--out_root', W + '/rec', '--tag', tag, '--overwrite', '--heights' if heights else '--z', str(h0), str(h1), '--chunk', str(chunk), '--format', 'tiff', '--roi', *map(str, roi)]
    if not bare: cmd += [
           '--set', 'filters=' + dict(sets).get('filters', 'paganin(delta_beta=1000)+unsharp(sigma=1.2,coeff=4)'), '--set', 'sharpness_weighting=off']
    for k, v in dict({} if bare else dict(grid_size=SHAPE[1]), **dict(sets)).items():
        if k != 'filters': cmd += ['--set', f'{k}={v}']
    cmd += ['--uint8_only', '--u8_window', str(LO), str(HI), '--reference_volume', W + '/mask.zarr', '--reference_scale', '1'] if u8 else ['--bbox', *map(str, roi)]
    t = time.time(); shutil.rmtree(f'{W}/rec/{tag}', ignore_errors=True); env = {k: v for k, v in os.environ.items() if not k.endswith('_NUM_THREADS')}; env['OMP_NUM_THREADS'] = str(os.cpu_count()); u0 = resource.getrusage(resource.RUSAGE_CHILDREN)   # a_run.py sets one thread for this process: the tool must not inherit that (first run: 1 core of 16)
    with open(f'{O}/logs/tool_{tag}.log', 'w') as f: r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, timeout=max(60, min(limit, END - time.time())), env=env)
    u1 = resource.getrusage(resource.RUSAGE_CHILDREN); tool.cores = (u1.ru_utime + u1.ru_stime - u0.ru_utime - u0.ru_stime) / max(time.time() - t, 1e-3); keep_calibration()
    if r.returncode: raise RuntimeError(f'{tag}: the tool ended with {r.returncode}: ' + open(f'{O}/logs/tool_{tag}.log').read()[-1500:])
    m = json.load(open(f'{W}/rec/{tag}/manifest.json')); F = sorted(glob.glob(f'{W}/rec/{tag}/{"uint8" if u8 else "float32"}/z*')); V = np.stack([tifffile.imread(p) for p in F]); shutil.rmtree(f'{W}/rec/{tag}'); log(tag, V.shape, '%.0f s, %.1f cores busy' % (time.time() - t, tool.cores))
    return V, m['view_heights'][0], m['view_heights'][0] - m['z'][0]

def write_group(Z):
    json.dump(dict(zarr_format=2), open(Z + '/.zgroup', 'w')); json.dump(dict(multiscales=[dict(version='0.4', name='/', axes=[dict(name=a, type='space') for a in 'zyx'], datasets=[dict(path=str(l), coordinateTransformations=[dict(type='scale', scale=[f] * 3), dict(type='translation', translation=[(f - 1) / 2] * 3)]) for l, f in ((0, 1.), (1, 4.))])]), open(Z + '/.zattrs', 'w'))

def level_meta(Z, l, sh): os.makedirs(f'{Z}/{l}'); json.dump(dict(zarr_format=2, shape=list(sh), chunks=[128] * 3, dtype='|u1', fill_value=0, order='C', filters=None, dimension_separator='/', compressor=None), open(f'{Z}/{l}/.zarray', 'w'))

def write_level(Z, L4):
    for c in np.ndindex(*[-(-s // 128) for s in L4.shape]):
        b = L4[tuple(slice(128 * a, 128 * a + 128) for a in c)]
        if b.any(): x = np.zeros((128,) * 3, np.uint8); x[tuple(slice(0, s) for s in b.shape)] = b; os.makedirs(f'{Z}/1/{c[0]}/{c[1]}', exist_ok=True); x.tofile(f'{Z}/1/{c[0]}/{c[1]}/{c[2]}')

# ------------------------------------------------------------------ labels on the 9 um grid (same steps as test A), mask, list of parts
def prep():
    cfg = A.SEG['P500']; P = S.SG; lab = sorted({k.split('.zarr/')[0] for k, _ in zio.ls(P + 'ink-labels/2.215um')}); I, Q = [zio.label2d([p for p in lab if p.endswith('/' + n)][0] + '.zarr', 2) > 127 for n in ('inklabels', 'supervision')]; I &= Q
    vf = zio.Vol(P + 'surface-volumes/' + cfg['fine'], 2); VF = vf.read(); Fm = A.valid(VF); Fi = A.depthmean(VF, cfg['pf']); del VF; h, w = [min(a, b) for a, b in zip(I.shape, Fm.shape)]; pad = lambda a: np.pad(a[:h, :w], ((0, Fm.shape[0] - h), (0, Fm.shape[1] - w))); I, Q = pad(I), pad(Q)
    T = zio.Vol(S.TEAM, 0).read(); Tm = A.valid(T); r = cfg['pc'] / (4 * cfg['pf']); near = L.warp(nd.binary_dilation(Q, iterations=60).astype(np.float32), np.array([[r, 0, 0], [0, r, 0.]]), Tm.shape) > .5
    M, nt, rms, info = L.align(A.depthmean(T, 9.362), Tm, Fi, Fm, r, near); log('align', nt, round(rms, 3))
    if nt < 12 or rms > 2: raise SystemExit('labels not aligned')
    ink, sup = [L.warp(a.astype(np.float32), M, Tm.shape) > .5 for a in (I, Q)]; use = nd.binary_dilation(sup, iterations=24)
    m, ok = S.load_mesh(); i, j = np.nonzero(use); p, n, g = S.flat(m, ok, i, j); i, j, p, n = i[g], j[g], p[g], n[g]; np.savez(W + '/prep.npz', ink=ink, sup=sup, i=i, j=j, p=p, n=n); np.save(W + '/team.npy', T[i, j])
    k = np.arange(0, len(p), 3); L4 = np.zeros(tuple(-(-s // 4) for s in SHAPE), bool)
    for d in range(-HALF, HALF + 1, 3): q = np.round((p[k] + d * n[k] - 1.5) / 4).astype(int); L4[tuple(q.T)] = True
    lo, hi = [np.array(f(np.nonzero(L4), 1)) for f in (np.min, np.max)]; sl = tuple(slice(max(a - 2, 0), b + 3) for a, b in zip(lo, hi)); L4[sl] = nd.binary_dilation(L4[sl], np.ones((3, 3, 3))); Z = W + '/mask.zarr'; shutil.rmtree(Z, ignore_errors=True)
    for l, sh in ((0, SHAPE), (1, L4.shape)): level_meta(Z, l, sh)
    write_group(Z); write_level(Z, L4); np.save(W + '/shell.npy', np.argwhere(L4).astype(np.int16))
    lo, hi = np.nonzero(L4.any((0, 2)))[0], np.nonzero(L4.any((0, 1)))[0]; roi = [max(4 * hi[0] - 4, 0), min(4 * hi[-1] + 8, SHAPE[2]), max(4 * lo[0] - 4, 0), min(4 * lo[-1] + 8, SHAPE[1])]; z = p[:, 0]; ik = ink[i, j]
    z0 = int(np.floor(z.min())); parts = [(a, min(a + PART, int(z.max()) + 1)) for a in range(z0, int(z.max()) + 1, PART)]; cnt = [int((ik & (z >= a) & (z < b)).sum()) for a, b in parts]; order = np.argsort(cnt)[::-1]
    e = np.arange(z0, int(z.max()) - 128, 8); s0 = int(e[np.argmax([(ik & (z >= a) & (z < a + 128)).sum() for a in e])]); k = (z >= s0) & (z < s0 + 128); cx, cy = int(np.median(p[k, 2])), int(np.median(p[k, 1])); slab = dict(z=[s0, s0 + 128], roi=[cx - 512, cx + 512, cy - 320, cy + 320]); more = []
    for t in (.15, .85):   # DEVIATIONS_CDE.md 2: two more heights
        a = int(np.quantile(z, t)) - 64; k = (z >= a) & (z < a + 128); x1, y1 = int(np.median(p[k, 2])), int(np.median(p[k, 1])); more.append(dict(z=[a, a + 128], roi=[x1 - 512, x1 + 512, y1 - 320, y1 + 320]))
    put('C_prep.json', dict(label_tiles=nt, label_spread_px=rms, pixels=len(p), parts=[list(parts[o]) for o in order], ink_px=[cnt[o] for o in order], roi=roi, slab=slab, more_slabs=more, mask_share=float(L4.mean()))); log('prep done', roi, slab, len(parts), 'parts')

def cubes(lo, hi, n, step): return np.array([[z, y, x] for z in range(lo[0], hi[0] - n + 1, step) for y in range(lo[1], hi[1] - n + 1, step) for x in range(lo[2], hi[2] - n + 1, step)], int)

def register(V, o, pub, po, cen, n, R):
    """shift field so that V[p + s(p) - o] ~ pub[p - po]; cen: cube centres in the published grid"""
    P, D, Q = [], [], []
    for c in cen:
        a = c - n // 2; t = a - po; f = a - R - o
        if (t < 0).any() or (t + n > pub.shape).any() or (f < 0).any() or (f + n + 2 * R > V.shape).any(): continue
        T = pub[tuple(slice(v, v + n) for v in t)].astype(np.float32); F = V[tuple(slice(v, v + n + 2 * R) for v in f)].astype(np.float32)
        if (T == 0).mean() > .02 or (F == 0).mean() > .02 or T.std() < 3: continue
        d, m, e = C.find_shift(F, T, R)
        if not e: P.append(c); D.append(d); Q.append(m)
    if len(P) < 8: raise RuntimeError(f'registration: only {len(P)} cubes')
    f, info = C.fit_shift(np.array(P, float), np.array(D), 1); info['match'] = np.quantile(Q, [.1, .5, .9]).round(4).tolist(); return f, info

def resample(V, o, f, lo, hi):
    """V at the published grid's voxels [lo, hi) (cubic; a half voxel costs under 0.0001 of the match on the published volume itself)"""
    g = np.stack(np.meshgrid(*[np.arange(a, b, dtype=np.float32) for a, b in zip(lo, hi)], indexing='ij'), -1); q = g + f(g.reshape(-1, 3)).reshape(g.shape) - np.asarray(o, np.float32); a = np.maximum(np.floor(q.min((0, 1, 2))).astype(int) - 8, 0); b = np.minimum(np.ceil(q.max((0, 1, 2))).astype(int) + 9, V.shape)
    if (q.min((0, 1, 2)) < 0).any() or (q.max((0, 1, 2)) > np.array(V.shape) - 1).any(): raise ValueError('outside')
    return nd.map_coordinates(V[tuple(slice(u, v) for u, v in zip(a, b))], np.moveaxis(q - a.astype(np.float32), -1, 0), order=3, mode='nearest', output=np.float32)

# ------------------------------------------------------------------ one slab, whole pictures: is the rebuild right? noise per detail size
def slab(num=1):
    num = int(num); NAME = 'C_slab.json' if num == 1 else f'C_slab{num}.json'
    J = json.load(open(O + '/C_prep.json')); J = J['slab'] if num == 1 else J['more_slabs'][num - 2]; z0, z1 = J['z']; roi = J['roi']; B = Box(S.PUB, 0); pub = B.read((z0, roi[2], roi[0]), (z1, roi[3], roi[1])); po = np.array([z0, roi[2], roi[0]]); lohi = lambda n: np.array([v for k in range(0, 128 - n + 1, 32 if n == 64 else 40) for v in cubes(po + [k, 0, 0], po + np.array([k + n, *pub.shape[1:]]), n, 60)]) + n // 2; d0 = np.array(json.load(open(O + '/C_setting.json'))['offset']); r = dict(setting=json.load(open(O + '/C_setting.json'))['name'])   # start from the place found for the chosen setting; checked again here
    for turn in (0, 1):   # whole-voxel place of the tool's grid in the published one (a wide search first, scan only)
        a0, a1 = z0 - 12 + d0[0], z1 + 12 + d0[0]; ALL, h0, lo = tool(f's{num}_all', a0, a1, roi); r['tool_first_slice'] = lo
        if turn: o = np.array([a0, roi[2], roi[0]]) - d0; break
        q = np.array(ALL.shape) // 2; RR = (120, 12, 12); est = []
        for dy in (-(ALL.shape[1] // 4), 0, ALL.shape[1] // 4):
            for dx in (-(ALL.shape[2] // 4), 0, ALL.shape[2] // 4):
                a = q + [0, dy, dx] - 32
                if (a < 12).any() or (a[1:] + 76 > ALL.shape[1:]).any(): continue
                g = np.array([a0, roi[2], roi[0]]) + a; g = g - d0; big = B.read(g - RR, g + 64 + np.array(RR)); big = np.where(big == 0, big[big > 0].mean() if (big > 0).any() else 0, big)
                if (big > 0).mean() > .5: est.append(C.coarse(big, ALL[tuple(slice(v, v + 64) for v in a)], RR))
        est = [e for e in est if e[1] > .4]; r['coarse'] = [[e[0].tolist(), round(e[1], 3)] for e in est]; log('coarse place', r['coarse'])
        if len(est) < 3: r['verdict'] = 'STOP'; r['why'] = 'the rebuilt slab is nowhere near the published one'; put(NAME, r); raise SystemExit(3)
        step = -np.round(np.median([e[0] for e in est], 0)).astype(int); o = np.array([a0, roi[2], roi[0]]) - d0 - step; d0 = d0 + step
        if abs(step[0]) <= 3: break
    r['offset'] = d0.tolist(); V = dict(ALL=ALL)
    if num == 1 and os.path.exists(W + '/shell.npy'): q = np.load(W + '/shell.npy') + np.round(d0 / 4).astype(int); L4 = np.zeros(tuple(-(-s // 4) for s in SHAPE), bool); q = q[((q >= 0) & (q < L4.shape)).all(1)]; L4[tuple(q.T)] = True; shutil.rmtree(W + '/mask.zarr/1/', ignore_errors=True); level_meta(W + '/mask.zarr', 1, L4.shape); write_level(W + '/mask.zarr', L4)
    f, info = register(ALL, o, pub, po, lohi(48), 48, 8); r['registration'] = info; log('registration', info);
    q = []; low = []; g = lambda a: nd.gaussian_filter(a.astype(np.float32), 40 / 9.362 / 2.355)
    for c in lohi(64):
        a = c - 32; s = pub[tuple(slice(v, v + 64) for v in a - po)]
        if s.shape != (64,) * 3 or (s == 0).mean() > .02: continue
        try: m = resample(ALL, o, f, a, a + 64)
        except Exception: continue
        q.append(C.ncc(m[6:-6, 6:-6, 6:-6], s[6:-6, 6:-6, 6:-6].astype(np.float32))); low.append(C.ncc(g(m)[8:-8, 8:-8, 8:-8], g(s)[8:-8, 8:-8, 8:-8]))
    r['against_published'] = dict(cubes=len(q), ncc_q10_q50=np.quantile(q, [.1, .5]).round(4).tolist() if q else None, ncc_over_40um_q50=float(np.median(low)) if q else None); md, lw = (np.median(q), np.median(low)) if len(q) >= 20 else (0, 0)
    r['verdict'] = 'PASS' if md >= .95 else 'SIMILAR' if md >= .90 and lw >= .97 else 'STOP'; r['bands_against_published'] = spectrum(match(ALL, o, f, pub, po, 64, 96)[2]); put(NAME, r); log('rebuild against published', r['against_published'], r['verdict'], r['bands_against_published'])
    if r['verdict'] == 'STOP': raise SystemExit(3)
    for k in (0, 1): V[f'H{k}'] = tool(f's{num}_h{k}', h0, h0 + len(ALL), roi, dict(angle_subset=f'{k}/2'), heights=True, chunk=152)[0]
    M = (V['H0'] + V['H1']) / 2; r['halves_mean_against_all'] = C.ncc(M, ALL); log('mean of halves against all', r['halves_mean_against_all'])
    if r['halves_mean_against_all'] < .99: r['verdict'] = 'STOP'; put(NAME, r); raise SystemExit(3)
    put(NAME, r); fsc(V, o, pub, po, f, r); put(NAME, r)
    if num > 1: r['done'] = True; put(NAME, r); return
    # is the noise that of counting rays? a quarter of the angles must then have twice the noise power of a half; streaks from too few angles have more
    Q = [tool(f's1_q{k}', h0, h0 + len(ALL), roi, dict(angle_subset=f'{k}/4'), heights=True, chunk=152)[0] for k in (0, 2)]; r['quarters_mean_against_half'] = C.ncc((Q[0] + Q[1]) / 2, V['H0']); r['quarter_noise_over_half_noise'] = noise_ratio(Q, [V['H0'], V['H1']], o, pub, po); put(NAME, r); log('quarters', r['quarters_mean_against_half']); del Q
    P1 = dict(filters='paganin(delta_beta=100)+unsharp(sigma=1.2,coeff=4)'); D = [tool(f's1_db100_h{k}', h0, h0 + len(ALL), roi, dict(P1, angle_subset=f'{k}/2'), heights=True, chunk=152)[0] for k in (0, 1)]; G = C.refilter(ALL, db=100); k = (slice(16, -16),) * 3; r['filter_afterwards_against_rebuilt'] = dict(delta_beta_100=C.ncc(((D[0] + D[1]) / 2)[k], G[k])); t = {}; fsc(dict(ALL=ALL, H0=D[0], H1=D[1]), o, pub, po, f, t, fine=False); r['fsc_rebuilt_with_delta_beta_100'] = {a: t['fsc'].get(a) for a in ('all_directions', 'crossing_um', 'noise_power', 'power')}; r['done'] = True; put(NAME, r)

VARIANTS = (   # frozen order (DEVIATIONS_CDE.md part 3). What the published volume's own record says: nabu, GHBP, recorded heights (its 7,057 slices fit them), slit map, no beam divergence known
    ('measured', {}, 16), ('recorded_pitch', dict(geometry='pitch'), 0), ('recorded_poses', dict(geometry='poses'), 0), ('recorded_poses_parallel', dict(geometry='poses', beam_divergence='false'), 0),
    ('recorded_poses_ghbp', dict(geometry='poses', beam_divergence='false', backprojector='ghbp'), 0), ('legacy', dict(mode='legacy_reference'), 0))   # 'legacy' cannot be halved: shown, never chosen

def geometries():
    """the measured geometry with the recorded pitch ('pitch'); and with every measured pose correction but the detector map and the axis column put to zero ('poses')"""
    for name in ('pitch', 'poses'):
        g = json.load(open(MEASURED)); p = g['parameters']; s = p['scans'][0]; s['axial_scale'] = 0.0
        if name == 'poses': p['roll'] = 0.0; p['stage'] = dict(height_once=[0.0, 0.0], axis_twice=[0.0, 0.0]); s['axis_slope'] = 0.0; s['stretch_height'] = {k: 0.0 for k in s['stretch_height']}; g['row_time']['seconds_per_row'] = 0.0; g['row_time']['frames_per_row'] = 0.0
        json.dump(g, open(f'{W}/geometry_{name}.json', 'w'))

def resolve(sets): return {k: (f'{W}/geometry_{v}.json' if k == 'geometry' else v) for k, v in sets.items()}

def place(V, a0, roi, d0, B, n=40, RR=(40, 6, 6)):
    """whole-voxel offset d with V[p + d - (a0, y0, x0)] ~ published[p]"""
    est = []; q = np.array(V.shape) // 2
    for dy in (-(V.shape[1] // 4), 0, V.shape[1] // 4):
        for dx in (-(V.shape[2] // 4), 0, V.shape[2] // 4):
            a = q + [0, dy, dx] - n // 2; g = np.array([a0, roi[2], roi[0]]) + a - d0; big = B.read(g - RR, g + n + np.array(RR)); big = np.where(big == 0, big[big > 0].mean() if (big > 0).any() else 0, big); est.append(C.coarse(big, V[tuple(slice(v, v + n) for v in a)], RR))
    good = [e for e in est if e[1] > .4]
    if len(good) < 3: raise RuntimeError('nowhere near the published volume: %s' % [round(e[1], 2) for e in est])
    return np.array(d0) - np.round(np.median([e[0] for e in good], 0)).astype(int)

def match(V, o, f, pub, po, n, step, edge=6):
    g = lambda a: nd.gaussian_filter(a.astype(np.float32), 40 / 9.362 / 2.355); q, low = [], []; F = C.FSC(n); e = (slice(edge, -edge),) * 3; e2 = (slice(8, -8),) * 3
    for c in cubes(po, po + np.array(pub.shape), n, step):
        s = pub[tuple(slice(v, v + n) for v in c - po)].astype(np.float32)
        if (s == 0).mean() > .02: continue
        try: m = resample(V, o, f, c, c + n)
        except ValueError: continue
        q.append(C.ncc(m[e], s[e])); low.append(C.ncc(g(m)[e2], g(s)[e2])); F.add('p', F.ft(m), F.ft(s))
    return q, low, F

def spectrum(F):
    """per band of detail: agreement (no filter can change it) and how much stronger the rebuild is there than the published volume, against detail over 75 um"""
    v = np.array(F.sum['p']).sum(0)[0]; k = np.arange(F.m + 1); d = np.where(k > 0, 2 * F.m * 9.362 / np.maximum(k, 1), 1e9); o = {}; ref = (d >= 75) & (d < 400); r0 = v[0][ref].sum() / v[1][ref].sum()
    for nm, a, b in (('over_75um', 75, 400), ('75-40um', 40, 75), ('40-25um', 25, 40), ('25-19um', 18.7, 25)): q = (d >= a) & (d < b); o[nm] = dict(agreement=float(v[2][q].sum() / np.sqrt(v[0][q].sum() * v[1][q].sum())), power_ratio=float(v[0][q].sum() / v[1][q].sum() / r0))
    return o

def variants():
    """a small box rebuilt in several settings; the one that matches the published volume best is used from here on. Scan against scan only"""
    global SETTING
    SETTING = {}; ship_calibration(); geometries(); J = json.load(open(O + '/C_prep.json'))['slab']; x0, x1, y0, y1 = J['roi']; cx, cy = (x0 + x1) // 2, (y0 + y1) // 2; roi = [cx - 224, cx + 224, cy - 192, cy + 192]; z0 = J['z'][0] + 40; n = 48; B = Box(S.PUB, 0); po = np.array([z0, roi[2] + 8, roi[0] + 8]); pub = B.read(po, (z0 + n, roi[3] - 8, roi[1] - 8)); R = {}
    for name, sets, off in VARIANTS:
        try:
            d = np.array([off, 0, 0])
            for turn in (0, 1):
                a0 = z0 - 6 + d[0]; V, h0, lo = tool(f'v_{name}', a0, a0 + n + 12, roi, resolve(sets), limit=600); o0 = np.array([a0, roi[2], roi[0]]); d2 = place(V, a0, roi, d, B); near = abs(d2[0] - d[0]) <= 2; d = d2
                if near: break
            o = o0 - d; f, info = register(V, o, pub, po, cubes(po, po + np.array(pub.shape), 32, 24) + 16, 32, 3); q, low, F = match(V, o, f, pub, po, 40 if n >= 40 else n, 32); R[name] = dict(offset=d.tolist(), registration=info, cubes=len(q), match_q10_q50=np.quantile(q, [.1, .5]).round(4).tolist(), over_40um=float(np.median(low)), bands=spectrum(F), lo=lo)
        except Exception as e: R[name] = dict(failed=repr(e)[-400:])
        put('C_variants.json', R); log('variant', name, R[name].get('match_q10_q50'), R[name].get('over_40um'), R[name].get('offset'), R[name].get('failed', '')[-200:])
    ok = [(R[a]['match_q10_q50'][1], a, s) for a, s, _ in VARIANTS if 'match_q10_q50' in R.get(a, {}) and a != 'legacy']
    if not ok: raise SystemExit('no variant could be compared')
    top = max(v[0] for v in ok); v, name, sets = next(x for x in ok if x[0] >= top - .003); put('C_setting.json', dict(name=name, sets=resolve(sets), offset=R[name]['offset'], match_small_box=v)); log('chosen', name, v)

def measured():
    """the same halves with the tool's own measured geometry, small box: does the noise share depend on the geometry?"""
    global SETTING
    if json.load(open(O + '/C_setting.json'))['name'] == 'measured' or 'offset' not in json.load(open(O + '/C_variants.json')).get('measured', {}): return
    SETTING = {}; J = json.load(open(O + '/C_prep.json'))['slab']; x0, x1, y0, y1 = J['roi']; cx, cy = (x0 + x1) // 2, (y0 + y1) // 2; roi = [cx - 224, cx + 224, cy - 192, cy + 192]; a0 = J['z'][0] + 34 + json.load(open(O + '/C_variants.json'))['measured']['offset'][0]; H = [tool(f'm_h{k}', a0, a0 + 60, roi, dict(angle_subset=f'{k}/2'), chunk=60)[0] for k in (0, 1)]; F = C.FSC(56); r = {}
    for c in cubes((2, 0, 0), H[0].shape, 56, 48): s = tuple(slice(v, v + 56) for v in c); F.add('papyrus', F.ft(H[0][s]), F.ft(H[1][s]))
    v = np.array(F.sum['papyrus']).mean(0)[0]; d = [None] + (2 * F.m * 9.362 / np.arange(1, F.m + 1)).round(2).tolist(); r = dict(cubes=len(F.sum['papyrus']), bands=bands(dict(detail_um=d, power=dict(papyrus=((v[0] + v[1] + 2 * v[2]) / 4).tolist()), noise_power=dict(papyrus=((v[0] + v[1] - 2 * v[2]) / 4).tolist())))); put('C_measured_geometry.json', r); log('measured geometry', {k: round(b['noise_share'], 4) for k, b in r['bands'].items()})

def papyrus_cubes(shape, o, pub, po, n):
    for c in cubes(o + [4, 0, 0], o + np.array(shape), n, 64):
        s = pub[tuple(slice(max(v, 0), max(v + n, 0)) for v in c - po)]; yield c, float((s > 0).mean()) if s.size else 0., tuple(slice(v, v + n) for v in c - o)

def noise_ratio(Q, H, o, pub, po, n=96):
    F = C.FSC(n)
    for c, pap, s in papyrus_cubes(Q[0].shape, o, pub, po, n):
        if pap > .95: d = F.ft(Q[0][s] - Q[1][s]); e = F.ft(H[0][s] - H[1][s]); F.add('n', d, e)
    if 'n' not in F.sum: return None
    v = np.array(F.sum['n']).sum(0)[0]; return (v[0] / v[1]).round(4).tolist()

def fsc(V, o, pub, po, f, r, n=96, fine=True):
    """correlation of the two halves per detail size: whole slab, inside the papyrus body, outside it; lower bound from the finer scan"""
    F = C.FSC(n); X = []; P = []
    for c, pap, s in papyrus_cubes(V['ALL'].shape, o, pub, po, n):
        A_, B_ = F.ft(V['H0'][s]), F.ft(V['H1'][s]); F.add('whole', A_, B_)
        if pap > .95: F.add('papyrus', A_, B_); P.append(c); X.append(np.hypot(*(c[1:] + n / 2 - 2097.6)))
        elif pap < .02: F.add('outside', A_, B_)
    fr = np.arange(F.m + 1) / (2 * F.m) / 9.362; r['fsc'] = dict(detail_um=[None] + (1 / fr[1:]).round(2).tolist(), cubes={k: len(v) for k, v in F.sum.items()})
    if not P: r['fsc']['skip'] = 'no papyrus cubes'; return
    for part, nm in enumerate(('all_directions', 'in_slice', 'along_axis')): c = F.curve('papyrus', part); b = F.boot('papyrus', part); r['fsc'][nm] = dict(halves=c.round(4).tolist(), signal_share_upper=C.full(c).round(4).tolist(), ci=np.quantile(C.full(b), [.025, .975], 0).round(4).tolist())
    for k in F.sum: v = np.array(F.sum[k]).mean(0)[0]; r['fsc'].setdefault('noise_power', {})[k] = ((v[0] + v[1] - 2 * v[2]) / 4).tolist(); r['fsc'].setdefault('power', {})[k] = ((v[0] + v[1] + 2 * v[2]) / 4).tolist()
    X = np.array(X); h = X > np.median(X); r['fsc']['near_far_from_axis'] = dict(radius_px=[float(X[~h].mean()), float(X[h].mean())], halves=[F.curve('papyrus', 0, np.flatnonzero(~h)).round(4).tolist(), F.curve('papyrus', 0, np.flatnonzero(h)).round(4).tolist()])
    c = F.curve('papyrus'); cr = {str(t): (lambda x: None if np.isnan(x) else float(1 / (x / (2 * F.m) / 9.362)))(C.crossing(c, t)) for t in (.5, .143)}; r['fsc']['crossing_um'] = cr
    r['fsc']['whole_slab_halves'] = F.curve('whole').round(4).tolist()
    if not fine: return
    try:   # the 2.215 um scan (own noise): correlation squared of ALL with it is a lower bound of the signal share
        T = json.loads(zio.get(S.P5 + 'transforms/20250526151718-to-20250820143440-r1/fit/transform.json'))['transformation_matrix']; T = np.vstack([np.array(T)[:3], [0, 0, 0, 1]]); inv = np.linalg.inv(T); R = Box(S.P5 + 'volumes/20250526151718-2.215um-0.4m-111keV-masked.zarr', 2); mt = []
        for c in P[::max(1, len(P) // 16)]:
            g = np.stack(np.meshgrid(*[np.arange(v - 12, v + n + 12, dtype=np.float64) for v in c], indexing='ij'), -1).reshape(-1, 3); g = g - f(g); x = (np.c_[g[:, ::-1], np.ones(len(g))] @ inv.T)[:, 2::-1]; x = (x + .5) / 4 - .5; lo, hi = np.floor(x.min(0)).astype(int) - 3, np.ceil(x.max(0)).astype(int) + 4; v = R.read(lo, hi); t = nd.map_coordinates(v.astype(np.float32), (x - lo).T.astype(np.float32), order=3, mode='constant', output=np.float32).reshape((n + 24,) * 3)
            if (t == 0).mean() > .05: continue
            s = tuple(slice(v, v + n) for v in c - o); d, m, e = C.find_shift(t, V['ALL'][s], 12)
            if e or m < .3: continue
            d2 = [d]; i = np.stack(np.meshgrid(*[np.arange(n) + 12 + q for q in d], indexing='ij')); t = nd.map_coordinates(t, i, order=3, mode='nearest', output=np.float32); F.add('fine', F.ft(V['ALL'][s]), F.ft(t)); mt.append(m)
        if len(mt) >= 4: c = F.curve('fine'); r['fsc']['signal_share_lower'] = (np.maximum(c, 0) ** 2).round(4).tolist(); r['fsc']['fine_scan'] = dict(cubes=len(mt), match=float(np.median(mt)))
        else: r['fsc']['fine_scan'] = dict(cubes=len(mt), skip='too few cubes matched')
    except Exception as e: r['fsc']['fine_scan'] = dict(skip=repr(e)[:200])
    log('halves agree down to', cr)

# ------------------------------------------------------------------ thin shell around the sheet, all labelled heights, two halves
def shell():
    J = json.load(open(O + '/C_prep.json')); D = np.load(W + '/prep.npz'); p, n = D['p'], D['n']; roi = J['roi']; B = Box(S.PUB, 0); sl = json.load(open(O + '/C_slab.json')); lo, d0 = sl['tool_first_slice'], sl['offset']; done = {}; ok_filters = json.load(open(O + '/C_slab.json')).get('filter_afterwards_against_rebuilt', {}).get('delta_beta_100', 0) >= .98
    os.makedirs(W + '/parts', exist_ok=True)
    for num, (a, b) in enumerate(J['parts'][:4]):   # DEVIATIONS_CDE.md 3
        f = f'{W}/parts/{num:02d}.npz'
        if os.path.exists(f): continue
        if time.time() > END - 900: log('no time for more parts'); break
        try:
            z0, z1 = max(a - PAD, 0), min(b + PAD, SHAPE[0] - 2); H = [tool(f'p{num:02d}_h{k}', z0 + lo + d0[0], z1 + lo + d0[0], roi, dict(angle_subset=f'{k}/2'), u8=True, heights=True, chunk=152)[0] for k in (0, 1)]; o = np.array([z0, roi[2] - d0[1], roi[0] - d0[2]]); po = np.array([z0, roi[2], roi[0]]); pub = B.read(po, (z1, roi[3], roi[1]), 32); k = np.flatnonzero((p[:, 0] >= a) & (p[:, 0] < b)); M = (H[0].astype(np.float32) + H[1]) / 2; M[(H[0] == 0) | (H[1] == 0)] = 0
            cen = np.round(p[k[np.random.default_rng(num).permutation(len(k))[:250]]]).astype(int); fs, info = register(M, o, pub, po, cen, 24, 5); out = {}
            for nm, V, sh in (('PUB', pub, None), ('H0', H[0], fs), ('H1', H[1], fs)): out[nm] = np.concatenate([S.sample(V, po if nm == 'PUB' else o, p[q], n[q], shift=sh) for q in np.array_split(k, max(1, len(k) // 100000))]).astype(np.float16)
            if ok_filters:
                hole = M == 0
                for nm, kw in C.FILTERS.items(): V = C.refilter(M, hole, **kw); out[nm] = np.concatenate([S.sample(V, o, p[q], n[q], shift=fs) for q in np.array_split(k, max(1, len(k) // 100000))]).astype(np.float32); del V
            m = np.isfinite(out['PUB']).all(1) & (out['PUB'] > 0).all(1) & (out['H0'] > 0).all(1) & (out['H1'] > 0).all(1); info['pixels'] = len(k); info['sample_match'] = float(np.median(S.ncc(out['PUB'][m].astype(np.float32), (out['H0'][m].astype(np.float32) + out['H1'][m]) / 2, 1))); np.savez(f + '.tmp.npz', k=k, **out); os.replace(f + '.tmp.npz', f); done[num] = info; put('C_shell.json', done); log('part', num, info)
        except Exception as e: log('part', num, 'FAILED', repr(e)[:600]); done[num] = dict(failed=repr(e)[:300]); put('C_shell.json', done)
        if num % 2 == 1:
            try: ink(quick=True)
            except Exception as e: log('quick table failed', repr(e)[:300])

def load(names):
    """samples of all finished parts: X[name] (points, depths), row = point index per flat pixel, classes"""
    D = np.load(W + '/prep.npz'); i, j = D['i'], D['j']; F = sorted(glob.glob(W + '/parts/??.npz')); G = [np.load(f) for f in F]; have = set.intersection(*[set(g.files) for g in G]) - {'k'}; k = np.concatenate([g['k'] for g in G]); get = lambda m: np.concatenate([g[m] for g in G]).astype(np.float32); X = {m: get(m) for m in ('PUB', 'H0', 'H1')}; ok = np.all([X[m] > 0 for m in X], (0, 2)); H, Wd = D['ink'].shape
    X['ALL'] = (X['H0'] + X['H1']) / 2; X['NOISE'] = (X['H0'] - X['H1']) / 2
    for m in C.FILTERS:
        if m in have and (names is None or m in names): X[m] = get(m)
    row = np.full((H, Wd), -1, np.int64); row[i[k[ok]], j[k[ok]]] = np.flatnonzero(ok); return X, row, D['ink'], D['sup'], k, ok, i, j, len(F)

def ink(quick=False):
    X, row, inkm, sup, k, ok, i, j, nf = load(None); H, Wd = inkm.shape; cls = L.classes(inkm, sup, 9.362); cls[row < 0] = 0; y, x, c = L.points(cls, 2); q = (c == 1) | (c == 2); y, x, c = y[q], x[q], c[q]; bl = 1870 / 9.362; nb = int(max(H, Wd) // bl) + 2; by, bx = (y // bl).astype(int), (x // bl).astype(int); R = dict(parts=nf, n_ink=int((c == 1).sum()), n_bare=int((c == 2).sum()))
    T = {m: v[row[y, x]] for m, v in X.items()}; p0 = L.profile(T['PUB'], c, by, bx, nb)
    if p0 is None: log('too few blocks yet'); return
    bc = L.block_corr(p0[3], nb)[0]
    if bc > .2 and L.profile(T['PUB'], c, by // 2, bx // 2, nb) is not None: by, bx = by // 2, bx // 2; R['blocks_doubled'] = True
    R['paired'] = C.paired(T, c, by, bx, nb, 'PUB'); team = np.load(W + '/team.npy', mmap_mode='r'); s = np.flatnonzero(ok)[::50]; R['own_sampling_against_team'] = float(np.median(S.ncc(X['PUB'][s], team[k[s]].astype(np.float32), 1)))
    b = c == 2; R['bare_spread'] = {m: T[m][b].std(0).round(3).tolist() for m in T}; z = R['paired']['z']; g = row >= 0; bare = g & ~nd.binary_dilation(inkm, iterations=10); im = lambda m: np.where(g, X[m][np.maximum(row, 0), z], 0); R['noise_share_after_averaging_px'] = C.noise_table(im('ALL'), im('NOISE'), grid=bare)
    if not quick:   # is the published profile alive at all? same false maps as test A
        rng = [np.random.default_rng([9, a]) for a in range(400)]; okm = row >= 0; mt = []
        for a, r in enumerate(rng):
            d = L.draw_false(r, 0 if a < 200 else 1 if a < 300 else 2, y, x, okm, 9.362)
            if d is None: continue
            y2, x2, m = d; f = 2 if R.get('blocks_doubled') else 1; p = L.profile(X['PUB'][row[y2[m], x2[m]]], c[m], (y2[m] // bl // f).astype(int), (x2[m] // bl // f).astype(int), nb)
            if p is not None: mt.append(float(np.abs(p[0] / p[1]).max()))
        t = R['paired']['max_t']['PUB']; R['false_maps'] = dict(n=len(mt), p=float((1 + sum(v >= t for v in mt)) / (1 + len(mt))), q95=float(np.quantile(mt, .95)) if mt else None)
    put('C_ink.json', R); log('ink table', nf, 'parts', R['paired']['numbers'], 't', {a: round(v, 2) for a, v in R['paired']['t'].items()})
    if quick: return
    final()

def bands(f, extra=None):
    """per band of detail: noise share of the power (upper bound of signal from the halves), signal share now and with 2 or 4 times the angles"""
    d = np.array(f['detail_um'][1:], float); P = np.array(f['power']['papyrus'][1:]); N = np.array(f['noise_power']['papyrus'][1:]); lw = np.array(f['signal_share_lower'][1:]) if 'signal_share_lower' in f else None; o = {}
    for nm, a, b in (('150-60um', 60, 150), ('60-40um', 40, 60), ('40-25um', 25, 40), ('25-19um', 18.7, 25)):
        q = (d >= a) & (d < b); n = float(N[q].sum() / P[q].sum()); s = max(1 - n, 1e-6); g = lambda m: m * s / (m * s + n); o[nm] = dict(noise_share=n, noise_share_at_most=None if lw is None else float(1 - (lw[q] * P[q]).sum() / P[q].sum()), signal_share_now=s, signal_share_double=g(2), signal_share_fourfold=g(4), likeness_to_truth_now_and_double=[s ** .5, g(2) ** .5])
        if extra: o[nm]['quarter_noise_over_half_noise'] = float((np.array(extra[1:])[q] * N[q]).sum() / N[q].sum())
    return o

def final():
    """the numbers of test C against the frozen limits, in words, and plots of averages"""
    rd = lambda f: json.load(open(f'{O}/{f}')) if os.path.exists(f'{O}/{f}') else {}; s, k, o = rd('C_slab.json'), rd('C_ink.json'), {}; o['rebuild'] = {a: s.get(a) for a in ('verdict', 'against_published', 'halves_mean_against_all', 'filter_afterwards_against_rebuilt', 'quarters_mean_against_half')}; f = s.get('fsc', {})
    if f.get('all_directions') and s.get('verdict') in ('PASS', 'SIMILAR'):
        bd = bands(f, s.get('quarter_noise_over_half_noise')); n = bd['40-25um']['noise_share']; o['noise'] = dict(bands=bd, halves_agree_down_to_um=f['crossing_um'], verdict='denoising can help fine detail (25-40 um)' if n > .30 else 'denoising cannot help: the detail is papyrus' if n < .10 else 'in between: at most a small gain')
        d = np.array(f['detail_um'][1:], float); w = 2 * np.pi * 9.362 / d; P, N = [np.array(f[a]['papyrus'][1:]) for a in ('power', 'noise_power')]; q = d <= 150; o['filters'] = {}
        for nm, kw in dict(published=dict(db=1000), **C.FILTERS).items():   # a round filter changes signal and noise of one detail size alike: only the mix over sizes changes
            g = np.mean([(C.response(w * np.sin(t), w * np.cos(t), **kw) / C.response(w * np.sin(t), w * np.cos(t), 1000)) ** 2 for t in np.linspace(0, np.pi / 2, 10)], 0); o['filters'][nm] = float((N * g)[q].sum() / (P * g)[q].sum())
        t = s.get('fsc_rebuilt_with_delta_beta_100') or {}
        if t.get('all_directions'): a, b = np.array(t['all_directions']['halves'][4:]), np.array(f['all_directions']['halves'][4:]); o['filters_check'] = dict(largest_change_of_correlation=float(np.abs(a - b).max()), noise_share_measured=float((np.array(t['noise_power']['papyrus'][1:])[q]).sum() / np.array(t['power']['papyrus'][1:])[q].sum()))
        o['other_heights'] = {}
        for num in (2, 3):
            x = rd(f'C_slab{num}.json')
            if x.get('fsc', {}).get('all_directions') and x.get('verdict') in ('PASS', 'SIMILAR'): o['other_heights'][str(num)] = dict(against_published=x['against_published'], crossing_um=x['fsc']['crossing_um'], noise_share={a: v['noise_share'] for a, v in bands(x['fsc']).items()})
    if k.get('paired'):
        q = k['paired']; m = q['numbers']; al = q['max_t']['PUB'] >= 4 and k.get('false_maps', {}).get('p', 1) <= .01; r = m['error_half_over_all']; e = m['noise_share_of_error'][0]; fl = {a: v for a, v in m.items() if a.endswith('_over_all') and a != 'PUB_over_all' and a != 'error_half_over_all'}; best = max(fl.items(), key=lambda v: v[1][0]) if fl else None
        o['ink'] = dict(parts=k['parts'], blocks=q['blocks'], published_effect_alive=al, max_t=q['max_t'], error_half_over_all=r, all_over_half=m['all_over_half'], noise_share_of_error=m['noise_share_of_error'], perfect_denoising_gains_at_most=float(1 / np.sqrt(max(1 - e, 1e-3))), noise_after_averaging=k['noise_share_after_averaging_px'], best_filter=best,
            verdict_noise='NOT USABLE: no ink effect in the published volume (as in test A), ratios mean nothing' if not al else 'papyrus pattern limits (kill met: under 1.15)' if r[0] < 1.15 else 'noise matters', verdict_filter='NOT USABLE' if not al else 'not run' if not best else 'a filter gains 1.3 or more' if best[1][0] >= 1.3 else 'no filter gives 1.3')
    put('C_summary.json', o)
    try: plots(f, k)
    except Exception as x: log('plots', repr(x)[:200])

def plots(f, k):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    if f.get('all_directions'):
        d = np.array(f['detail_um'][1:], float); fig, a = plt.subplots(figsize=(6, 4)); u = f['all_directions']; a.fill_between(1 / d, np.array(u['ci'][0])[1:], np.array(u['ci'][1])[1:], alpha=.3); a.plot(1 / d, u['signal_share_upper'][1:], label='two halves of the angles (upper bound)')
        if 'signal_share_lower' in f: a.plot(1 / d, f['signal_share_lower'][1:], label='against the 2.2 um scan (lower bound)')
        t = [150, 75, 50, 37, 30, 25, 22, 19]; a.set_xticks([1 / v for v in t], [str(v) for v in t]); a.set_xlim(0, 1 / 18.7); a.set_ylim(0, 1.02); a.set_xlabel('size of detail, one full wave (um)'); a.set_ylabel('share of the signal in the volume'); a.legend(frameon=False); fig.tight_layout(); fig.savefig(O + '/C_signal_share.png', dpi=130); plt.close(fig)
    if k.get('paired'):
        q = k['paired']; z = (np.arange(S.NZ) - 13.5) * 9.362; fig, a = plt.subplots(figsize=(6, 4))
        for m in ('PUB', 'ALL', 'H0', 'H1', 'NOISE'): a.errorbar(z, q['D'][m], q['SE'][m], label=m, lw=1, capsize=2)
        a.axhline(0, color='k', lw=.5); a.set_xlabel('depth through the sheet (um)'); a.set_ylabel('ink minus bare (grey levels)'); a.legend(frameon=False); fig.tight_layout(); fig.savefig(O + '/C_profile.png', dpi=130); plt.close(fig)

if __name__ == '__main__':
    os.makedirs(O + '/logs', exist_ok=True); os.makedirs(W + '/rec', exist_ok=True); dict(prep=prep, slab=slab, shell=shell, ink=ink, final=final, variants=variants, measured=measured)[sys.argv[1]](*sys.argv[2:])
