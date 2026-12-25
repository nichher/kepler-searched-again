"""Test A driver.  python a_run.py seg KEY WORKDIR OUTDIR   |   python a_run.py transfer WORKDIR OUTDIR (features are made again on the runner and never leave it)"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import sys, json, re, io, time, glob, zlib, multiprocessing as mp
import numpy as np
from scipy import ndimage as nd
import zio, a_lib as L

def seg(s, n, f, c, pf, pc, m=None): return dict(sample=s, name=n, fine=f, coarse=c, pf=pf, pc=pc, mid=m)
F39, C39 = '2.399um-0.22m-78keV-volume-20260102150214.zarr', '9.362um-1.2m-113keV-volume-20250728140407.zarr'
F41, C41 = '2.403um-0.22m-77keV-volume-20260319124803.zarr', '9.366um-1.2m-113keV-volume-20250821151531.zarr'
SEG = {'P500': seg('PHerc0500P2', '20250825181859--1', '2.215um-0.4m-111keV-volume-20250526151718.zarr', '9.362um-1.2m-113keV-volume-20250820143440.zarr', 2.215, 9.362,
                   ('4.317um-1.2m-111keV-volume-20250528085330.zarr', 4.317)),
       'P009': seg('PHerc0009B', '20250919125754-auto_grown_20250919055754487_inp_hr', '2.401um-0.35m-77keV-volume-20250820154339.zarr', '8.64um-1.2m-116keV-volume-20250521125136.zarr', 2.401, 8.64),
       'P814': seg('PHerc0814', '20260226000000-46527_2um_try2', '2.399um-0.22m-78keV-volume-20260309142202.zarr', '9.362um-1.2m-113keV-volume-20250804134230.zarr', 2.399, 9.362)}
for k, n in dict(w030='20250108000005-w030_2025010818', w035='20260317000000-w035_2026031718', w039='20260302000000-w039_2026030210', w040='20250831000000-w040_2025083102',
                 w041='20260108000000-w041_2026010816', w043='20260112000000-w043_2026011217', w044='20260115000000-w044_2026011522', w045='20260126000000-w045_2026012619').items():
    SEG['P139' + k] = seg('PHerc0139', n, F39, C39, 2.399, 9.362)
for k, n in dict(a='20260220213127-w00', b='20260220214732-auto_grown_20260220144552896', c='20260221022814-auto_grown_20260220174252405').items():
    SEG['P841' + k] = seg('PHerc0841', n, F41, C41, 2.403, 9.366)

T0 = time.time()
def log(*a): print('%6.0fs' % (time.time() - T0), *a, flush=True)
def rnd(a, n=4): return np.round(np.asarray(a, float), n).tolist()

def slab(V, fn, n=512): return np.concatenate([fn(V[i:i + n]) for i in range(0, len(V), n)])
def valid(V): return slab(V, lambda a: (a > 0).all(2))
def depthmean(V, z_um, half=56):
    mid = (V.shape[2] - 1) / 2; a, b = int(np.ceil(mid - half / z_um)), int(np.floor(mid + half / z_um)) + 1; return slab(V, lambda v: v[..., a:b].mean(2, dtype=np.float32))

G = {}   # shared with forked workers
def null_profile(a):
    kind, sd = a; rng = np.random.default_rng(sd); y, x, c = G['pts']; r = L.draw_false(rng, kind, y, x, G['ok'], G['px'])
    if r is None: return None
    y2, x2, k = r; C = L.cols(G['V'], y2[k], x2[k], G['shift'] if G['centred'] else None); q = G['q']
    p = L.profile(C, c[k], (y2[k] // q).astype(int), (x2[k] // q).astype(int), G['nb'])
    if p is None: return None
    t = p[0] / p[1]; return float(np.abs(t).max()), float(t[G['zpk']]), float(np.abs(p[0]).max())

def null_auc(a):
    kind, sd = a; rng = np.random.default_rng(10 ** 6 + sd); y, x, t = G['apts']; r = L.draw_false(rng, kind, y, x, G['ok'], G['px'])
    if r is None: return None
    y2, x2, k = r; y2, x2, t2 = y2[k], x2[k], t[k]; f, q = L.folds(y2, x2, G['px'], seed=sd); o = {}
    for m in ('SHAPE', 'BRIGHT', 'FULL'):
        s = L.cv(G['F'].get(y2, x2, m), t2, y2, x2, f, q); g = np.isfinite(s); o[m] = L.auc(s[g], t2[g])
    return o

def thin(n, m=10000): return np.sort(np.random.default_rng(3).permutation(n)[:m])

def pool(fn, jobs, n):
    if 'ALIEN_BOX' in os.environ: jobs = jobs[:4]
    with mp.get_context('fork').Pool(n) as p: return [r for r in p.imap_unordered(fn, jobs, 1) if r is not None]

def run_scan(tag, V, z_um, px_um, ink, sup, res, nnull, nnull_auc, ncpu, full=True, save=None, extra=None, featonly=False):
    """all of A2 and A3 for one scan"""
    ok = valid(V); cls = L.classes(ink, sup, px_um); cls[~ok] = 0; r = res[tag] = dict(z_um=z_um, px_um=px_um, depth=V.shape[2])
    y, x, c = L.points(cls, 2); k = (c == 1) | (c == 2); y, x, c = y[k], x[k], c[k]
    r['n_ink'], r['n_bare'] = int((c == 1).sum()), int((c == 2).sum()); r['ink_cm2'] = float((cls == 1).sum() * (px_um * 1e-4) ** 2)
    if r['n_ink'] < 500 or r['n_bare'] < 500: r['skip'] = 'too few pixels'; return
    q = 1870 / px_um; nb = int(max(V.shape[:2]) // q) + 2
    if not featonly: shift = L.centre_shift(V, ok, z_um, px_um)
    for ver in () if featonly else ('raw', 'centred'):
        C = L.cols(V, y, x, shift if ver == 'centred' else None); by, bx = (y // q).astype(int), (x // q).astype(int); p = L.profile(C, c, by, bx, nb)
        if p is None: r[ver] = None; continue
        D, se, nbk, rs = p; bc = L.block_corr(rs, nb); b2 = None; sg = C[c == 2].std(0); qq = q
        if bc[0] > .2:
            p2 = L.profile(C, c, by // 2, bx // 2, nb)
            if p2 is not None: b2 = bc; D, se, nbk, _ = p2; qq = 2 * q
        t = D / se; z = int(np.abs(t).argmax())
        o = r[ver] = dict(D=rnd(D), SE=rnd(se), sigma_bare=rnd(sg, 2), mean_ink=rnd(C[c == 1].mean(0), 2), mean_bare=rnd(C[c == 2].mean(0), 2), blocks=nbk, block_um=round(qq * px_um),
            block_corr=[round(bc[0], 3), bc[1]], max_abs_t=float(abs(t[z])), z_peak=z, z_peak_um=float((z - (V.shape[2] - 1) / 2) * z_um), effect_over_sigma=float(D[z] / sg[z]),
            limit_4SE_over_sigma=rnd(4 * se / sg))
        if nnull:
            G.update(V=V, ok=ok, px=px_um, pts=(y, x, c), shift=shift, centred=ver == 'centred', q=qq, nb=nb, zpk=z)
            jobs = [(0 if i < nnull // 2 else 1 if i < 3 * nnull // 4 else 2, i) for i in range(nnull)]; N = pool(null_profile, jobs, ncpu); m = np.array([a[0] for a in N])
            o['null'] = dict(n=len(m), p=float((1 + (m >= abs(t[z])).sum()) / (1 + len(m))), max_t_q50=float(np.median(m)), max_t_q95=float(np.quantile(m, .95)), max_t_q99=float(np.quantile(m, .99)), max_t_max=float(m.max()))
        log(tag, ver, 'blocks', nbk, 'max|t| %.2f at %.0f um, D/sigma %.3f' % (abs(t[z]), o['z_peak_um'], o['effect_over_sigma']), 'null', o.get('null'))
        del C
    if not full: return
    # ---- A3
    ya, xa, ca = L.points(cls, 4); core = ca != 3; rng = np.random.default_rng(5)
    if len(ya) > 40000: k = np.sort(rng.choice(len(ya), 40000, replace=False)); ya, xa, ca, core = ya[k], xa[k], ca[k], core[k]
    inkall = ink[ya, xa].astype(int); t = np.where(core, (ca == 1).astype(int), -1); thr = L.otsu(V, ok); F = L.Feat(V, thr, z_um); f, q4 = L.folds(ya, xa, px_um)
    r['air_threshold'] = thr; r['patch_n'] = [int((t == 1).sum()), int((t == 0).sum()), int((t == -1).sum())]
    S = {}
    if featonly: np.savez(save, t=t[core], b=((ya // q).astype(int) * nb + (xa // q).astype(int))[core], **{m: F.get(ya, xa, m)[core].astype(np.float16) for m in ('BRIGHT', 'SHAPE', 'FULL')}); return
    for m in ('BRIGHT', 'SHAPE', 'BOTH', 'FULL', 'COL3', 'COL15', 'SHAPE-10', 'SHAPE+10'):
        X = F.get(ya, xa, m); S[m] = L.cv(X, t, ya, xa, f, q4)
        if m in ('FULL', 'SHAPE'):
            from sklearn.ensemble import HistGradientBoostingClassifier as H
            S[m + '_trees'] = L.cv(X, t, ya, xa, f, q4, fit=lambda A, b: H(random_state=0, max_iter=60, max_leaf_nodes=15).fit(A[thin(len(A))], b[thin(len(A))]), app=lambda h, A: h.decision_function(A))
        log(tag, m, 'done')
    if extra is not None:
        for n, im in extra.items(): S[n] = im[ya, xa].astype(float)
    good = np.all([np.isfinite(s) for s in S.values()], 0); g = good & core; bid = (ya // q).astype(int) * nb + (xa // q).astype(int)
    B = L.boot({n: s[g] for n, s in S.items()}, t[g], bid[g], np.random.default_rng(6)); ci = lambda v: rnd(np.quantile(v, [.025, .975]))
    r['auc'] = {n: dict(auc=round(L.auc(s[g], t[g]), 4), ci=ci(B[n]), auc_all_supervised=round(L.auc(s[good], inkall[good]), 4)) for n, s in S.items()}
    r['auc_diff'] = {f'{a}-{b}': dict(d=round(r['auc'][a]['auc'] - r['auc'][b]['auc'], 4), ci=ci(B[a] - B[b])) for a, b in (('FULL', 'COL15'), ('FULL', 'COL3'), ('SHAPE', 'BRIGHT'), ('BOTH', 'BRIGHT'), ('BOTH', 'SHAPE'), ('FULL', 'BOTH'))}
    if nnull_auc:
        G.update(V=V, ok=ok, px=px_um, apts=(ya[core], xa[core], t[core]), F=F); N = pool(null_auc, [(i % 3, i) for i in range(nnull_auc)], ncpu)
        r['auc_null'] = {m: dict(n=len(N), mean=round(float(np.mean([a[m] for a in N])), 4), sd=round(float(np.std([a[m] for a in N])), 4), q95=round(float(np.quantile([a[m] for a in N], .95)), 4)) for m in ('SHAPE', 'BRIGHT', 'FULL')}
    log(tag, 'AUC', {n: (a['auc'], a['ci']) for n, a in r['auc'].items()}, 'null95', {m: a['q95'] for m, a in r.get('auc_null', {}).items()})

def netmaps(cfg, A, shape, fine_shape, coarse_shape):
    """team network pictures (ds8) on the coarse grid. They are read to compute AUC only and are never written out."""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None; P = f"{cfg['sample']}/segments/{cfg['name']}/ink-detection/downsampled/"; out = {}
    for k, _ in zio.ls(P):
        n = k.split('/')[-1]; fine = f"{cfg['pf']}um" in n; coarse = f"{cfg['pc']}um" in n
        if not (fine or coarse): continue
        a = np.asarray(Image.open(io.BytesIO(zio.get(k))).convert('L')).astype(np.float32); H, W = fine_shape if fine else coarse_shape; ry, rx = a.shape[0] / H, a.shape[1] / W
        B = np.array([[ry, 0, (ry - 1) / 2], [0, rx, (rx - 1) / 2], [0, 0, 1]]) @ np.vstack([A if fine else np.eye(3)[:2], [0, 0, 1]]); m = re.search(r'-(20\d{12}-[A-Za-z0-9_\-]+?)-tile', n)
        out[('NET_fine:' if fine else 'NET_9um:') + (m[1] if m else n)[-60:]] = L.warp(a, B[:2], shape)
    return out

def do_seg(key, work, outd, featonly=False):
    cfg = SEG[key]; P = f"{cfg['sample']}/segments/{cfg['name']}/"; ncpu = os.cpu_count(); prim = key == 'P500'; res = dict(key=key, **{k: cfg[k] for k in ('sample', 'name', 'coarse', 'fine')})
    lab = sorted({k.split('.zarr/')[0] for k, _ in zio.ls(P + f"ink-labels/{cfg['pf']}um")}); res['labels'] = lab
    I, S = [zio.label2d([p for p in lab if p.endswith('/' + n)][0] + '.zarr', 2) > 127 for n in ('inklabels', 'supervision')]; I &= S; res['ink_px'], res['sup_px'] = int(I.sum()), int(S.sum()); log(key, 'labels', I.shape, res['ink_px'], res['sup_px'])
    vf = zio.Vol(P + 'surface-volumes/' + cfg['fine'], 2); pf4 = 4 * cfg['pf']; cy, cx = vf.ch[1:]; want = np.zeros((-(-vf.shape[1] // cy), -(-vf.shape[2] // cx)), bool)
    yy, xx = np.nonzero(S); want[yy // cy, xx // cx] = True; want = np.ones_like(want) if prim and not featonly else nd.binary_dilation(want, np.ones((3, 3)))
    box = [float(v) for v in os.environ['ALIEN_BOX'].split(',')] if 'ALIEN_BOX' in os.environ else None   # plumbing test only: y0,y1,x0,x1 as shares
    def crop(shape, ch):
        n, m = -(-shape[1] // ch[1]), -(-shape[2] // ch[2]); w = np.ones((n, m), bool)
        if box: a = (np.arange(n) + .5) / n; b = (np.arange(m) + .5) / m; w = ((a > box[0]) & (a < box[1]))[:, None] & ((b > box[2]) & (b < box[3]))[None]
        return w
    want &= crop(vf.shape, vf.ch)
    VF = vf.read(want); log('fine read, chunks', vf.got, VF.shape); Fm = valid(VF); Fi = depthmean(VF, cfg['pf']); h, w = [min(a, b) for a, b in zip(I.shape, Fm.shape)]; pad = lambda a: np.pad(a[:h, :w], ((0, Fm.shape[0] - h), (0, Fm.shape[1] - w)))
    I, S = pad(I), pad(S)
    vc = zio.Vol(P + 'surface-volumes/' + cfg['coarse'], 0); VC = vc.read(crop(vc.shape, vc.ch)); log('coarse read, chunks', vc.got, VC.shape)
    scans = [('coarse', VC, cfg['pc'], cfg['pc'])]
    if cfg['mid'] and not featonly: vm = zio.Vol(P + 'surface-volumes/' + cfg['mid'][0], 1); scans.append(('mid', vm.read(), cfg['mid'][1], 2 * cfg['mid'][1])); log('mid read', vm.got)
    if featonly: pass
    elif prim: run_scan('fine', VF, cfg['pf'], pf4, I, S, res, 200, 0, ncpu)
    else: run_scan('fine', VF, cfg['pf'], pf4, I, S, res, 0, 0, ncpu, full=False)
    fs = [json.loads(zio.get(f'{vf.p}/0/.zarray'))['shape'][1:], vc.shape[1:]]
    if not prim: del VF
    for tag, V, z_um, px in scans:
        rat = px / pf4; Tm = valid(V); near = L.warp(nd.binary_dilation(S, iterations=60).astype(np.float32), np.array([[rat, 0, 0], [0, rat, 0.]]), Tm.shape) > .5
        A, nt, rms, info = L.align(depthmean(V, z_um), Tm, Fi, Fm, rat, near); res['align_' + tag] = dict(matrix=rnd(A, 5), tiles=nt, rms_px=round(rms, 3), rounds=rnd(info, 3) if info else []); log('align', tag, res['align_' + tag])
        if nt < 12 or rms > 2: res[tag] = dict(skip='not aligned'); continue
        ink, sup = [L.warp(a.astype(np.float32), A, Tm.shape) > .5 for a in (I, S)]; ex = None
        if tag == 'coarse' and not featonly:
            try: ex = netmaps(cfg, np.vstack([np.c_[np.eye(2) * 4, [1.5, 1.5]], [0, 0, 1]]) [:2] @ np.vstack([A, [0, 0, 1]]), Tm.shape, *fs)
            except Exception as e: log('network pictures failed', repr(e)[:200])
        run_scan(tag, V, z_um, px, ink, sup, res, 400 if tag == 'coarse' or prim else 0, 100 if prim else 30, ncpu, save=f'{work}/feat_{key}.npz' if featonly else None, extra=ex, featonly=featonly)
        if featonly: return
        json.dump(res, open(f'{outd}/A_{key}.json', 'w'), indent=1)
    if featonly: return
    json.dump(res, open(f'{outd}/A_{key}.json', 'w'), indent=1); log(key, 'finished')

def transfer(work, outd):
    D = {}
    for f in sorted(glob.glob(f'{work}/feat_*.npz')): D[f.split('feat_')[1][:-4]] = {k: v for k, v in np.load(f).items()}
    def prep(d, m, flip=False):
        X = d[m].astype(np.float32)
        if m != 'BRIGHT':
            X = X.reshape(len(X), 25, -1); a = (X.shape[2] - 28) // 2; X = X[:, :, a:a + 28]; X = (X[:, :, ::-1] if flip else X).reshape(len(X), -1)
        return (X - X.mean(0)) / (X.std(0) + 1e-6)
    out = {}; sam = {k: SEG[k]['sample'] for k in D}
    for s in sorted(set(sam.values())):
        tr = [k for k in D if sam[k] != s]; te = [k for k in D if sam[k] == s]
        if not tr: continue
        for m in ('FULL', 'SHAPE', 'BRIGHT'):
            # each training scroll gets equal weight through an equal number of rows
            R = np.random.default_rng(1); XS, TS = [], []
            for g in sorted({sam[k] for k in tr}):
                X = np.concatenate([prep(D[k], m) for k in tr if sam[k] == g]); t = np.concatenate([D[k]['t'] for k in tr if sam[k] == g]); i = R.choice(len(X), 20000); XS.append(X[i]); TS.append(t[i])
            w = L.lda(np.concatenate(XS), np.concatenate(TS))
            for k in te:
                t = D[k]['t']; o = out.setdefault(k, {})
                for fl in (False, True):
                    sc = L.apply(w, prep(D[k], m, fl)); B = L.boot({'a': sc}, t, D[k]['b'], np.random.default_rng(2), 200)['a']; o[m + ('_turned' if fl else '')] = [round(L.auc(sc, t), 4)] + rnd(np.nanquantile(B, [.025, .975]))
        log('transfer to', s, {k: out[k] for k in te})
    json.dump(out, open(f'{outd}/A_transfer.json', 'w'), indent=1)

if __name__ == '__main__':
    if sys.argv[1] == 'seg': do_seg(*sys.argv[2:5])
    elif sys.argv[1] == 'transfer':
        for k in SEG:
            try: do_seg(k, sys.argv[2], sys.argv[3], featonly=True)
            except Exception as e: log(k, 'FAILED', repr(e)[:300])
        transfer(*sys.argv[2:4])
    elif sys.argv[1] == 'keys': print(' '.join(SEG))
