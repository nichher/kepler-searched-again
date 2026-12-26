"""job.py run NAME OUTDIR | summary INDIR OUTDIR. Public output: counts and percentages only, no positions, no pictures, no ink, no text."""
import os, sys, io, json, time, struct, zipfile, threading, numpy as np, tifffile, urllib3
from concurrent.futures import ThreadPoolExecutor
from sheet_lib import *
S3 = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'; HF = 'https://huggingface.co/datasets/'; GI = 'https://github.com/Ahggggg/spiral-tracks-four-scrolls/releases/download/v1/%s_proof_fit-flat-mesh-snap.zip'
ROD = HF + 'rodriguescarson/eligible-scroll-spiral-fits/resolve/main/2026-09-15_%s/meshes/fitted/w%03d/%s.tif'
V9 = '9.362um-1.2m-113keV'; V8 = '8.640um-1.2m-116keV'
J = {'PHerc1545': dict(kind='gilman', vol='20250821151648', set=V9, hx=1), 'PHerc1218': dict(kind='gilman', vol='20250521120456', set=V8, hx=1), 'PHerc1203': dict(kind='gilman', vol='20250820131727', set=V9, hx=1),
     'PHerc0846B': dict(kind='gilman', vol='20250804142305', set=V9, hx=0), 'PHerc0191': dict(kind='rod', run='PHerc0191_slice-11600-12400_0-patch_w90', vol='20250821151635', set=V9, hx=1), 'PHerc0826': dict(kind='rod', run='PHerc0826_slice-8928-9728_0-patch', vol='20250821151701', set=V9, hx=1),
     'human1447': dict(kind='h1447', sc='PHerc1447', vol='20250521151220', set=V8, hx=1), 'human0139': dict(kind='h0139', sc='PHerc0139', vol='20250728140407', set=V9, hx=0)}
MAIN = ['PHerc1545', 'PHerc1218', 'PHerc1203']; T0 = time.time(); HTTP = urllib3.PoolManager(num_pools=8, maxsize=40, retries=False, timeout=urllib3.Timeout(connect=20, read=90))
def say(*a): print('%6.0f s' % (time.time() - T0), *a, flush=True)
def raw(u, rng):
    """one request; the link is followed by hand, so that the byte range survives"""
    for _ in range(6):
        r = HTTP.request('GET', u, headers={'Range': 'bytes=%d-%d' % rng} if rng else {}, redirect=False)
        if r.status not in (301, 302, 303, 307, 308): return r
        v = r.headers['location']; u = v if v.startswith('http') else '/'.join(u.split('/')[:3]) + v
    raise RuntimeError('too many redirects')
def get(u, rng=None, ok404=False, tries=9):
    for t in range(tries):
        wait = 0
        try:
            r = raw(u, rng)
            if r.status == 404 and ok404: return None
            if r.status in (200, 206) and (not rng or len(r.data) == rng[1] - rng[0] + 1): return r.data
            err = 'HTTP %d' % r.status; wait = min(60, float(r.headers.get('retry-after') or 0))
        except Exception as e: err = type(e).__name__
        time.sleep(wait + min(30, 1.7 ** t))
    raise RuntimeError('download failed: ' + err)
class Remote(io.RawIOBase):
    def __init__(s, u): r = raw(u, (0, 0)); s.u = u; s.n = int(r.headers['content-range'].split('/')[1]); s.p = 0
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0): s.p = o if w == 0 else s.p + o if w == 1 else s.n + o; return s.p
    def readinto(s, b):
        k = min(len(b), s.n - s.p)
        if k <= 0: return 0
        b[:k] = get(s.u, (s.p, s.p + k - 1)); s.p += k; return k
tif = lambda b: tifffile.imread(io.BytesIO(b)).astype(np.float32)
def grid(a): P = np.stack(a, -1); P[~(P[..., 2] > 0)] = np.nan; return P
def meshes(name):
    c = J[name]
    if c['kind'] == 'gilman':
        z = zipfile.ZipFile(io.BufferedReader(Remote(GI % name), 1 << 21)); F = {}
        for n in z.namelist():
            p = n.split('/')
            if len(p) > 3 and '/meshes/fitted_' in n and n.endswith('.tif') and 'spliced' not in p[-2]: F.setdefault(int(p[-2][1:4]), {})[p[-1][0]] = tif(z.read(n))
        return [grid([F[w][k] for k in 'xyz']) for w in sorted(F)]
    if c['kind'] == 'rod':
        with ThreadPoolExecutor(6) as ex: B = list(ex.map(lambda q: get(ROD % (c['run'], q[0], q[1]), ok404=True), [(w, k) for w in range(90) for k in 'xyz']))
        return [grid([tif(b) for b in B[3 * w:3 * w + 3]]) for w in range(90) if all(B[3 * w:3 * w + 3])]
    if c['kind'] == 'h1447': return [grid([tif(get(HF + 'YoussefMoNader/ink-8um-pherc1447-surfaces/resolve/main/%s/tifxyz/%s.tif' % (w, k)))[::3, ::3] for k in 'xyz']) for w in ('w058', 'w060', 'w062')]
    out = []
    for s in ('20260108000000-w041_2026010816', '20260206000000-w042_2026020613', '20260112000000-w043_2026011217', '20260115000000-w044_2026011522', '20260126000000-w045_2026012619', '20260325000000-w046_20260325', '20260206000001-w047_2026020613', '20260219000001-w048_2026021912'):
        out.append(grid([tif(get(S3 + 'PHerc0139/segments/%s/mesh/%s-on-20250728140407-9.362um.tifxyz/%s.tif' % (s, s.split('-')[0], k))) for k in 'xyz']))
    return out
# ---------- the scan
def profiles(name, X, N, only=None):
    c = J[name]; sc = c.get('sc', name); vol = S3 + '%s/volumes/%s-%s-masked.zarr/0/' % (sc, c['vol'], c['set']); m = json.loads(get(vol + '.zarray')); assert m['compressor'] is None and m['chunks'] == [128] * 3 and m['dtype'] == '|u1' and m['order'] == 'C'
    sh = m['shape']; I = np.zeros((len(X), 2 * K + 1), np.uint8); got = 0; miss = 0
    for cz in range(max(0, int(X[:, 2].min() - K) >> 7), min(sh[0] - 1, int(X[:, 2].max() + K)) // 128 + 1):
        if only is not None and cz not in only: continue
        q = [i for i in sorted(needed(X, N, cz)) if i[0] * 128 < sh[1] and i[1] * 128 < sh[2]]
        if not q: continue
        C = np.zeros((len(q), 128, 128, 128), np.uint8); slot = np.full((-(-sh[1] // 128), -(-sh[2] // 128)), -1, np.int32)
        def one(i):
            b = get(vol + '%d/%d/%d' % (cz, *q[i]), ok404=True)
            if b is None: return 0
            C[i] = np.frombuffer(b, np.uint8).reshape(128, 128, 128); slot[q[i]] = i; return 1
        with ThreadPoolExecutor(32) as ex: k = sum(ex.map(one, range(len(q))))
        got += k; miss += len(q) - k; sample_layer(X, N, I, slot, C, cz); say(name, 'scan layer', cz, 'chunks', k, 'of', len(q)); del C
    return I
# ---------- HerculeX points of the band
def herculex(name, lo, hi):
    c = J[name]; sc = c.get('sc', name); b = HF + 'broekzak/herculex_sheets/resolve/main/%s/%s-hxm7-%s/tifxyz/' % (sc, sc, c['vol']); h = get(b + 'z.tif', (0, 4095)); assert h[:2] == b'II'
    big = h[2] == 43; o = struct.unpack('<Q', h[8:16])[0] if big else struct.unpack('<I', h[4:8])[0]
    if o > 3000: h = get(b + 'z.tif', (o, o + 1000)); o = 0
    n = struct.unpack('<Q', h[o:o + 8])[0] if big else struct.unpack('<H', h[o:o + 2])[0]; p, z = (o + 8, 20) if big else (o + 2, 12); T = {}
    for i in range(n):
        e = h[p + z * i:p + z * (i + 1)]; t, ty = struct.unpack('<HH', e[:4]); T[t] = struct.unpack({3: '<H', 4: '<I', 16: '<Q'}.get(ty, '<I'), e[12 if big else 8:][:{3: 2, 4: 4, 16: 8}.get(ty, 4)])[0]
    W, H, O = T[256], T[257], T[273]; assert T[258] == 32 and T[259] == 1 and T[279] == 4 * W * H
    def rows(k, r0, r1): return np.frombuffer(get(b + k + '.tif', (O + 4 * W * r0, O + 4 * W * r1 - 1)), '<f4').reshape(r1 - r0, W)
    pr = list(range(0, H, 48))
    def probe(r): v = rows('z', r, r + 1)[0]; v = v[v > 0]; return bool(len(v)) and (np.percentile(v, .2) < hi + 50) and (np.percentile(v, 99.8) > lo - 50)
    with ThreadPoolExecutor(6) as ex: g = list(ex.map(probe, pr))
    k = np.nonzero(g)[0]; r0, r1 = max(0, pr[k[0]] - 96), min(H, pr[k[-1]] + 97); say(name, 'HerculeX rows', r1 - r0, 'of', H); nb_ = max(1, int(48e6 // (4 * W)))
    def block(r):
        e = min(r + nb_, r1); zz = rows('z', r, e); i, j = np.nonzero((zz > lo - 50) & (zz < hi + 50)); x, y = rows('x', r, e)[i, j], rows('y', r, e)[i, j]; g = (x > 0) & (y > 0); return np.stack([x[g], y[g], zz[i, j][g]], 1), (i[g] + r).astype(np.int32), j[g].astype(np.int32)
    with ThreadPoolExecutor(5) as ex: P = list(ex.map(block, range(r0, r1, nb_)))
    X = np.concatenate([p[0] for p in P]); r = np.concatenate([p[1] for p in P]); cc = np.concatenate([p[2] for p in P]); say(name, 'HerculeX points in the band', len(X)); return Cloud(X, r, cc)
# ---------- one set of lines
def groups(off, target=250000):
    """cut the lines into batches of neighbouring lines"""
    g = [0]
    for i in range(1, len(off)):
        if off[i] - off[g[-1]] >= target or i == len(off) - 1: g.append(i)
    return list(zip(g, g[1:]))
def judge(X, N, off, I, cl, vox, thr, shift=None, base=None):
    """runs both judges. shift: per node displacement of the surface along its normal (planted errors). Returns evidence, events, details"""
    mm = lambda a: max(1, int(round(a / (STEP * vox)))); n = off[-1]; E = np.zeros((2, n), bool); Jm = np.zeros((2, n), bool); S = np.full((2, n), np.nan, np.float32); D = np.full((2, n), np.nan, np.float32); med = None
    for a, b in groups(off):
        p, q = off[a], off[b]; o = off[a:b + 1] - p
        for j in range(2):
            if j == 0:
                if I is None: continue
                nd, lab, d, med, _ = bands(I[p:q], o, *thr['ct'], hi=thr['hi'])
            else:
                if cl is None: continue
                if base is not None: nd, lab, d = base[(a, b)]
                else: nd, lab, d = crossings(X[p:q], N[p:q], cl, 14.0)
                if shift is None: judge.cache[(a, b)] = (nd, lab, d)
            if not len(nd): continue
            s, _ = spacing_hx(nd, d, q - p); s = np.where(np.isfinite(s), s, 14.0).astype(np.float32); S[j, p:q] = s
            if shift is not None:
                d = d - shift[p:q][nd]; g = np.abs(d) <= 40; nd, lab, d = nd[g], lab[g], d[g]
                if not len(nd): continue
            w = np.lexsort((d, nd)); nd, lab, d = nd[w], lab[w], d[w].astype(np.float32); pos, ev = follow_all(nd, lab, d, s, o, mm(1), mm(.5)); ev = drop_short(ev, o, mm(.5)); E[j, p:q] = ev > 0; Jm[j, p:q] = events(pos, ev, s, o, mm(1), mm(.5), mm(3)) > 0
            
            dd = np.abs(d); k = np.lexsort((dd, nd)); u, i0 = np.unique(nd[k], return_index=True); D[j, p:q] = np.nan; D[j, p + u] = d[k][i0]
    return E, Jm, S, D
judge.cache = {}
def rates(off, E, Jm, vox):
    out = {}
    for j, k in enumerate(('CT', 'HX')):
        L = E[j].sum() * STEP * vox
        if L > 0: out[k] = dict(evidence_pct=round(100 * float(E[j].mean()), 1), metres=round(float(L) / 1000, 2), switches_per_100mm=round(float(Jm[j].sum() / L * 100), 2))
    L = E.any(0).sum() * STEP * vox; out['any'] = dict(evidence_pct=round(100 * float(E.any(0).mean()), 1), metres=round(float(L) / 1000, 2), switches_per_100mm=round(float(Jm.any(0).sum() / max(L, 1e-9) * 100), 2))
    b = E[0] & E[1]
    if b.any():                                            # where both judges speak: do they see the same switches (within 5 mm)?
        w = int(round(5 / (STEP * vox))); near = lambda x: np.convolve(x, np.ones(2 * w + 1), 'same') > 0; a0, a1 = Jm[0] & b, Jm[1] & b
        out['both'] = dict(share_pct=round(100 * float(b.mean()), 1), CT_switches_seen_by_HX_pct=round(100 * float(near(a1.astype(float))[a0].mean()), 1) if a0.any() else None, HX_switches_seen_by_CT_pct=round(100 * float(near(a0.astype(float))[a1].mean()), 1) if a1.any() else None, chance_pct=round(100 * float(near(a1.astype(float))[b].mean()), 1))
    return out
def onsheet(D, S, g=0.0):
    """share of nodes whose nearest sheet lies within a quarter spacing of the usual distance; g: displacement in spacings (0.5 = control)"""
    m = np.isfinite(D) & np.isfinite(S)
    if m.sum() < 100: return None
    d, s = D[m], S[m]; d0 = np.median(d); x = (d - d0) / s + g; x -= np.round(x); return round(100 * float((np.abs(x) <= .25).mean()), 1)
def merged(off, Jm, vox):
    """one list of switches for both judges: marks nearer than 5 mm on the same line are one switch"""
    w = int(round(5 / (STEP * vox))); o = np.zeros(Jm.shape[1], bool); i = np.nonzero(Jm.any(0))[0]; l = np.searchsorted(off, i, 'right'); last = -10 ** 9; ll = -1
    for a, b in zip(i, l):
        if b != ll or a - last > w: o[a] = True
        last = a; ll = b
    return o
def rate(E, M, block, vox, rng, unit, nb_=2000):
    """switches per 100 mm of visible line, with a 95 % range from redrawing whole blocks (30 mm along the winding, all lines together: neighbouring lines see the same switch).
    unit: mm of independent line per block; the upper end is never below 3 / (blocks * unit * visible share), the usual limit when nothing is seen"""
    u, k = np.unique(block, return_inverse=True); L = np.bincount(k, E) * STEP * vox / 100; n = np.bincount(k, M); q = rng.integers(0, len(u), (nb_, len(u))); r = n[q].sum(1) / np.maximum(L[q].sum(1), 1e-9); top = 3 / max(len(u) * unit / 100 * float(E.mean()), 1e-9)
    return dict(per_100mm=round(float(n.sum() / max(L.sum(), 1e-9)), 3), lo=round(float(np.percentile(r, 2.5)), 3), hi=round(float(max(np.percentile(r, 97.5), top)), 3), seen=int(n.sum()), metres=round(float(L.sum() / 10), 2), visible_pct=round(100 * float(E.mean()), 1), blocks=len(u))
def plant(off, E, S, vox, ramp_mm, rng, every=60.0):
    """one planted error per 60 mm of line, centred on a visible node: the surface moves over to the neighbouring sheet within ramp_mm and stays there for 10 mm, then comes back over 20 mm"""
    mm = lambda a: max(1, int(round(a / (STEP * vox)))); g = np.zeros(off[-1], np.float32); C = []; n, rn, st, bk = mm(every), mm(ramp_mm), mm(10), mm(20); s = np.where(np.isfinite(S[1]), S[1], S[0])
    for a, b in zip(off, off[1:]):
        for t0 in range(a, b - n + 1, n):
            v = np.nonzero(E[t0 + rn // 2 + 1:t0 + n - rn // 2 - st - 1])[0]
            if not len(v): continue
            c = t0 + rn // 2 + 1 + int(rng.choice(v)); i = c - rn // 2; h = float(np.nanmedian(s[max(a, i - 60):i + rn + 60])) * rng.choice([-1, 1])
            if not np.isfinite(h): continue
            r = np.r_[np.linspace(0, h, rn), np.full(st, h), np.linspace(h, 0, bk)][:b - i]; m = i + len(r) > t0 + n; r = r[:t0 + n - i]; g[i:i + len(r)] = r; C.append((i, i + rn + st))
    return g, C
def found(C, M0, M1, E1, vox):
    """share of planted errors marked between the start of the ramp and 10 mm after it; places with a mark already there are left out"""
    k = [bool(M1[a:b].any()) for a, b in C if not M0[a:b].any()]; return dict(n=len(k), found_pct=round(100 * float(np.mean(k)), 1) if k else None)
def moved(I, g):
    o = np.zeros_like(I); s = np.round(g).astype(int)
    for v in np.unique(s):
        m = s == v
        if v == 0: o[m] = I[m]
        elif v > 0: o[m, :-v] = I[m][:, v:]
        else: o[m, -v:] = I[m][:, :v]
    return o
def run(name, out, M=None, only=None, cl=None):
    c = J[name]; vox = 9.362e-3 if c['set'] == V9 else 8.64e-3; human = name.startswith('human'); M = meshes(name) if M is None else M; say(name, 'meshes', len(M))
    H, V = make_lines(M, vox, join=not human); X, N, off, _ = pack(H); XV, NV, voff, _ = pack(V); lo, hi = float(X[:, 2].min()), float(X[:, 2].max()); say(name, 'lines along %d, up %d; nodes %d' % (len(H), len(V), len(X) + len(XV)))
    if cl is None and c['hx']: cl = herculex(name, lo, hi)
    I = profiles(name, np.concatenate([X, XV]), np.concatenate([N, NV]), only); IV = I[len(X):]; I = I[:len(X)]
    th = otsu(I[::7]); g = groups(off)[0]; hi_ = bands(I[off[g[0]]:off[g[1]]], off[g[0]:g[1] + 1] - off[g[0]], *th)[4]; thr = dict(ct=th, hi=hi_); say('air/papyrus threshold set')
    res = dict(name=name, human=human, windings=len(M), height_mm=round((hi - lo) * vox, 1)); judge.cache = {}
    E, Jm, S, D = judge(X, N, off, I, cl, vox, thr); base = judge.cache; say('lines along done'); judge.cache = {}
    VE, VJ, VS, VD = judge(XV, NV, voff, IV, cl, vox, thr); say('lines up done')
    rng = np.random.default_rng(2026); col = np.concatenate([l[4] for l in H]); per = max(1.0, 30.0 / (STEP * vox) * float(np.nanmedian(np.concatenate([np.diff(l[4][::20]) / 20 for l in H]))))
    blk = (col // per).astype(np.int64); Mk = merged(off, Jm, vox); VM = merged(voff, VJ, vox); vb = np.concatenate([np.full(b - a, int(l[0] // per)) for l, a, b in zip(V, voff, voff[1:])])
    UL = min(30.0, float(np.mean(np.diff(voff))) * STEP * vox)
    med = lambda s: round(float(np.nanmedian(s)), 1) if np.isfinite(s).any() else None
    res['rate_along'] = rate(E.any(0), Mk, blk, vox, rng, 30.0); res['rate_up'] = rate(VE.any(0), VM, vb, vox, rng, UL); res['along_CT'] = rate(E[0], Jm[0], blk, vox, rng, 30.0); res['up_CT'] = rate(VE[0], VJ[0], vb, vox, rng, UL)
    if cl is not None: res['along_HX'] = rate(E[1], Jm[1], blk, vox, rng, 30.0); res['up_HX'] = rate(VE[1], VJ[1], vb, vox, rng, UL)
    res['judges'] = rates(off, E, Jm, vox).get('both'); res['no_switch_seen_pct'] = {}
    for L in ([60.0] if human else [60.0, 107.0]):
        n = int(round(L / (STEP * vox))); R = stretches(off, E.any(0), Mk, n, int(round(3 / (STEP * vox)))); res['no_switch_seen_pct'][str(int(L))] = dict(n=len(R), no_switch_seen=round(100 * float((R[:, 2] != 1).mean()), 1), of_these_watched_all_along=round(100 * float((R[:, 2] == 0).mean()), 1)) if len(R) else dict(n=0)
    res['spacing_voxels'] = dict(CT=med(S[0]), HX=med(S[1])); res['on_sheet_pct'] = {k: dict(real=onsheet(D[j], S[j]), half_shift=onsheet(D[j], S[j], .5)) for j, k in enumerate(('CT', 'HX'))}
    a = I[:, K - 3:K + 4].mean(1); res['surface_on_papyrus_pct'] = round(100 * float((a[a > 0] > th[0]).mean()), 1); res['scan_missing_pct'] = round(100 * float((a == 0).mean()), 1); res['planted'] = {}
    for rm in (3.0, 10.0, 30.0):
        g, C = plant(off, E.any(0), S, vox, rm, rng); E2, J2, _, _ = judge(X, N, off, moved(I, g), cl, vox, thr, shift=g, base=base); res['planted']['%d' % rm] = found(C, Mk, merged(off, J2, vox), E2, vox); say('planted', rm)
    json.dump(res, open(os.path.join(out, 'S_%s.json' % name), 'w'), indent=1); say(json.dumps(res)); return res

# ---------- verdict
def p107(r): return float(np.exp(-1.07 * r))
def summary(src, out):
    import glob
    R = {os.path.basename(f)[2:-5]: json.load(open(f)) for f in glob.glob(src + '/**/S_*.json', recursive=True)}; T = []; w = lambda *a: T.append(' '.join(map(str, a))); bad = []
    w('Does a published spiral fit stay on one papyrus sheet for 107 mm along the winding? Rules: RULES_SHEET.md'); w('')
    w('%-11s %9s %9s %22s %9s %9s %24s %15s %12s' % ('surface', 'visible%', 'metres', 'switches/100mm (95%)', 'by scan', 'by HX', 'on one sheet 107 mm', 'planted 3/10/30', 'on sheet/half'))
    for k in [x for x in J if x in R]:
        r = R[k]; a = r['rate_along']; p = r['planted']; q = r['on_sheet_pct']['HX' if J[k]['hx'] else 'CT']; f = lambda x: '%.2f' % r[x]['per_100mm'] if x in r else '-'
        w('%-11s %9.1f %9.2f %22s %9s %9s %24s %15s %12s' % (k, a['visible_pct'], a['metres'], '%.2f (%.2f-%.2f)' % (a['per_100mm'], a['lo'], a['hi']), f('along_CT'), f('along_HX'), '%.0f%% (%.0f-%.0f)' % (100 * p107(a['per_100mm']), 100 * p107(a['hi']), 100 * p107(a['lo'])), '/'.join(str(p.get(m, {}).get('found_pct')) for m in ('3', '10', '30')), '%s/%s' % (q['real'], q['half_shift'])))
    w('')
    for k in [x for x in J if x in R]:
        a = R[k]['rate_up']; b = R[k]['rate_along']; w('%-11s along the height: %.2f switches per 100 mm (%.2f-%.2f), visible %.0f%%, height %.1f mm | for information, 38 mm along the winding on one sheet: %.0f%%; 107 mm of height, IF the same rate held: %.0f%%' % (k, a['per_100mm'], a['lo'], a['hi'], a['visible_pct'], R[k]['height_mm'], 100 * np.exp(-.38 * b['per_100mm']), 100 * p107(a['per_100mm'])))
    # controls
    for h in ('human1447', 'human0139'):
        if h not in R: bad.append(h + ' missing'); continue
        r = R[h]; a = r['rate_along']; q = r['on_sheet_pct']['HX' if J[h]['hx'] else 'CT']
        if a['per_100mm'] > .5: bad.append('%s: %.2f switches per 100 mm, more than 0.5' % (h, a['per_100mm']))
        if a['visible_pct'] < 20: bad.append(h + ': visible share under 20 %')
        if q['real'] is None or q['real'] - q['half_shift'] < 20: bad.append(h + ': half-spacing shift not told apart')
    for k in MAIN + ['human1447', 'human0139']:
        p = R.get(k, {}).get('planted', {}).get('10', {})
        if k in R and (p.get('n', 0) < 20 or (p.get('found_pct') or 0) < 80): bad.append('%s: planted 10 mm switches found %s %% of %s, needs 80 %% of at least 20' % (k, p.get('found_pct'), p.get('n')))
    miss = [k for k in MAIN if k not in R]; human = max([R[h]['rate_along']['per_100mm'] for h in ('human1447', 'human0139') if h in R] or [0]); kill, go = [], []
    for k in MAIN:
        if k not in R: continue
        a = R[k]['rate_along']; s = min([(R[k]['planted'].get(m, {}).get('found_pct') or 1) / 100 for m in ('3', '10', '30')])
        if p107(max(0, a['lo'] - human)) < .10: kill.append(k)
        if p107(a['hi'] / s) >= .10 and a['visible_pct'] >= 40: go.append(k)
    w(''); w('Controls:', 'ALL PASSED' if not bad else 'FAILED: ' + '; '.join(bad)); w('Under 10 % even in the most favourable reading:', ', '.join(kill) or 'none'); w('At least 10 % even in the least favourable reading (visible places):', ', '.join(go) or 'none')
    v = 'NO VERDICT: main scrolls missing: ' + ', '.join(miss) if len(miss) > 1 else 'NO VERDICT: a control failed, the measure cannot be used' if bad else 'KILL: fewer than 10 % of 107 mm stretches stay on one sheet in at least 2 of 3 scrolls' if len(kill) >= 2 else 'PASS: at least 10 % stay on one sheet in at least 2 of 3 scrolls, along the winding and where the sheets can be seen' if len(go) >= 2 else 'CANNOT TELL: counts as not passed'
    w('VERDICT:', v); w(''); w('Not measured: places where sheets are pressed together and both judges are silent (100 minus visible%); 107 mm of height; ink.')
    open(out + '/SUMMARY.txt', 'w').write('\n'.join(T) + '\n'); json.dump(R, open(out + '/all.json', 'w'), indent=1); print('\n'.join(T))
if __name__ == '__main__':
    os.makedirs(sys.argv[3], exist_ok=True)
    run(sys.argv[2], sys.argv[3]) if sys.argv[1] == 'run' else summary(sys.argv[2], sys.argv[3])
