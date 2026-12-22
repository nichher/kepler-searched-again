"""K2 false-alarm rate: search and vet K2SFF light curves of one campaign, upright / inverted / block-scrambled / injected.
usage: k2fa.py CAMPAIGN SHARD NSHARDS OUTDIR   (env LIMIT, WORKERS). Logs hold counts only; star-level rows go to OUTDIR (encrypted by the workflow)."""
import sys, os, io, csv, json, time, threading, zlib, warnings
import numpy as np, requests
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
from scipy.ndimage import median_filter
from scipy.stats import chi2
from astropy.io import fits
warnings.filterwarnings('ignore')
DT, W, EX = .0204335, 7, 29.4244 / 1440
S = requests.Session(); LOCK = threading.Lock(); LAST = [0.]; GAP = float(os.environ.get('GAP', '0.25'))   # at most 4 requests/s per shard
class Net(Exception): pass
def get(url, rng=None):
    """bytes, or None if the file does not exist; Net after repeated failures"""
    for k in range(7):
        with LOCK:
            w = LAST[0] + GAP - time.time(); LAST[0] = max(time.time(), LAST[0] + GAP)
        if w > 0: time.sleep(w)
        try:
            r = S.get(url, timeout=90, headers={'Range': f'bytes=0-{rng}'} if rng else {})
            if r.status_code in (200, 206): return r.content
            if r.status_code == 404: return None
        except requests.RequestException: pass
        time.sleep(min(120, 3 * 2 ** k))
    raise Net(url.split('/')[2])
def targets(c):
    b = None
    for _ in range(3):
        b = get(f'https://keplergo.github.io/KeplerScienceWebsite/data/campaigns/c{c}/K2Campaign{c}targets.csv')
        if b: break
    o = {}
    for r in csv.reader(io.StringIO(b.decode())):
        try: e, a, d = int(r[0]), float(r[1]), float(r[2])
        except (ValueError, IndexError): continue
        if 'LC' in ' '.join(r[4:]) or 'SC' in ' '.join(r[4:]) or len(r) < 5: o[e] = (a, d)
    k = np.array(sorted(o)); return k, np.array([o[i] for i in k])
def name(e): e = str(int(e)); return e[:4] + '00000/' + e[4:], e
def sff_txt(c, e):
    p, e = name(e); b = get(f'https://archive.stsci.edu/hlsps/k2sff/c{c:02d}/{p}/hlsp_k2sff_k2_lightcurve_{e}-c{c:02d}_kepler_v1_llc-default-aper.txt')
    if b is None: return None
    a = np.array([[float(v) for v in l.split(b',')[:2]] for l in b.splitlines()[1:] if l.count(b',') >= 1]); g = np.isfinite(a).all(1) & (a[:, 1] > 0); return a[g].T
def head(b, off):  # first table extension of a truncated FITS file
    h = fits.Header.fromstring(b[off:off + 2880 * 30].split(b'END' + b' ' * 77)[0].decode('latin1') + 'END' + ' ' * 77); n = off
    while b'END' + b' ' * 77 not in b[n:n + 2880]: n += 2880
    n += 2880; hd = fits.PrimaryHDU(); size = h['NAXIS1'] * h['NAXIS2']; pad = (-size) % 2880
    if len(b) < n + size: raise ValueError('short read')
    return fits.open(io.BytesIO(b[:n + size] + b'\0' * pad))[1].data
def sff_roll(c, e):
    p, e = name(e); b = get(f'https://archive.stsci.edu/hlsps/k2sff/c{c:02d}/{p}/hlsp_k2sff_k2_lightcurve_{e}-c{c:02d}_kepler_v1_llc.fits', 259199)
    if b is None: return None
    d = head(b, b.index(b'XTENSION')); return np.array(d['T'], float), np.array(d['ARCLENGTH'], float), np.array(d['MOVING'], float)
def everest(c, e):
    p, e = name(e); b = get(f'https://archive.stsci.edu/hlsps/everest/v2/c{c:02d}/{p}/hlsp_everest_k2_llc_{e}-c{c:02d}_kepler_v2.0_lc.fits', 560000)
    if b is None: return None
    d = head(b, b.index(b'XTENSION')); t, f, q = np.array(d['TIME'], float), np.array(d['FLUX'], float), np.array(d['QUALITY']).astype(np.int64); fin = np.isfinite(t)
    g = np.isfinite(t + f) & (f > 0) & ((q & ~(1048576 | 16384 | 8192 | 524288 | 2**22 | 2**23 | 2**24 | 2**25)) == 0); return t[g], f[g], t[fin], ((q[fin] & 1048576) > 0).astype(float)   # last two: thruster flags
# ---- modes: every light curve and roll record of a mode goes through the same time map and sign
def tmap(seed, t0, t1):
    n = int((t1 - t0) // 2) + 1; p = np.random.default_rng(seed).permutation(n); return lambda t: (lambda b: t0 + 2 * p[np.clip(b, 0, n - 1)] + (t - t0 - 2 * b))(np.floor((t - t0) / 2).astype(int))
def flat3(t, f):  # slow trend out (3 d running median), then sign and time map
    f = f / np.median(f); return f / median_filter(f, 145, mode='nearest')
def apply(t, f, m):
    y = flat3(t, f * m['inj'](t) if m.get('inj') else f); y = 2 - y if m['sign'] < 0 else y
    if m.get('map'): t = m['map'](t); o = np.argsort(t); t, y = t[o], y[o]
    return t, y
# ---- search
def grid(t, y):
    t0 = t.min(); i = np.round((t - t0) / DT).astype(int); z = np.full(i.max() + 1, np.nan); z[i] = y / np.median(y); k = np.isfinite(z); z = np.interp(np.arange(len(z)), np.where(k)[0], z[k])
    z = z / median_filter(z, 73, mode='nearest') - 1; s = 1.4826 * np.median(abs(z[k])); return t0, -z, k & (z < 4 * s), s
def search(y, k, pers=np.arange(10, 20.01, .04), need=6):
    c = np.r_[0, np.cumsum(y * k)]; n = np.r_[0, np.cumsum(k)]; D0 = c[W:] - c[:-W]; N = n[W:] - n[:-W]; D = np.where(N >= 5, D0 / np.maximum(N, 1), np.nan).astype('f4'); s = 1.4826 * np.nanmedian(abs(D - np.nanmedian(D))); L = len(D); b = (0., 0., 0, 0, 0.)
    D = np.r_[D, np.nan]
    for P in pers / DT:
        m = int(L // P) + 1; ix = np.arange(int(P))[:, None] + np.round(np.arange(m) * P).astype(int); v = D[np.where(ix < L, ix, L)]; f = np.isfinite(v); cnt = f.sum(1); u = np.where(f, v, 0); mu = u.sum(1) / np.maximum(cnt, 1)
        lo = np.where(f, v, np.inf).min(1); hi = np.where(f, v, -np.inf).max(1); sn = np.where((cnt >= need) & (lo > .5 * mu) & (hi < 1.7 * mu), mu / s * np.sqrt(cnt), 0); i = int(sn.argmax())
        if sn[i] > b[0]: b = (float(sn[i]), P * DT, i, int(cnt[i]), float(mu[i]))
    return b, float(s)
# ---- vetting
OFF = ((np.arange(5) + .5) / 5 - .5) * EX
def trap(x, T, tau):
    h = T / 2; a = np.abs(x[:, None] + OFF); return np.clip((h - a) / (tau * T), 0, 1).mean(1)
def cosb(x, w): a = np.abs(x); return np.where(a < w / 2, .5 * (1 + np.cos(2 * np.pi * a / w)), 0)
class Win:
    """events of one light curve with a local quadratic projected out"""
    def __init__(s, t, y, T0, P, T, hw=.65):
        s.ev = []; r = []
        for n in range(int(np.floor((t.min() - T0) / P)) - 1, int(np.ceil((t.max() - T0) / P)) + 2):
            x = t - T0 - n * P; k = abs(x) < hw; x, v = x[k], y[k]
            if (abs(x) < .4 * T).sum() < max(2, .5 * .8 * T / DT) or (abs(x) > .6 * T).sum() < 12: continue
            g = np.ones(len(x), bool)
            for _ in range(3):  # clip outliers against a robust fit with the dip free
                A = np.column_stack([x**0, x, x * x, trap(x, T, .15)]); p = np.linalg.lstsq(A[g], v[g], rcond=None)[0]; e = v - A @ p; sd = 1.4826 * np.median(abs(e[g])); g = abs(e) < 5 * max(sd, 1e-9)
            s.ev.append((n, x[g], v[g])); r.append(e[g])
        if not s.ev: s.sg = np.nan; return
        a = np.concatenate(r); s0 = 1.4826 * np.median(abs(a)); m = max(2, int(round(T / DT))); b = [q[j:j + m].mean() * m**.5 for q in r for j in range(0, len(q) - m + 1, m)]; s.sg = s0 * max(1, (np.std(b) / s0) if len(b) > 5 else 1)
        s.Q = [np.linalg.qr(np.column_stack([x**0, x, x * x]))[0] for _, x, _ in s.ev]; s.v = [v - q @ (q.T @ v) for q, (_, _, v) in zip(s.Q, s.ev)]; s.c0 = sum(v @ v for v in s.v)
    def fit(s, fn, dT0=0., dP=0.):
        a, c = [], []
        for (n, x, _), q, v in zip(s.ev, s.Q, s.v): m = -fn(x - dT0 - n * dP); m = m - q @ (q.T @ m); a.append(m @ v); c.append(m @ m)
        a, c = np.array(a), np.maximum(np.array(c), 1e-9); d = a.sum() / c.sum(); return s.c0 - a.sum()**2 / c.sum() if d > 0 else s.c0, d, s.sg / c.sum()**.5, a / c, s.sg / c**.5
def best(w, P):
    o = None; T_ = np.geomspace(.7, 11, 18) / 24
    for it in range(2):
        for T in (T_ if it == 0 else o[1] * np.array([.88, .94, 1, 1.06, 1.12])):
            for tau in (.05, .15, .3, .5):
                for a in (np.linspace(-.12, .12, 9) if it == 0 else o[3] + np.linspace(-.03, .03, 7)):
                    for b in ((0.,) if it == 0 else np.linspace(-.024, .024, 9)):
                        c = w.fit(lambda x: trap(x, T, tau), a, b)[0]
                        if o is None or c < o[0]: o = (c, T, tau, a, b)
    return o
def ephem_sn(t, y, T0, P, T, tau):
    w = Win(t, y, T0, P, T)
    if len(w.ev) < 3: return None
    _, d, s, de, se = w.fit(lambda x: trap(x, T, tau)); return d, d / s, de, se
def vet(c, e, t, y, P, ph, m, nb, raw):
    """t,y already in the mode's time map and sign; returns a dict of numbers and tests"""
    o = {}; T0 = t.min() + (ph + W / 2 - .5) * DT; mid = int((np.median(t) - T0) // P); T0 += mid * P
    w = Win(t, y, T0, P, 3.4 / 24)
    if len(w.ev) < 3: return dict(bad='few events')
    q = best(w, P); T0 += q[3]; P += q[4]; T, tau = q[1], q[2]; w = Win(t, y, T0, P, T, max(.65, 1.6 * T)); f = lambda x: trap(x, T, tau); cT, d, s, de, se = w.fit(f); n = np.array([v[0] for v in w.ev])
    if d <= 0: return dict(bad='no dip')
    s2 = np.hypot(se, .05 * d)   # 5% floor on single-event depths: 29.4 min sampling and grid errors (amendment 1)
    cS = min(w.fit(lambda x: cosb(x, u))[0] for u in np.geomspace(.2, 1.25, 16)); sc = w.sg**2
    o.update(P=P, T0=T0, T=T * 24, tau=tau, depth=d * 1e6, sn=d / s, nev=len(n), dchi=(cS - cT) / sc, minev=float((de / se).min()), p_eq=float(chi2.sf((((de - np.sum(de / s2**2) / np.sum(1 / s2**2)) / s2)**2).sum(), len(de) - 1)))
    h = [(np.sum(de[k] / s2[k]**2) / np.sum(1 / s2[k]**2), np.sum(1 / s2[k]**2)**-.5) for k in (n % 2 == 0, n % 2 == 1) if k.any()]; o['oe'] = abs(h[0][0] - h[1][0]) / np.hypot(h[0][1], h[1][1]) if len(h) == 2 else 99.
    x = ephem_sn(t, 2 - y, T0, P, T, tau); g = grid(t, 2 - y); b, _ = search(g[1], g[2], np.arange(P - .06, P + .061, .02), 4); a = grid(t, y); b1, _ = search(a[1], a[2], np.arange(P - .06, P + .061, .02), 4); o['opp'] = b[0] / max(b1[0], 1e-9)
    r = sff_roll(c, e); z = everest(c, e)
    if r is None or z is None: o['bad'] = 'no roll' if r is None else 'no everest'; return o
    tr, ar = r[:2]; k = np.isfinite(tr + ar); tr, ar = tr[k], ar[k]; th, fl = z[2:]
    if m.get('map'): tr = m['map'](tr); i = np.argsort(tr); tr, ar = tr[i], ar[i]; th = m['map'](th); i = np.argsort(th); th, fl = th[i], fl[i]
    ins = lambda a, t0: abs(((a - t0 + .5 * P) % P) - .5 * P) < T / 2
    def roll(t0):
        k = ins(tr, t0); j = np.round((tr[k] - t0) / P); v = [ar[k][j == u].mean() for u in np.unique(j)]; q = ins(th, t0); return (np.std(v) if len(v) > 2 else np.nan), fl[q].mean() if q.any() else np.nan
    a0 = roll(T0); rg = np.random.default_rng(e); R = np.array([roll(T0 + v * P) for v in rg.uniform(.03, .97, 500)]); o['thr'] = float(a0[1]); o['p_arc'] = float((np.sum(R[:, 0] <= a0[0]) + 1) / 501); o['p_thr'] = float((np.sum(R[:, 1] >= a0[1] - 1e-9) + 1) / 501)
    nn = 0; ns = 0
    for v in nb:
        zn = raw(v)
        if zn is None: continue
        q = ephem_sn(*apply(*zn, dict(sign=m['sign'], map=m.get('map'))), T0, P, T, tau)
        if q is None: continue
        ns += 1; nn += q[1] >= 8 and np.mean(q[2] > 0) >= .8
    o['nb'] = nn; o['nbs'] = ns
    q = ephem_sn(*apply(*z[:2], m), T0, P, T, tau)
    if q is None: o['bad'] = 'everest few events'; return o
    o.update(ev_ratio=q[0] / d, ev_sn=q[1], ev_min=float((q[2] / q[3]).min())); return o
def tests(o):
    return dict(t1=o['sn'] >= 12, t2=o['dchi'] > 0, t3=o['minev'] > 3 and o['nev'] >= 5, t4=o['p_eq'] > .001, t5=o['oe'] < 3, t6=1 <= o['T'] <= 8, t7=o['p_arc'] > .01 and o['p_thr'] > .01, t8=o['nb'] == 0, t9=.5 <= o['ev_ratio'] <= 2 and o['ev_sn'] >= 7 and o['ev_min'] > 0, t10=o['opp'] < .5)
def inject(e, t):
    g = np.random.default_rng(e + 5); P = g.uniform(10, 17); dep = np.exp(g.uniform(np.log(3e-4), np.log(3e-3))); rho = np.exp(g.uniform(np.log(.5), np.log(3))); b = g.uniform(0, .9); k = dep**.5; a = 4.2083 * (rho * P * P)**(1 / 3)
    T14 = P / np.pi * np.arcsin(np.sqrt((1 + k)**2 - b * b) / a); T23 = P / np.pi * np.arcsin(np.sqrt(max((1 - k)**2 - b * b, 0)) / a); tau = float(np.clip((T14 - T23) / 2 / T14, .02, .5)); T0 = t.min() + g.uniform(0, P)
    return dict(P=P, dep=dep, T=T14, T0=T0), lambda x: 1 - dep * trap(((x - T0 + .5 * P) % P) - .5 * P, T14, tau)
def one(a):
    """search all modes of one light curve (worker process)"""
    e, z = a; t, f = z
    if len(t) < 1500: return e, 'short', []
    o = []
    for n, m in modes(e, t):
        if n == 'injected': m = dict(m, inj=inject(e, t)[1])
        x = grid(*apply(t, f, m)); b, s = search(x[1], x[2]); o.append((n, *b, s, x[3]))
    return e, 'ok', o
def modes(e, t):
    a, b = t.min(), t.max(); L = [('upright', dict(sign=1)), ('inverted', dict(sign=-1))] + [(f'scramble{j}', dict(sign=1, map=tmap(e * 10 + j, a, b))) for j in (1, 2)]
    if e % 20 == 7: L.append(('injected', dict(sign=1)))
    return L
def main():
    c, sh, ns, O = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; os.makedirs(O, exist_ok=True); ids, pos = targets(c); mine = ids[sh::ns][:int(os.environ.get('LIMIT', '0')) or None]; C = dict(campaign=c, shard=sh, listed=len(ids), assigned=len(mine), ok=0, short=0, missing=0, neterr=0, error=0, hits=0, vetted=0, notvettable=0, veterr=0); print('assigned', len(mine), flush=True)
    F = open(f'{O}/search.csv', 'w'); V = open(f'{O}/vet.jsonl', 'w'); H = []; nw = int(os.environ.get('WORKERS', '4')); cache = {}
    def fetch(e):
        try: return e, sff_txt(c, e), ''
        except Net: return e, None, 'net'
        except Exception: return e, None, 'err'
    def raw(e):
        if e not in cache:
            if len(cache) > 400: cache.clear()
            cache[e] = sff_txt(c, e)
        return cache[e]
    with ThreadPoolExecutor(2) as net, ProcessPoolExecutor(nw) as cpu:
        for j in range(0, len(mine), 40):
            G = []
            for e, z, r in net.map(fetch, [int(v) for v in mine[j:j + 40]]):
                if z is None or not len(z): k = {'net': 'neterr', 'err': 'error', '': 'missing'}[r]; C[k] += 1; F.write(f'{e},{k}\n')
                else: G.append(cpu.submit(one, (e, z)))
            for g in G:
                try: e, st, o = g.result()
                except Exception as x: C['error'] += 1; F.write(f'?,error,{type(x).__name__}\n'); continue
                C[st] += 1
                if st != 'ok': F.write(f'{e},{st}\n')
                for r in o:
                    F.write(f'{e},ok,' + ','.join(str(v) if isinstance(v, (str, int)) else f'{v:.7g}' for v in r) + '\n')
                    if r[1] > 20 and r[4] >= 6: H.append((e, r))
            F.flush()
            if j % 400 == 0: print(j + len(mine[j:j + 40]), 'of', len(mine), flush=True)
    ix = {int(e): i for i, e in enumerate(ids)}; xy = np.radians(pos); u = np.column_stack([np.cos(xy[:, 1]) * np.cos(xy[:, 0]), np.cos(xy[:, 1]) * np.sin(xy[:, 0]), np.sin(xy[:, 1])])
    C['hits'] = len(H)
    for e, r in H:
        o = dict(epic=e, mode=r[0], search_sn=r[1], search_P=r[2], search_n=r[4], search_dep=r[5] * 1e6)
        try:
            z = raw(e); m = dict(modes(e, z[0]))[r[0]]
            if r[0] == 'injected': q, m['inj'] = inject(e, z[0]); o['inj'] = dict(q)
            t, y = apply(*z, m); s = np.argsort(-(u @ u[ix[e]])); s = s[ids[s] != e][:20]; o.update(vet(c, e, t, y, r[2], r[3], m, [int(v) for v in ids[s]], raw))
            if 'bad' in o: C['notvettable'] += 1
            else: o['tests'] = {k: bool(v) for k, v in tests(o).items()}; C['vetted'] += 1
        except Exception as x: C['veterr'] += 1; o['bad'] = 'ERR ' + type(x).__name__ + ' ' + str(x)[:80]
        V.write(json.dumps(o, default=float) + '\n'); V.flush()
    F.write('END\n'); V.write('{"END": true}\n'); F.close(); V.close(); C['seconds'] = round(time.time() - TS); json.dump(C, open(f'{O}/counts.json', 'w')); print('counts', json.dumps({k: v for k, v in C.items() if k not in ('hits', 'vetted', 'notvettable')}), flush=True)
    assert C['ok'] + C['short'] + C['missing'] + C['neterr'] + C['error'] == C['assigned'], 'line count'
    if C['neterr'] + C['error'] + C['veterr'] > .01 * C['assigned'] + 1: sys.exit('too many errors')
if __name__ == '__main__': TS = time.time(); main()
