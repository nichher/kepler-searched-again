"""Test B driver.  python b_run.py STRENGTH OUTDIR        STRENGTH: clean, 2, 1, 0.5, 0.3
Prints and saves numbers and averages of groups with at least 100 members. Never positions, crops or window lists."""
import sys, json, io, time, os
import numpy as np
from scipy import ndimage as nd
import zio, b_lib as L

T0 = time.time()
def log(*a): print('%6.0fs' % (time.time() - T0), *a, flush=True)
FP = L.PX / 2; NMAX = int(os.environ.get('NMAX', 24000)); NRM, NSCR, NGAP, NST = 12, 3, 2, 3; SOFT_ROUNDS = 40

def fetch():
    """fine picture (share of ink, 0.0768 mm) and coverage for the 25 windings"""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None; K = [k for k, _ in zio.ls('PHercParis4/segments/20260623') if '/downsampled/' in k and '-2.4um-' in k and '20260417190342' in k and k.endswith('ds8.jpg') and '_jordi' not in k]
    for k in sorted(K):
        im = Image.open(io.BytesIO(zio.get(k))).convert('L'); wh = (im.width // 4, im.height // 4); im = im.crop((0, 0, wh[0] * 4, wh[1] * 4))
        m = np.asarray(im.resize(wh, Image.BOX)); s = np.asarray(im.point(lambda v: 255 if v > 128 else 0).resize(wh, Image.BOX)).astype(np.float32) / 255; im.close()
        cov = nd.binary_closing(np.pad(m > 8, 8), iterations=6)[8:-8, 8:-8]; h, w = s.shape[0] // 2 * 2, s.shape[1] // 2 * 2; yield s[:h, :w], cov[:h, :w]

def half(a): return a.reshape(a.shape[0] // 2, 2, a.shape[1] // 2, 2).mean((1, 3), dtype=np.float32)

def bigpieces(s):
    ink = s > .5; l, n = nd.label(ink, np.ones((3, 3)))
    if n == 0: return ink
    ext = np.array([max(a.stop - a.start, b.stop - b.start) for a, b in nd.find_objects(l)]) * FP; return np.r_[False, ext >= 1.5][l]

def scramble(F, cov, rng):
    v = cov > 0; mu = F[v].mean(); q = np.fft.rfft2(np.where(v, F - mu, 0)); ph = np.angle(np.fft.rfft2(rng.normal(size=F.shape))); return (mu + np.fft.irfft2(np.abs(q) * np.exp(1j * ph), F.shape) / np.sqrt(v.mean())).astype(np.float32)

def prepare(segs, s, seed, mirror=False, want=('text', 'gap', 'all', 'scr')):
    """patches per half for each window set. Lines come from the degraded picture only."""
    out = {w: [[[], [], []] for _ in (0, 1)] for w in want}; riv = []; per = []
    for i, (S, cov) in enumerate(segs):
        rng = np.random.default_rng([seed, i]); F = S if s is None else S + rng.normal(size=S.shape).astype(np.float32) * (2.5 / s)
        if mirror: S, cov, F = S[:, ::-1], cov[:, ::-1], F[:, ::-1]
        P, C = half(F), half(cov.astype(np.float32)) > .5; f = L.period(P, C); per.append(1 / f); ph = L.phase(P, C, f)
        if not mirror: riv += L.rows_rival(P, C, f)
        ink, bigp = nd.uniform_filter(half((S > .5).astype(np.float32)), L.W), nd.uniform_filter(half(bigpieces(S).astype(np.float32)), L.W); ok = lambda c: (ink[c[:, 0], c[:, 1]] > .06) & (ink[c[:, 0], c[:, 1]] < .45) & (bigp[c[:, 0], c[:, 1]] >= .5 * ink[c[:, 0], c[:, 1]])
        ce = L.centres(ph, C); mg = 14 + L.RX + 1; fit = lambda c: c[(c[:, 0] > 14 + L.RY) & (c[:, 0] < P.shape[0] - 15 - L.RY) & (c[:, 1] > mg) & (c[:, 1] < P.shape[1] - mg)]; ce = fit(ce)
        sets = {'text': ce[ok(ce)], 'all': ce, 'scr': ce[ok(ce)]}
        if 'gap' in want: g = fit(L.centres(ph, C, gap=True)); sets['gap'] = g[ok(g)]
        for w in want:
            c = sets[w]; A = scramble(F, cov, rng) if w == 'scr' else F; Ph = half(A) if w == 'scr' else P; h = out[w][i % 2]; h[0].append(L.big(Ph, c)); h[1].append(c); h[2].append(np.full(len(c), i))
    rng = np.random.default_rng(seed + 77)
    for w in want:
        for h in (0, 1):
            B, c, g = [np.concatenate(a) for a in out[w][h]]; k = np.sort(rng.choice(len(B), min(NMAX, len(B)), replace=False)); out[w][h] = (B[k], c[k], g[k])
    return out, riv, per

def run(halves, seed, flip=None):
    """clusters both halves alone. flip: None or 'random'"""
    R = []
    for h, (B, c, sg) in enumerate(halves):
        r = np.random.default_rng([seed, h, 5]); fl = np.zeros(len(B), bool)
        if flip == 'random': fl = r.random(len(B)) < .5; B = np.where(fl[:, None, None], B[:, :, ::-1], B)
        g, sh, v = L.cluster(B, seed * 10 + h); s2 = sh.copy(); s2[fl, 1] = 2 * L.RX - sh[fl, 1]; k = L.dedupe(c, sg, g, s2, v); T, n = L.averages(B, g, sh, k); R.append((T, n, g, sh, k))
    H, m = L.handed(R[0][0], R[0][1], R[1][0], R[1][1]); return R, H, m

def fine_averages(segs, s, seed, halves, R):
    """the same groups averaged at 0.0768 mm for the eye; groups under 100 members are left out"""
    out = []
    for h in (0, 1):
        _, c, sg = halves[h]; T, n, g, sh, k = R[h]; A = np.zeros((L.K, 56, 56)); a = np.arange(56) - 28
        for i in np.unique(sg):
            S, _ = segs[i]; rng = np.random.default_rng([seed, i]); F = S if s is None else S + rng.normal(size=S.shape).astype(np.float32) * (2.5 / s)
            for j in np.flatnonzero((sg == i) & k): y, x = 2 * (c[j] + sh[j] - [L.RY, L.RX]); A[g[j]] += F[(y + a)[:, None], (x + a)[None]]
        A = A / np.maximum(n, 1)[:, None, None]; A[n < 100] = np.nan; out.append(A)
    return np.array(out, np.float32), np.array([R[0][1], R[1][1]])

def report(name, segs, s, seed, H3, nrm, null, res):
    mids = sorted(H3, key=lambda a: a[1])[len(H3) // 2]; R, H, m = mids; rm = []; Lm = []; L2 = []; lh = lambda Q: L.letter_hand(Q[0][0], Q[0][1], Q[1][0], Q[1][1]); LH = lh(R); m7 = lambda d: float(np.mean([d[l] for l in L.ONE]))
    LS = L.letters(R[0][0], R[0][1], R[1][0], R[1][1]); one = lambda q: float(np.mean([q[l]['minus_mirror'] for l in L.ONE if l in q])) if q else 0.
    for r in range(nrm):
        Q, h, _ = run(null['src'], 1000 + r, 'random'); rm.append(h); Lm.append(one(L.letters(Q[0][0], Q[0][1], Q[1][0], Q[1][1]))); L2.append(m7(lh(Q)))
        log(name, 'random-mirror draw', r, 'H %.4f' % h)
    sdv = float(np.std(rm, ddof=1)); fitn = {l: max([q[l]['fit'] for q in null['letters'] if l in q] or [0]) for l in L.NAMES}
    rec = [l for l in L.COMMON if l in LS and LS[l]['fit'] >= .6 and LS[l]['rank'] <= 3 and LS[l]['fit'] > fitn[l]]
    res[name] = dict(H=H, H_starts=[a[1] for a in H3], RM_mean=float(np.mean(rm)), RM_sd=sdv, RM=rm, sigma_H=float((H - np.mean(rm)) / sdv), R=m, R_starts=[a[2] for a in H3], L=one(LS), sigma_L=float((one(LS) - np.mean(Lm)) / np.std(Lm, ddof=1)),
        L2=m7(LH), sigma_L2=float((m7(LH) - np.mean(L2)) / np.std(L2, ddof=1)), letter_hand={l: LH[l] for l in L.ONE},
        recognised=rec, n_recognised=len(rec), recognised_strict=[l for l in rec if l not in L.ONE or LH[l] >= .1], recognised_all24=[l for l in L.NAMES if l in LS and LS[l]['fit'] >= .6 and LS[l]['rank'] <= 3 and LS[l]['fit'] > fitn[l]], letters=LS, null_fit=fitn, group_sizes=[sorted(R[h][1].tolist(), reverse=True) for h in (0, 1)])
    log(name, {k: v for k, v in res[name].items() if k in ('H', 'RM_mean', 'RM_sd', 'sigma_H', 'R', 'L', 'sigma_L2', 'recognised_strict')}); return mids

def soft_runs(D, st, outd):
    """second method (DEVIATIONS.md), same windows: 2 starts, 6 random-mirror draws, 2 scrambled"""
    def one(halves, seed, flip=False):
        o = []
        for h, (B, _, _) in enumerate(halves):
            r = np.random.default_rng([seed, h, 9]); B = np.where((r.random(len(B)) < .5)[:, None, None], B[:, :, ::-1], B) if flip else B; o.append(L.soft(B, seed * 10 + h, SOFT_ROUNDS))
        a = (o[0][0], o[0][1], o[1][0], o[1][1]); H, m = L.handed(*a); return dict(H=H, R=m, ll=[float(x[2][-1]) for x in o], hand=L.letter_hand(*a), letters=L.letters(*a), T=a)
    m7 = lambda d: float(np.mean([d[l] for l in L.ONE])); P = lambda n, q: log('soft', n, 'H %.4f R %.3f L2 %.4f' % (q['H'], q['R'], m7(q['hand']))); res = {}
    sc = []
    for r in range(2): sc.append(one(D['scr'], 700 + r)); P('scrambled', sc[-1])
    tx = []
    for r in range(2): tx.append(one(D['text'], 600 + r)); P('text', tx[-1])
    q = max(tx, key=lambda a: sum(a['ll'])); rm = []                        # the start with the better likelihood, chosen without H
    fl = {l: max(a['letters'][l]['fit'] for a in sc if l in a['letters']) if any(l in a['letters'] for a in sc) else 0 for l in L.NAMES}
    def save():
        z = lambda v, a: float((v - np.mean(a)) / np.std(a, ddof=1)) if len(a) > 2 else None; Hs, Ls = [a['H'] for a in rm], [m7(a['hand']) for a in rm]
        rec = [l for l in L.COMMON if l in q['letters'] and q['letters'][l]['fit'] >= .6 and q['letters'][l]['rank'] <= 3 and q['letters'][l]['fit'] > fl[l]]; nt = lambda a: {k: v for k, v in a.items() if k != 'T'}
        json.dump(dict(strength=st, H=q['H'], R=q['R'], sigma_H=z(q['H'], Hs), sigma_L2=z(m7(q['hand']), Ls), recognised=rec, recognised_strict=[l for l in rec if l not in L.ONE or q['hand'][l] >= .1], text=[nt(a) for a in tx], SCR=[nt(a) for a in sc], RM=[nt(a) for a in rm]), open(f'{outd}/B_{st}_soft.json', 'w'), indent=1)
    A = np.stack([q['T'][0], q['T'][2]]); n = np.stack([q['T'][1], q['T'][3]]); A[n < 300] = np.nan; sheet(A, n.round().astype(int), f'{outd}/B_{st}_soft_averages.png', f'Soft group averages, signal {st}'); save()
    for r in range(6): rm.append(one(D['text'], 2000 + r, True)); P('random-mirror', rm[-1]); save()

def sheet(A, n, f, title):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(5, 16, figsize=(16, 5.6)); ax = ax.ravel(); [a.axis('off') for a in ax]
    for h in (0, 1):
        for p, k in enumerate(np.argsort(-n[h])):
            a = ax[(p // 8) * 16 + p % 8 + 8 * h]
            if np.isfinite(A[h, k]).all(): a.imshow(A[h, k], cmap='gray_r', vmin=np.percentile(A[h, k], 2), vmax=np.percentile(A[h, k], 99)); a.set_title(str(n[h, k]), fontsize=7)
    fig.suptitle(title + '  |  left 8 columns: half 1, right 8: half 2  |  number = members averaged'); fig.savefig(f, dpi=90); plt.close(fig)

def main(segs, st, outd):
    s = None if st == 'clean' else float(st); seed = 11; res = dict(strength=st, segments=len(segs)); do_all = st in ('clean', '0.5'); want = ('text', 'gap', 'scr') + (('all',) if do_all else ())
    D, riv, per = prepare(segs, s, seed, want=want); riv = np.array(riv); res['line_period_mm'] = [round(p, 2) for p in per]; res['ROWS_rival'] = dict(contrast=float(riv.mean()), sigma=float(riv.mean() / (riv.std(ddof=1) / np.sqrt(len(riv)))), blocks=len(riv))
    res['windows'] = {w: [len(D[w][h][0]) for h in (0, 1)] for w in want}; log('strength', st, 'windows', res['windows'], 'rows rival', res['ROWS_rival'])
    null = dict(letters=[], src=D['text']); res['SCR'], res['GAP'] = [], []
    for w, n in (('scr', NSCR), ('gap', NGAP)):
        for r in range(n):
            if min(len(D[w][0][0]), len(D[w][1][0])) < 1000: res[w.upper()].append('too few windows'); continue
            Q, h, m = run(D[w], 300 + r); null['letters'].append(L.letters(Q[0][0], Q[0][1], Q[1][0], Q[1][1])); res[w.upper()].append(dict(H=h, R=m)); log(w, r, 'H %.4f R %.3f' % (h, m))
    H3 = [run(D['text'], 100 + r) for r in range(NST)]; mid = report('text', segs, s, seed, H3, NRM, null, res); json.dump(res, open(f'{outd}/B_{st}.json', 'w'), indent=1)
    A, n = fine_averages(segs, s, seed, D['text'], mid[0]); np.savez_compressed(f'{outd}/B_{st}_averages.npz', averages=A, members=n); sheet(A, n, f'{outd}/B_{st}_averages.png', f'Group averages, signal {st}')
    M, _, _ = prepare(segs, s, seed, mirror=True, want=('text',)); Q, h, m = run(M['text'], 500); res['MIR'] = dict(H=h, R=m); log('mirrored picture H %.4f' % h); del M
    if do_all: null['src'] = D['all']; report('all', segs, s, seed, [run(D['all'], 200 + r) for r in range(NST)], 6, null, res)
    t = res['text']; sd = t['RM_sd']; res['checks'] = dict(SCR_ok=all(abs(a['H'] - t['RM_mean']) <= 3 * sd for a in res['SCR'] if isinstance(a, dict)), MIR_ok=abs(res['MIR']['H'] - t['H']) <= 3 * sd, GAP_below_half=all(a['H'] < t['H'] / 2 for a in res['GAP'] if isinstance(a, dict)))
    json.dump(res, open(f'{outd}/B_{st}.json', 'w'), indent=1); log('hard method finished', res['checks'])
    if st in ('1', '0.5', '0.3'): soft_runs(D, st, outd)
    log('finished')

if __name__ == '__main__': os.makedirs(sys.argv[2], exist_ok=True); segs = list(fetch()); log('pictures', len(segs)); main(segs, sys.argv[1], sys.argv[2])
