"""Test B: lines, windows, reference-free group averages, handedness, letters afterwards. Scoring pixel 0.1536 mm, fine pixel 0.0768 mm."""
import numpy as np
from scipy import ndimage as nd
PX = .1536; W = 28; RX, RY = 9, 4; K = 40; ROUNDS = 20; CELL = .192
yy, xx = np.mgrid[:W, :W] - (W - 1) / 2
MASK = (1 / (1 + np.exp((np.hypot(yy, xx) - 11.0) / 1.0))).astype(np.float32)          # soft round mask, 3.4 mm across
MW = MASK / MASK.sum()

# ---------- lines ----------
def period(P, cov, lo=5.5, hi=7.5):
    n = P.shape[1] // 65; f = 1 / np.arange(hi, lo, -.02); H = P.shape[0]; y = np.arange(H) * PX; acc = 0
    E = np.exp(-2j * np.pi * y[:, None] * f)
    for k in range(n):
        a, m = P[:, k * 65:(k + 1) * 65], cov[:, k * 65:(k + 1) * 65]; c = m.sum(1)
        if (c > 30).mean() < .5: continue
        p = np.where(c > 30, (a * m).sum(1) / np.maximum(c, 1), 0); w = (c > 30).astype(float); b = nd.gaussian_filter1d(p, 4 / PX) / np.maximum(nd.gaussian_filter1d(w, 4 / PX), 1e-3); p = (p - b) * w
        acc = acc + np.abs(p @ E) ** 2 / max((p ** 2).sum(), 1e-9)
    return float(f[np.argmax(acc)]) if n and np.ndim(acc) else 1 / 6.3

def phase(P, cov, f, use=None):
    """local line phase field; cos(phase)=1 on a line. use: columns that may contribute"""
    m = cov.astype(np.float32); m = m if use is None else m * use[None]
    s = 4 / PX; b = nd.gaussian_filter(P * m, s) / np.maximum(nd.gaussian_filter(m, s), 1e-3); z = np.exp(-2j * np.pi * f * PX * np.arange(P.shape[0]))[:, None] * ((P - b) * m)
    g = lambda a: nd.zoom(nd.gaussian_filter(nd.uniform_filter(a.astype(np.float32), 8)[4::8, 4::8], (10 / PX / 8, 15 / PX / 8)), 8, order=1)[:P.shape[0], :P.shape[1]]
    hp, wp = -P.shape[0] % 8, -P.shape[1] % 8; z = np.pad(z, ((0, hp), (0, wp))); A = g(z.real) + 1j * g(z.imag)
    return 2 * np.pi * f * PX * np.arange(P.shape[0])[:, None] + np.angle(A)

def centres(ph, cov, gap=False, step=9, need=.9):
    """window centres on the lines (or halfway between)"""
    c = np.cos(ph) * (-1 if gap else 1); H, Wd = c.shape; full = nd.uniform_filter(cov.astype(np.float32), W); out = []
    for x in range(W, Wd - W, step):
        v = c[:, x]; k = np.flatnonzero((v[1:-1] > .9) & (v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:])) + 1; k = k[(k > W) & (k < H - W)]; out += [(y, x) for y in k if full[y, x] > need]
    return np.array(out, int).reshape(-1, 2)

def rows_rival(P, cov, f):
    """phase from even 10 mm stripes, contrast in odd ones, and the reverse. returns block contrasts"""
    s = int(10 / PX); st = (np.arange(P.shape[1]) // s) % 2; out = []
    for h in (0, 1):
        ph = phase(P, cov, f, (st == h).astype(np.float32)); c = np.cos(ph)
        for k in range(P.shape[1] // s):
            if k % 2 == h: continue
            for y in range(0, P.shape[0] - 150, 164):
                sl = np.s_[y:y + 164, k * s:(k + 1) * s]; m = cov[sl]; on, off = m & (c[sl] > .5), m & (c[sl] < -.5)
                if on.sum() > 1000 and off.sum() > 1000: out.append(P[sl][on].mean() - P[sl][off].mean())
    return out

# ---------- clustering ----------
def big(P, c, ry=RY, rx=RX):
    """(n, W+2ry, W+2rx) patches around centres"""
    a = np.arange(W + 2 * ry) - (W // 2 + ry); b = np.arange(W + 2 * rx) - (W // 2 + rx); return P[(c[:, 0, None, None] + a[None, :, None]), (c[:, 1, None, None] + b[None, None])]

def norm(T):
    """masked zero mean, unit masked norm. T (...,W,W)"""
    T = T - (T * MW).sum((-1, -2), keepdims=True); return T / np.sqrt(np.maximum((T * T * MW).sum((-1, -2), keepdims=True), 1e-9))

def shifted(T):
    """bank of masked templates at every shift, (K*S, big pixels)"""
    S = [(i, j) for i in range(2 * RY + 1) for j in range(2 * RX + 1)]; out = np.zeros((len(T), len(S), W + 2 * RY, W + 2 * RX), np.float32); t = T * MW
    for s, (i, j) in enumerate(S): out[:, s, i:i + W, j:j + W] = t
    return out.reshape(len(T) * len(S), -1), S

def localsd(B):
    """masked standard deviation of every patch at every shift, (n,S)"""
    n = len(B); M = np.zeros(((2 * RY + 1) * (2 * RX + 1), W + 2 * RY, W + 2 * RX), np.float32); s = 0
    for i in range(2 * RY + 1):
        for j in range(2 * RX + 1): M[s, i:i + W, j:j + W] = MW; s += 1
    M = M.reshape(len(M), -1); F = B.reshape(n, -1); m1 = F @ M.T; m2 = (F * F) @ M.T; return np.sqrt(np.maximum(m2 - m1 * m1, 1e-6))

def cut(B, sh):
    n = len(B); i, j = sh[:, 0], sh[:, 1]; a = np.arange(W); return B[np.arange(n)[:, None, None], i[:, None, None] + a[None, :, None], j[:, None, None] + a[None, None]]

def cluster(B, seed, rounds=ROUNDS, bs=4096):
    """reference-free: random starting averages, no letter shapes. returns group, shift, score, averages"""
    r = np.random.default_rng(seed); n = len(B); sd = localsd(B); mid = np.array([[RY, RX]]); T = np.stack([cut(B[i], np.repeat(mid, len(i), 0)).mean(0) for i in (r.choice(n, min(200, n // 4), replace=False) for _ in range(K))])
    F = B.reshape(n, -1)
    for it in range(rounds):
        bank, S = shifted(norm(T)); g = np.empty(n, int); s = np.empty(n, int); v = np.empty(n, np.float32)
        for a in range(0, n, bs):
            q = (F[a:a + bs] @ bank.T).reshape(-1, K, len(S)) / sd[a:a + bs, None]; q = q.reshape(len(q), -1); k = q.argmax(1); v[a:a + bs] = q[np.arange(len(q)), k]; g[a:a + bs], s[a:a + bs] = k // len(S), k % len(S)
        sh = np.array(S)[s]; X = norm(cut(B, sh)); cnt = np.bincount(g, minlength=K); T = np.zeros((K, W * W), np.float32); o = np.argsort(g, kind='stable'); e = np.r_[0, np.cumsum(cnt)]
        for k in range(K):
            if cnt[k] >= 20: T[k] = X[o[e[k]:e[k + 1]]].reshape(-1, W * W).mean(0)
            else: T[k] = norm(X[r.choice(n, min(200, n // 4), replace=False)].mean(0)).ravel()        # empty group restarts from a random average
        T = T.reshape(K, W, W)
    return g, sh, v

def dedupe(c, seg, g, sh, v):
    """within a group keep one of windows whose aligned centres are within 9 pixels"""
    y, x = c[:, 0] + sh[:, 0] - RY, c[:, 1] + sh[:, 1] - RX; keep = np.zeros(len(c), bool); seen = {}
    for i in np.argsort(-v):
        cy, cx = y[i] // 9, x[i] // 9; key = (g[i], seg[i]); ok = True
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for (p, q) in seen.get(key + (cy + a, cx + b), ()):
                    if (p - y[i]) ** 2 + (q - x[i]) ** 2 <= 81: ok = False
        if ok: keep[i] = True; seen.setdefault(key + (cy, cx), []).append((y[i], x[i]))
    return keep

def averages(B, g, sh, keep):
    X = norm(cut(B, sh)); T = np.zeros((K, W, W), np.float32); n = np.zeros(K, int)
    for k in range(K):
        m = (g == k) & keep; n[k] = m.sum()
        if n[k]: T[k] = X[m].mean(0)
    return T, n

# ---------- comparisons ----------
def match(A, B, R=5):
    """best masked correlation of every A with every B over shifts of B; A,B (n,W,W) -> (nA,nB)"""
    P = np.pad(B, ((0, 0), (R, R), (R, R)), mode='edge'); best = np.full((len(A), len(B)), -1.); At = (norm(A) * MW).reshape(len(A), -1)
    for i in range(2 * R + 1):
        for j in range(2 * R + 1): best = np.maximum(best, At @ norm(P[:, i:i + W, j:j + W]).reshape(len(B), -1).T)
    return best

def handed(T1, n1, T2, n2, minn=20):
    a, b = n1 >= minn, n2 >= minn; A, B = T1[a], T2[b]
    if len(A) < 3 or len(B) < 3: return 0., 0.
    S, M = match(A, B), match(A, B[:, :, ::-1]); w1, w2 = n1[a] / n1[a].sum(), n2[b] / n2[b].sum()
    return float(.5 * (w1 @ (S.max(1) - M.max(1)) + w2 @ (S.max(0) - M.max(0)))), float(.5 * (w1 @ S.max(1) + w2 @ S.max(0)))

# ---------- letters (used only after the averages are fixed) ----------
def arc(cx, cy, rx, ry, a0, a1, n=24): t = np.radians(np.linspace(a0, a1, n)); return [(cx + rx * np.cos(u), cy - ry * np.sin(u)) for u in t]
def _letters():
    L = {}
    L['Α'] = [[(0, 1), (.5, 0), (1, 1)], [(.2, .65), (.8, .65)]]; L['Β'] = [[(.1, 0), (.1, 1)], [(.1, 0)] + arc(.1, .24, .65, .24, 90, -90) + arc(.1, .74, .8, .26, 90, -90)]
    L['Γ'] = [[(.1, 1), (.1, 0), (.9, 0)]]; L['Δ'] = [[(0, 1), (.5, 0), (1, 1), (0, 1)]]; L['Ε'] = [arc(.6, .5, .55, .5, 50, 310), [(.1, .5), (.8, .5)]]
    L['Ζ'] = [[(.05, 0), (.95, 0), (.05, 1), (.95, 1)]]; L['Η'] = [[(.05, 0), (.05, 1)], [(.95, 0), (.95, 1)], [(.05, .5), (.95, .5)]]; L['Θ'] = [arc(.5, .5, .5, .5, 0, 360), [(.05, .5), (.95, .5)]]
    L['Ι'] = [[(.5, 0), (.5, 1)]]; L['Κ'] = [[(.1, 0), (.1, 1)], [(.9, 0), (.1, .5), (.9, 1)]]; L['Λ'] = [[(0, 1), (.5, 0), (1, 1)]]; L['Μ'] = [[(0, 1), (.15, 0), (.5, .7), (.85, 0), (1, 1)]]
    L['Ν'] = [[(.05, 1), (.05, 0), (.95, 1), (.95, 0)]]; L['Ξ'] = [[(.05, 0), (.95, 0)], [(.15, .5), (.85, .5)], [(.05, 1), (.95, 1)]]; L['Ο'] = [arc(.5, .5, .45, .45, 0, 360)]; L['Π'] = [[(.1, 1), (.1, 0), (.9, 0), (.9, 1)]]
    L['Ρ'] = [[(.2, 0), (.2, 1.2)], [(.2, 0)] + arc(.2, .27, .6, .27, 90, -90)]; L['Σ'] = [arc(.6, .5, .55, .5, 50, 310)]; L['Τ'] = [[(0, 0), (1, 0)], [(.5, 0), (.5, 1)]]; L['Υ'] = [[(0, 0), (.5, .5), (1, 0)], [(.5, .5), (.5, 1)]]
    L['Φ'] = [arc(.5, .5, .5, .3, 0, 360), [(.5, -.2), (.5, 1.2)]]; L['Χ'] = [[(0, 0), (1, 1)], [(1, 0), (0, 1)]]; L['Ψ'] = [arc(.5, .1, .48, .5, 180, 360), [(.5, -.1), (.5, 1.1)]]
    L['Ω'] = [arc(.25, .5, .25, .5, 130, 360, 20) + arc(.75, .5, .25, .5, 180, 410, 20)]
    return L
LET = _letters(); NAMES = list(LET); COMMON = list('ΑΕΟΙΝΤΣΗ'); ONE = list('ΒΓΕΚΝΡΣ'); SIZES = [(h, a) for h in (2.4, 2.8, 3.2) for a in (.8, 1.05)]
def draw(strokes, h, asp, thick=.42):
    im = np.zeros((W * 4, W * 4), np.float32); s = h / PX * 4
    for st in strokes:
        p = np.array(st, float)
        for a, b in zip(p[:-1], p[1:]):
            n = int(np.hypot(*(b - a)) * s) + 2; t = np.linspace(0, 1, n)[:, None]; q = a + (b - a) * t; x = np.round((q[:, 0] - .5) * s * asp + W * 2).astype(int); y = np.round((q[:, 1] - .5) * s + W * 2).astype(int); k = (x >= 0) & (x < W * 4) & (y >= 0) & (y < W * 4); im[y[k], x[k]] = 1
    r = int(thick / PX * 4 / 2); a, b = np.mgrid[-r:r + 1, -r:r + 1]; im = nd.binary_dilation(im > 0, a * a + b * b <= r * r).astype(np.float32); return nd.gaussian_filter(im, 3).reshape(W, 4, W, 4).mean((1, 3))
def bank(): return np.stack([draw(LET[l], h, a) for l in NAMES for h, a in SIZES])

def fit(T, mirror=False):
    """best fit of each letter to each average, (n,24)"""
    B = bank(); B = B[:, :, ::-1] if mirror else B; return match(T, B).reshape(len(T), len(NAMES), len(SIZES)).max(2)

def letters(T1, n1, T2, n2, minn=20):
    """held-out letter scores: choose in one half, find its double by picture likeness, score the double"""
    res = {l: [] for l in NAMES}
    for A, na, B, nb in ((T1, n1, T2, n2), (T2, n2, T1, n1)):
        A, B = A[na >= minn], B[nb >= minn]
        if len(A) < 3 or len(B) < 3: continue
        fa, fb, mb, S = fit(A), fit(B), fit(B, True), match(A, B)
        for q, l in enumerate(NAMES):
            j = S[fa[:, q].argmax()].argmax(); res[l].append((fb[j, q], fb[j, q] - mb[j, q], int((fb[j] > fb[j, q]).sum()) + 1))
    return {l: dict(fit=float(np.mean([a[0] for a in v])), minus_mirror=float(np.mean([a[1] for a in v])), rank=float(np.mean([a[2] for a in v]))) for l, v in res.items() if v}

# ---------- added before any real data (DEVIATIONS.md): soft assignment and a fair letter handedness ----------
def soft(B, seed, rounds=30, bs=2048):
    """maximum-likelihood group averages: every window is shared between groups and shifts by probability. Flat background, white noise, noise level fitted."""
    r = np.random.default_rng(seed); n = len(B); mu = B.mean(); F = (B - mu).reshape(n, -1).astype(np.float32); mid = np.array([[RY, RX]]); X0 = cut(B - mu, np.repeat(mid, n, 0))
    T = np.stack([X0[r.choice(n, min(200, n // 4), replace=False)].mean(0) for _ in range(K)]).astype(np.float32); s2 = float(F.var()); lp = np.full(K, -np.log(K)); S = [(i, j) for i in range(2 * RY + 1) for j in range(2 * RX + 1)]; ns = len(S); H, Wd = W + 2 * RY, W + 2 * RX; ll = []
    for it in range(rounds):
        heat = max(1.0, 3.0 * .8 ** it); bk, _ = shifted(T); bk = bk * float(MASK.sum()); pen = (T * T * MASK).sum((1, 2)) / 2; acc = np.zeros((K * ns, H * Wd), np.float32); cnt = np.zeros(K * ns); tot = 0.; expl = 0.
        for a in range(0, n, bs):
            q = F[a:a + bs] @ bk.T; q -= np.repeat(pen, ns)[None]; e = q.copy(); q /= s2 * heat; q += np.repeat(lp, ns)[None]; m = q.max(1, keepdims=True); q = np.exp(q - m); z = q.sum(1, keepdims=True); q /= z; tot += float((m + np.log(z)).sum()); expl += float((q * e).sum()); acc += q.T @ F[a:a + bs]; cnt += q.sum(0)
        A = acc.reshape(K, ns, H, Wd); T = np.zeros((K, W, W), np.float32); nk = cnt.reshape(K, ns).sum(1)
        for s, (i, j) in enumerate(S): T += A[:, s, i:i + W, j:j + W]
        T /= np.maximum(nk, 1e-3)[:, None, None] + 5; lp = np.log((nk + 1) / (n + K)); ll.append(tot / n)
        s2 = max(float(F.var()) - 2 * expl / n / (H * Wd), .05 * float(F.var()))
    return T, nk, ll

def letter_hand(T1, n1, T2, n2, minn=20):
    """for each one-handed letter: best fit over ALL groups minus best fit of the mirrored letter over all groups; mean of both halves"""
    o = []
    for T, n in ((T1, n1), (T2, n2)):
        T = T[n >= minn]
        if len(T) < 3: return {l: 0. for l in NAMES}
        o.append(fit(T).max(0) - fit(T, True).max(0))
    return dict(zip(NAMES, np.mean(o, 0).tolist()))
