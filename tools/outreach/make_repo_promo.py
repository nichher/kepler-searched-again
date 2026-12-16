#!/usr/bin/env python3
"""Marketing video about the whole repo (what is new in it), same style as make_promo.py.
Every number comes from README.md, FREEZE.md, candidates/README.md or docs/background_stars.md.
Usage: make_repo_promo.py DATA_DIR OUT.mp4 [--vertical] [--stills]"""
import sys, subprocess, wave, os, tempfile
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trailer as TR

D, OUTF = sys.argv[1], sys.argv[2]
VERT = '--vertical' in sys.argv
W, H = (1080, 1920) if VERT else (1920, 1080)
FPS, DUR = 30, 33.0
OPEN = 4.0; TOTAL = DUR + OPEN          # 4 s cold open before the main cut
U = min(W, H) / 1080.0                       # size unit
FB = '/usr/share/fonts/opentype/inter/InterDisplay-Black.otf'
FM = '/usr/share/fonts/opentype/inter/InterDisplay-SemiBold.otf'
if not os.path.exists(FM):
    FM = '/usr/share/fonts/opentype/inter/InterDisplay-Medium.otf'
GOLD = np.array([255, 190, 40.]); WHITE = np.array([255, 255, 255.]); CYAN = np.array([90, 200, 255.])
rng = np.random.default_rng(7)

# ---------------- data ----------------
k = np.load(f'{D}/k7287677.npz')
t, f = k['t'], (k['f'] - 1) * 1e6
P, E, T = k['new_24d_meta']
xn = k['new_24d_x_d'] * 24; nn = k['new_24d_n']
yn = (k['new_24d_y'] / np.median(k['new_24d_y'][np.abs(xn) > 0.75 * T]) - 1) * 1e6
ids = np.unique(nn); NTR = len(ids)
rank = np.searchsorted(ids, nn)              # 0..NTR-1 per point

# ---------------- helpers ----------------
def ease(a): a = np.clip(a, 0, 1); return a * a * (3 - 2 * a)
def eout(a): a = np.clip(a, 0, 1); return 1 - (1 - a) ** 3
def ein(a): a = np.clip(a, 0, 1); return a ** 2.2

_fc = {}
def font(path, px):
    key = (path, int(px))
    if key not in _fc: _fc[key] = ImageFont.truetype(path, int(px))
    return _fc[key]

_dd = ImageDraw.Draw(Image.new('L', (8, 8)))
def bbox(s, fnt):
    return _dd.multiline_textbbox((0, 0), s, font=fnt, align='center', spacing=int(fnt.size * 0.08))

def fit_px(s, path, px, maxw):
    while px > 10:
        b = bbox(s, font(path, px))
        if b[2] - b[0] <= maxw: return px
        px *= 0.94
    return px

def text_layer(canvas, s, cy, px, col, alpha=1.0, scale=1.0, path=FB, maxw=None, dx=0, track=0):
    """Draw centred text into float canvas (additive-ish via alpha blend)."""
    if alpha <= 0.01: return
    s = s.replace('|', '\n' if VERT else ' ')
    maxw = maxw or W * 0.9
    track = 0.0 if 'Mono' in path else (0.05 if path == FB else 0.16)   # trailer-style letter spacing
    lim = maxw / max(scale, 1e-3) if scale > 1 else maxw
    while TR.tracked_width(s, path, px, track) > lim and px > 10: px *= 0.94
    im = TR.tracked_mask(s, path, px * scale, track)
    m = np.asarray(im, np.float32) / 255 * alpha
    x0 = int(W / 2 - im.size[0] / 2 + dx); y0 = int(cy - im.size[1] / 2 + 0.06 * px * scale)
    xs0, ys0 = max(x0, 0), max(y0, 0); xs1, ys1 = min(x0 + m.shape[1], W), min(y0 + m.shape[0], H)
    if xs1 <= xs0 or ys1 <= ys0: return
    mm = m[ys0 - y0:ys1 - y0, xs0 - x0:xs1 - x0, None]
    reg = canvas[ys0:ys1, xs0:xs1]
    reg[:] = reg * (1 - mm) + np.asarray(col) * mm

def slam(canvas, s, cy, px, col, t0, now, path=FB, hold=99, maxw=None):
    """Text that slams in at t0 (overshoot scale) and fades at t0+hold."""
    a = now - t0
    if a < 0 or a > hold + 0.25: return
    sc = 1 + 0.45 * (1 - eout(a / 0.16)) if a < 0.16 else 1.0
    al = min(1, a / 0.08) * (1 - ease((a - hold) / 0.25))
    text_layer(canvas, s, cy, px, col, al, sc, path, maxw)

def shake(now, hits, amp=14):
    dx = dy = 0.0
    for h in hits:
        a = now - h
        if 0 <= a < 0.22:
            k_ = (1 - a / 0.22) * amp * U
            dx += k_ * np.sin(a * 140); dy += k_ * np.cos(a * 110)
    return int(dx), int(dy)

def glow(canvas, r=18, k=0.9):
    im = Image.fromarray(np.clip(canvas, 0, 255).astype(np.uint8))
    g = np.asarray(im.filter(ImageFilter.GaussianBlur(r * U)), np.float32)
    return canvas + k * g

def put_points(canvas, px, py, col, w=1.0, size=1):
    ok = (px >= 0) & (px < W - size) & (py >= 0) & (py < H - size)
    px, py = px[ok].astype(int), py[ok].astype(int)
    for ox in range(size):
        for oy in range(size):
            np.add.at(canvas, (py + oy, px + ox), np.asarray(col) * w)

# starfield (3D warp)
NS = 2500
sx, sy, sz = rng.uniform(-1, 1, NS), rng.uniform(-1, 1, NS), rng.uniform(0.05, 1, NS)
sb = rng.uniform(0.3, 1, NS)
def stars(canvas, now, speed):
    z = (sz - now * speed) % 1 + 0.02
    px = W / 2 + sx / z * W * 0.25; py = H / 2 + sy / z * W * 0.25
    br = sb * np.clip((1 - z) * 1.6 + 0.25, 0, 1) * 255
    ok = (px >= 0) & (px < W - 2) & (py >= 0) & (py < H - 2)
    for c in range(3):
        np.add.at(canvas[..., c], (py[ok].astype(int), px[ok].astype(int)), br[ok])
    big = ok & (z < 0.25)
    np.add.at(canvas, (py[big].astype(int) + 1, px[big].astype(int)), np.outer(br[big], [1, 1, 1]))

SUNY = H * (0.34 if VERT else 0.36)
_yy, _xx = np.mgrid[0:H, 0:W]
_R = np.hypot(_xx - W / 2, _yy - SUNY).astype(np.float32)
def sun(canvas, b, r=60):
    r = r * U
    core = np.exp(-(_R / r) ** 2) * 255 + np.exp(-_R / (r * 2.5)) * 110
    canvas += (b * core)[..., None] * np.array([1, .88, .68], np.float32)


# plot box
PX0, PX1 = W * 0.08, W * 0.92
PY0, PY1 = (H * 0.38, H * 0.66) if VERT else (H * 0.36, H * 0.80)

def lc_sweep(canvas, now, a):
    """Four-year light curve drawn left to right."""
    m_ = np.abs(f) < 1400; tt, ff = t[m_], f[m_]
    upto = t.min() + (t.max() - t.min()) * eout(a)
    w = tt <= upto
    px = PX0 + (tt[w] - t.min()) / (t.max() - t.min()) * (PX1 - PX0)
    py = (PY0 + PY1) / 2 - ff[w] / 1400 * (PY1 - PY0) / 2
    put_points(canvas, px, py, np.array([200, 230, 255.]), 0.4, 2 if U > 0.9 else 1)

def stack_plot(canvas, now, n, zoom=1.0, gold_k=1.0):
    sel = rank < n
    lim = 12 / zoom
    x, y = xn[sel], yn[sel]
    m = np.abs(x) < lim
    px = PX0 + (x[m] + lim) / (2 * lim) * (PX1 - PX0)
    ylo, yhi = -330, 200
    m &= (y > ylo) & (y < yhi)
    px = PX0 + (x[m] + lim) / (2 * lim) * (PX1 - PX0)
    py = PY0 + (yhi - y[m]) / (yhi - ylo) * (PY1 - PY0)
    put_points(canvas, px, py, WHITE, 1.0 if n < 4 else (0.55 if n < 12 else 0.32), (4 if n < 4 else 2) if U > 0.9 else 1)
    # binned curve
    e = np.linspace(-lim, lim, 27); c = 0.5 * (e[1:] + e[:-1])
    idx = np.digitize(x, e); mv = np.array([y[idx == j].mean() if (idx == j).sum() > 2 else np.nan for j in range(1, len(e))])
    if (~np.isnan(mv)).sum() > 4:                 # light 1-2-1 smoothing for display
        mf = np.where(np.isnan(mv), np.nanmean(mv), mv)
        sm = np.convolve(np.pad(mf, 1, 'edge'), [.25, .5, .25], 'valid'); mv = np.where(np.isnan(mv), np.nan, sm)
    ok = ~np.isnan(mv)
    if ok.sum() > 2:
        cx = PX0 + (c[ok] + lim) / (2 * lim) * (PX1 - PX0)
        cy = PY0 + (yhi - np.clip(mv[ok], ylo, yhi)) / (yhi - ylo) * (PY1 - PY0)
        im = Image.new('L', (W, H), 0); dr = ImageDraw.Draw(im)
        dr.line(list(zip(cx, cy)), fill=255, width=int(11 * U), joint='curve')
        g = np.asarray(im, np.float32)[..., None] / 255 * gold_k
        canvas[:] = canvas * (1 - g) + GOLD * g


FMONO = '/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf'
RED = np.array([255, 80, 80.]); GREY = np.array([90, 96, 110.])
S = dict(open=0.0, bugs=3.0, gpu=6.6, recov=10.2, all=13.6, bonus=16.8, vet=20.4, glow=24.0, sig=27.0, end=29.6)
K = dict(open1=0.3, open2=1.3, code=3.1, bugs=4.3, gpu=6.8, gpuland=8.4, recov=10.3, recov2=11.8, all=13.75,
         bonus=16.95, vet=20.5, glow=24.1, sig=27.1, end=29.7)
HITS = list(K.values())

def roll(v0, v1, t0, t1, now, log=True):
    a = ein((now - t0) / (t1 - t0))
    return v1 if now >= t1 else (v0 * (v1 / v0) ** a if log else v0 + (v1 - v0) * a)

def code_type(c, now, t0, cy):
    s = 'windowSize = windowSize--;'
    n = int(np.clip((now - t0) / 0.9, 0, 1) * len(s))
    if n <= 0: return
    shown = s[:n] + ('_' if int(now * 6) % 2 == 0 and n < len(s) else '')
    text_layer(c, shown, cy, 70 * U, CYAN, 1, 1, FMONO, maxw=W * 0.92)

rngd = np.random.default_rng(3)
MISS = 117                                     # which of the 162 dots stays dark (layout only)
def dots(c, now, t0, cy):
    cols, rows = (12, 14) if VERT else (27, 6)
    r = (W * 0.86) / cols * (0.24 if VERT else 0.32)
    gx = W * 0.07 + (np.arange(cols) + 0.5) * (W * 0.86) / cols
    gy = cy + (np.arange(rows) - (rows - 1) / 2) * r * (3.3 if VERT else 3.1)
    im = Image.new('RGB', (W, H)); dr = ImageDraw.Draw(im)
    lit = int(np.clip((now - t0) / 1.3, 0, 1) * 162)
    k_ = 0
    for j in range(rows):
        for i in range(cols):
            if k_ >= 162: break
            on = k_ < lit or (k_ > MISS and lit > MISS)
            if k_ == MISS: col = (110, 60, 60) if lit >= 162 else (50, 54, 64)
            else: col = (255, 190, 40) if (k_ < lit) else (50, 54, 64)
            dr.ellipse([gx[i] - r, gy[j] - r, gx[i] + r, gy[j] + r], fill=col)
            k_ += 1
    c += np.asarray(im, np.float32)

BX, BY = rngd.uniform(0, W, 60000), rngd.uniform(0, H, 60000)
def bonus_field(c, frac):
    n = int(60000 * frac)
    put_points(c, BX[:n], BY[:n], np.array([170, 200, 255.]), 0.55, 2 if U > 0.9 else 1)

CHECKS = ['Which pixels the dip comes from', 'Nearby stars in Gaia', 'Newer data from NASA\'s TESS',
          'NASA\'s catalogs and the literature', 'Fake signals to measure false alarms']
def checklist(c, now, t0, y0):
    for i, s in enumerate(CHECKS):
        a = (now - t0 - 0.35 * i) / 0.25
        if a <= 0: continue
        text_layer(c, '✓  ' + s, y0 + i * 92 * U, 50 * U, WHITE, min(1, a), 1, FM)

def render(now):
    c = np.zeros((H, W, 3), np.float32)
    top = H * (0.2 if VERT else 0.15); mid = H * 0.5; low = H * (0.82 if VERT else 0.88)
    big = 200 * U
    if now < S['bugs']:
        stars(c, now, 0.5 * (1 - 0.8 * ease(now / 1.8)))
        sun(c, ease(now / 0.8) * (1 - 0.35 * np.exp(-((now - 2.2) / 0.12) ** 2)))
        slam(c, "WE REBUILT|NASA'S PLANET SEARCH", H * (0.66 if VERT else 0.62), big * 0.55, WHITE, K['open1'], now)
        slam(c, 'WITH AI.', H * (0.82 if VERT else 0.78), big * 0.7, GOLD, K['open2'], now)
    elif now < S['gpu']:
        stars(c, now, 0.05)
        text_layer(c, "a line in NASA's search code:", top, 44 * U, WHITE, ease((now - S['bugs']) / 0.3) * 0.8, 1, FM)
        code_type(c, now, K['code'], top + 110 * U)
        slam(c, '11 BUGS', mid + 60 * U, big * 1.0, GOLD, K['bugs'], now)
        slam(c, "FOUND IN NASA'S CODE", mid + 230 * U, big * 0.42, WHITE, K['bugs'] + 0.15, now)
        text_layer(c, 'each one now caught by a test', low, 40 * U, CYAN, ease((now - K['bugs'] - 0.6) / 0.4), 1, FM)
    elif now < S['recov']:
        stars(c, now, 0.9 * ease((now - K['gpu']) / 0.5))
        text_layer(c, 'THE SLOWEST STEP OF THE SEARCH', top, 54 * U, CYAN, ease((now - S['gpu']) / 0.3), 1, FM)
        if now >= K['gpu']:
            v = int(round(roll(1, 2000, K['gpu'] + 0.1, K['gpuland'], now)))
            sc = 1 + (0.25 * (1 - eout((now - K['gpuland']) / 0.16)) if K['gpuland'] <= now < K['gpuland'] + 0.16 else 0)
            text_layer(c, f'{v:,}x', mid - 20 * U, big * 1.3, GOLD if now >= K['gpuland'] else WHITE, min(1, (now - K['gpu']) / 0.1), sc)
        slam(c, 'FASTER', mid + 190 * U, big * 0.55, WHITE, K['gpuland'] + 0.1, now)
        text_layer(c, 'on rented RTX 3090 gaming GPUs', low, 44 * U, CYAN, ease((now - K['gpuland'] - 0.4) / 0.4), 1, FM)
    elif now < S['all']:
        text_layer(c, 'THE TEST: FIND THE|PLANETS WE ALREADY KNOW', top, 50 * U, CYAN, ease((now - S['recov']) / 0.3), 1, FM)
        dots(c, now, K['recov'] + 0.1, mid - 60 * U)
        slam(c, '161 OF 162', H * (0.78 if VERT else 0.76), big * 0.75, GOLD, K['recov2'], now)
        text_layer(c, 'known planets found again, by rules written before the results', low + (40 if VERT else 20) * U, 38 * U, WHITE,
                   ease((now - K['recov2'] - 0.4) / 0.4) * 0.85, 1, FM)
    elif now < S['bonus']:
        stars(c, now, 0.45)
        slam(c, '~170,000 STARS', mid - 70 * U, big * 0.85, WHITE, K['all'], now)
        slam(c, 'SEARCHED AGAIN', mid + 100 * U, big * 0.6, GOLD, K['all'] + 0.2, now)
        text_layer(c, "four years of Kepler data, every target star's light", low, 40 * U, CYAN, ease((now - K['all'] - 0.6) / 0.4), 1, FM)
    elif now < S['vet']:
        frac = ein((now - K['bonus']) / 2.2)
        bonus_field(c, frac)
        v = int(round(roll(1, 406548, K['bonus'], K['bonus'] + 2.0, now)))
        text_layer(c, f'+{v:,}', mid - 70 * U, big * 0.95, GOLD, min(1, (now - K['bonus']) / 0.1), 1)
        slam(c, 'BONUS STARS', mid + 110 * U, big * 0.6, WHITE, K['bonus'] + 2.0, now)
        text_layer(c, "background stars caught in Kepler's images,|which NASA's search never looked at", low - (30 if VERT else 20) * U, 40 * U, WHITE,
                   ease((now - K['bonus'] - 2.3) / 0.4) * 0.9, 1, FM)
    elif now < S['glow']:
        stars(c, now, 0.04)
        slam(c, 'EVERY SIGNAL|CROSS-EXAMINED', top + (40 if VERT else 20) * U, big * 0.5, WHITE, K['vet'], now)
        checklist(c, now, K['vet'] + 0.5, H * (0.42 if VERT else 0.4))
    elif now < S['sig']:
        stars(c, now, 0.04)
        sun(c, 0.8 * (1 + 0.15 * np.sin((now - S['glow']) * 6)))
        slam(c, 'A SEARCH NASA|NEVER RAN', H * (0.7 if VERT else 0.74), big * 0.6, WHITE, K['glow'], now)
        text_layer(c, "the faint glow of light reflected by close-in planets", low + (40 if VERT else 20) * U, 40 * U, CYAN,
                   ease((now - K['glow'] - 0.5) / 0.4), 1, FM)
    elif now < S['end']:
        stack_plot(c, now, NTR)
        slam(c, 'FIRST SIGNALS|OF INTEREST', top + (40 if VERT else 0) * U, big * 0.5, GOLD, K['sig'], now)
        text_layer(c, 'like a possible Earth-size signal every 24.25 days.|Not a confirmed planet yet.', low - (10 if VERT else 0) * U, 40 * U, WHITE,
                   ease((now - K['sig'] - 0.4) / 0.4), 1, FM)
    else:
        stars(c, now, 0.02)
        a = now - S['end']
        slam(c, 'KEPLER,', mid - (420 if VERT else 200) * U, big * 0.62, WHITE, K['end'], now)
        slam(c, 'SEARCHED|AGAIN', mid - (150 if VERT else 70) * U, big * 0.72, GOLD, K['end'] + 0.1, now)
        text_layer(c, 'All the code and results are on GitHub.', mid + (100 if VERT else 80) * U, 42 * U, WHITE, ease((a - 0.5) / 0.4), 1, FM)
        text_layer(c, 'Signals of interest, not confirmed planets.', mid + (170 if VERT else 140) * U, 42 * U, WHITE, ease((a - 0.7) / 0.4), 1, FM)
        text_layer(c, 'github.com/nichher/kepler-tps-rewrite', mid + (290 if VERT else 250) * U, 44 * U, CYAN, ease((a - 1.0) / 0.4), 1, FM)
    c = glow(c, 16, 0.85)
    for h in HITS:
        a = now - h
        if 0 <= a < 0.12: c += (1 - a / 0.12) * 40
    c *= ease(now / 0.25) * (1 - ease((now - (DUR - 0.5)) / 0.5))
    dx, dy = shake(now, HITS)
    c = np.roll(c, (dy, dx), (0, 1))
    return np.clip(c * VIG, 0, 255).astype(np.uint8)

yy, xx = np.mgrid[0:H, 0:W]
VIG = (1 - 0.45 * (((xx - W / 2) / (W / 2)) ** 2 + ((yy - H / 2) / (H / 2)) ** 2) / 2)[..., None].astype(np.float32)

SR = 44100
def ticks():
    """Typing, counter and dot clicks (main-cut time)."""
    n = int(DUR * SR); a = np.zeros(n)
    def tick(t0, f0=2000, g=0.2):
        i0 = int(t0 * SR); L = int(0.025 * SR); x = np.arange(L) / SR
        if i0 + L < n: a[i0:i0 + L] += g * np.sin(2 * np.pi * f0 * x) * np.exp(-x * 160)
    for i in range(27): tick(K['code'] + i * 0.9 / 26, 3000, 0.12)
    for fi in np.arange(K['gpu'] + 0.2, K['gpuland'], 2 / FPS): tick(fi, 1600)
    for k_ in range(162): tick(K['recov'] + 0.1 + k_ * 1.3 / 162, 2400, 0.1)
    for fi in np.arange(K['bonus'] + 0.1, K['bonus'] + 2.0, 2 / FPS): tick(fi, 1800)
    return a

o = OPEN
BRAAMS = [(K['open1'] + o, 1.0), (K['bugs'] + o, 0.9), (K['gpuland'] + o, 1.0), (K['all'] + o, 0.95),
          (K['glow'] + o, 0.9), (K['end'] + o, 1.25)]
BOOMS = [(K[k_] + o, 0.85) for k_ in ['open2', 'recov2', 'vet', 'sig']] + [(K['bonus'] + 2.0 + o, 1.0)]
SMALLS = [(K[k_] + o, 0.7) for k_ in ['code', 'gpu', 'recov', 'bonus']] + [(K['vet'] + 0.5 + 0.35 * i + o, 0.45) for i in range(len(CHECKS))]
RISERS = [(K['gpuland'] + o, 1.6, 1.0), (K['bonus'] + 2.0 + o, 2.0, 0.9), (K['end'] + o, 2.4, 1.1)]
PULSES = [(0.6, OPEN - 0.4, 48, 60), (K['recov'] + o, K['recov2'] + o, 90, 150), (K['glow'] + o + 0.3, K['sig'] + o, 56, 84)]
SILENCES = [(OPEN - 0.35, OPEN + K['open1'] - 0.02), (K['glow'] + o - 0.35, K['glow'] + o - 0.02),
            (K['end'] + o - 0.35, K['end'] + o - 0.02)]
STILLS = [1.5, 3.2, 6.6, 9.5, 13.6, 16.6, 19.5, 23.5, 27.0, 30.0, 32.8, 36.0]

# ======================= trailer cut: cold open, grade, score =======================
GR = TR.Grade(W, H, VERT, [h + OPEN for h in HITS], set(t_ for t_, _ in BRAAMS))
OPEN_LINES = ['IN 2009, NASA LAUNCHED|THE KEPLER SPACE TELESCOPE', 'TO SEARCH FOR|OTHER EARTHS']
def frame(fi):
    now = fi / FPS
    c = TR.cold_open(W, H, U, now, VERT, OPEN_LINES, FM, OPEN) if now < OPEN else render(now - OPEN)
    return GR(c, now, fi)

def trailer_audio():
    ex = np.concatenate([np.zeros(int(OPEN * SR)), ticks() * 0.55])
    return TR.score(TOTAL, OPEN, braams=BRAAMS, booms=BOOMS, smalls=SMALLS,
                    sucks=[(t_, 0.6, 0.8) for t_, _ in BRAAMS], risers=RISERS, pings=[(0.3, 1.0), (OPEN / 2 + 0.1, 0.8)],
                    pulses=PULSES, silences=SILENCES, extra=ex)

if '--stills' in sys.argv:
    for tt_ in STILLS:
        Image.fromarray(frame(int(round(tt_ * FPS)))).save(f'{OUTF}_{tt_:05.1f}.png')
    sys.exit(0)

wav = tempfile.mktemp(suffix='.wav')
with wave.open(wav, 'wb') as wf:
    wf.setnchannels(2); wf.setsampwidth(2); wf.setframerate(SR); wf.writeframes(trailer_audio().tobytes())
if '--audio-only' in sys.argv:
    os.replace(wav, OUTF); sys.exit(0)
cmd = ['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(FPS),
       '-i', '-', '-i', wav, '-c:v', 'libx264', '-preset', 'medium', '-crf', '19', '-pix_fmt', 'yuv420p',
       '-c:a', 'aac', '-b:a', '256k', '-shortest', '-movflags', '+faststart', OUTF]
p = subprocess.Popen(cmd, stdin=subprocess.PIPE)
for i in range(int(TOTAL * FPS)):
    p.stdin.write(frame(i).tobytes())
p.stdin.close(); p.wait(); os.remove(wav)
print('wrote', OUTF)
