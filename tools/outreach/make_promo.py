#!/usr/bin/env python3
"""Short, punchy promo video for news outlets, from real Kepler data (KIC 7287677).
Bold kinetic text, fast cuts, synthesized sound. Claims match candidates/README.md:
a signal of interest, not a confirmed planet.
Usage: make_promo.py DATA_DIR OUT.mp4 [--vertical]"""
import sys, subprocess, wave, os, tempfile
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trailer as TR

D, OUTF = sys.argv[1], sys.argv[2]
VERT = '--vertical' in sys.argv
W, H = (1080, 1920) if VERT else (1920, 1080)
FPS, DUR = 30, 28.0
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

# ---------------- timeline ----------------
S = dict(b0=0.0, b1=2.3, b2=4.4, bs=6.6, bc=9.2, b3=11.8, b4=16.2, b5=18.4, b6=20.4, b7=22.4, b8=24.6)
K = dict(stars=0.35, data=2.5, nasa=4.55, ai=5.35, hrs=6.75, secs=7.8, c0=9.35, c1=10.75, hide=11.95,
         dip=16.3, every=17.1, earth=18.5, list=20.5, planet=22.55, end=24.7)
HITS = list(K.values())
NSTACK_T0, NSTACK_T1 = S['b3'] + 0.7, S['b4'] - 0.4

def nstack(now):
    a = (now - NSTACK_T0) / (NSTACK_T1 - NSTACK_T0)
    return int(np.clip(1 + (NTR - 1) * ein(a), 1, NTR))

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

def counter(canvas, n, cy):
    text_layer(canvas, f'{n} TRANSIT STACKED' if n == 1 else f'{n} TRANSITS STACKED', cy, 50 * U, CYAN, 1, 1, FM)

def render(now):
    c = np.zeros((H, W, 3), np.float32)
    top = H * (0.22 if VERT else 0.17)
    mid = H * 0.5
    low = H * (0.8 if VERT else 0.88)
    big = 200 * U
    if now < S['b1']:
        stars(c, now, 0.6 * (1 - 0.8 * ease(now / 1.6)))
        blink = 1 - 0.35 * np.exp(-((now - 1.55) / 0.12) ** 2)
        sun(c, ease(now / 0.8) * blink)
        slam(c, '200,000|STARS', H * (0.74 if VERT else 0.78), big * 1.1, WHITE, HITS[0], now)
    elif now < S['b2']:
        a = (now - S['b1']) / 1.8
        stars(c, now, 0.08)
        lc_sweep(c, now, a)
        slam(c, '4 YEARS OF|NASA DATA', top, big * 0.62, WHITE, HITS[1], now)
        text_layer(c, 'one star, KIC 7287677, as Kepler saw it', low, 40 * U, CYAN, ease((now - S['b1'] - 0.6) / 0.4), 1, FM)
    elif now < S['bs']:
        stars(c, now, 0.2)
        slam(c, "NASA'S|PLANET SEARCH", mid - (260 if VERT else 110) * U, big * 0.62, WHITE, K['nasa'], now)
        slam(c, 'REBUILT|WITH AI.', mid + (150 if VERT else 80) * U, big * 0.8, GOLD, K['ai'], now)
        text_layer(c, 'and run on rented gaming GPUs', low, 44 * U, CYAN, ease((now - K['ai'] - 0.4) / 0.4), 1, FM)
    elif now < S['bc']:
        stars(c, now, 0.35)
        text_layer(c, 'TIME TO SEARCH ONE STAR', top, 54 * U, CYAN, ease((now - S['bs']) / 0.3), 1, FM)
        text_layer(c, "NASA's code", mid - 215 * U, 44 * U, WHITE, ease((now - K['hrs']) / 0.3) * 0.8, 1, FM)
        slam(c, '10 HOURS', mid - 115 * U, big * 0.8, WHITE, K['hrs'], now)
        st = ease((now - (K['secs'] - 0.25)) / 0.2)
        if st > 0:
            fw = bbox('10 HOURS', font(FB, fit_px('10 HOURS', FB, big * 0.8, W * 0.9)))[2] * 1.06
            y0 = int(mid - 115 * U - 8 * U); x0 = int(W / 2 - fw / 2); x1 = int(x0 + fw * st)
            c[y0:y0 + int(14 * U), x0:x1] = [255, 70, 70]
        text_layer(c, 'rebuilt code', mid + 60 * U, 44 * U, WHITE, ease((now - K['secs']) / 0.3) * 0.8, 1, FM)
        slam(c, '12 SECONDS', mid + 165 * U, big * 0.8, GOLD, K['secs'], now)
        text_layer(c, 'of computer time', low, 40 * U, CYAN, ease((now - K['secs'] - 0.5) / 0.4), 1, FM)
    elif now < S['b3']:
        stars(c, now, 0.35)
        text_layer(c, 'COST TO SEARCH|ALL 200,000 STARS', top + (40 if VERT else 0) * U, 54 * U, CYAN, ease((now - S['bc']) / 0.3), 1, FM)
        if now >= K['c0']:
            v = 60000 * (170 / 60000) ** ein((now - K['c0'] - 0.25) / (K['c1'] - K['c0'] - 0.25))
            v = 170 if now >= K['c1'] else int(round(v, -1 if v < 1000 else -2))
            col = GOLD if now >= K['c1'] else WHITE
            text_layer(c, f'${v:,}', mid, big * 1.25, col, min(1, (now - K['c0']) / 0.1), 1.0 + (0.25 * (1 - eout((now - K['c1']) / 0.16)) if K['c1'] <= now < K['c1'] + 0.16 else 0))
        text_layer(c, "estimated; NASA's code on rented|computers: about $60,000", low - (40 if VERT else 0) * U, 40 * U, WHITE,
                   ease((now - K['c1'] - 0.3) / 0.4) * 0.85, 1, FM)
    elif now < S['b4']:
        n = nstack(now) if now >= NSTACK_T0 else 1
        stack_plot(c, now, n, gold_k=ease((now - NSTACK_T0) / 0.6))
        slam(c, 'SOMETHING|WAS HIDING', top, big * 0.6, WHITE, K['hide'], now)
        counter(c, n, low)
    elif now < S['b5']:
        z = 1 + 0.6 * ease((now - S['b4']) / 2.0)
        stack_plot(c, now, NTR, zoom=z)
        slam(c, 'A TINY DIP', top, big * 0.7, WHITE, K['dip'], now)
        slam(c, 'EVERY|24.25 DAYS', low - 30 * U, big * 0.55, GOLD, K['every'], now)
    elif now < S['b6']:
        stars(c, now, 0.05)
        slam(c, 'ABOUT', mid - 160 * U, big * 0.5, WHITE, K['earth'], now)
        slam(c, 'EARTH-SIZED', mid, big * 1.0, GOLD, K['earth'] + 0.12, now)
        text_layer(c, 'if it turns out to be a planet', mid + (150 if VERT else 140) * U, 46 * U, WHITE, ease((now - K['earth'] - 0.5) / 0.4), 1, FM)
    elif now < S['b7']:
        stars(c, now, 0.05)
        slam(c, "NOT ON|NASA'S LIST", mid, big * 0.78, WHITE, K['list'], now)
        text_layer(c, "NASA's catalog has a different|signal on the same star", mid + (230 if VERT else 140) * U, 40 * U, CYAN,
                   ease((now - K['list'] - 0.5) / 0.4), 1, FM)
    elif now < S['b8']:
        stars(c, now, 0.03)
        blink = 1 - 0.4 * np.exp(-((now - 23.6) / 0.14) ** 2)
        sun(c, ease((now - S['b7']) / 0.5) * blink)
        slam(c, 'A PLANET?', H * (0.7 if VERT else 0.76), big * 1.15, WHITE, K['planet'], now)
    else:
        stars(c, now, 0.02)
        a = now - S['b8']
        slam(c, 'KEPLER,', mid - (420 if VERT else 200) * U, big * 0.62, WHITE, K['end'], now)
        slam(c, 'SEARCHED|AGAIN', mid - (150 if VERT else 70) * U, big * 0.72, GOLD, K['end'] + 0.1, now)
        text_layer(c, 'A signal of interest,|not a confirmed planet.', mid + (120 if VERT else 80) * U, 42 * U, WHITE, ease((a - 0.5) / 0.4), 1, FM)
        text_layer(c, 'More checks are still running.', mid + (230 if VERT else 140) * U, 42 * U, WHITE, ease((a - 0.7) / 0.4), 1, FM)
        text_layer(c, 'nichher.github.io/kepler-tps-rewrite', mid + (340 if VERT else 250) * U, 44 * U, CYAN, ease((a - 1.0) / 0.4), 1, FM)
    c = glow(c, 16, 0.85)
    # flash on each hit
    for h in HITS:
        a = now - h
        if 0 <= a < 0.12: c += (1 - a / 0.12) * 40
    # fade in/out
    c *= ease(now / 0.25) * (1 - ease((now - (DUR - 0.5)) / 0.5))
    dx, dy = shake(now, HITS)
    c = np.roll(c, (dy, dx), (0, 1))
    # vignette
    return np.clip(c * VIG, 0, 255).astype(np.uint8)

yy, xx = np.mgrid[0:H, 0:W]
VIG = (1 - 0.45 * (((xx - W / 2) / (W / 2)) ** 2 + ((yy - H / 2) / (H / 2)) ** 2) / 2)[..., None].astype(np.float32)

# ---------------- audio ----------------
SR = 44100
def ticks():
    """Clicks for the transit counter and the cost roll (main-cut time)."""
    n = int(DUR * SR); a = np.zeros(n); prev = 1
    for fi in range(int(NSTACK_T0 * FPS), int(NSTACK_T1 * FPS) + 1):
        nv = nstack(fi / FPS)
        if nv != prev:
            i0 = int(fi / FPS * SR); L = int(0.03 * SR); x = np.arange(L) / SR
            if i0 + L < n: a[i0:i0 + L] += 0.25 * np.sin(2 * np.pi * 2400 * x) * np.exp(-x * 150)
            prev = nv
    for fi in range(int(K['c0'] * FPS) + 8, int(K['c1'] * FPS), 2):
        i0 = int(fi / FPS * SR); L = int(0.025 * SR); x = np.arange(L) / SR
        a[i0:i0 + L] += 0.18 * np.sin(2 * np.pi * 1600 * x) * np.exp(-x * 160)
    return a

o = OPEN
BRAAMS = [(K['stars'] + o, 1.0), (K['nasa'] + o, 0.9), (K['hide'] + o, 1.0), (K['planet'] + o, 1.25), (K['end'] + o, 1.1)]
BOOMS = [(K[k_] + o, 0.9) for k_ in ['data', 'ai', 'secs', 'c1', 'dip', 'earth', 'list']]
SMALLS = [(K[k_] + o, 0.8) for k_ in ['hrs', 'c0', 'every']]
RISERS = [(K['hide'] + o, 2.6, 1.0), (K['planet'] + o, 1.9, 1.1)]
PULSES = [(0.6, OPEN - 0.4, 48, 60), (NSTACK_T0 + o, NSTACK_T1 + o, 70, 140)]
SILENCES = [(OPEN - 0.35, OPEN + K['stars'] - 0.02), (K['planet'] + o - 0.45, K['planet'] + o - 0.02),
            (K['end'] + o - 0.3, K['end'] + o - 0.02)]
STILLS = [1.5, 3.2, 5.0, 9.9, 12.4, 13.9, 15.4, 18.5, 21.5, 23.5, 25.5, 27.8, 30.5]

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
