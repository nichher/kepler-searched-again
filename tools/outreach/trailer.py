"""Sci-fi trailer look and sound shared by make_promo.py and make_repo_promo.py.

Visual: cold open, letterbox, teal/orange grade, film grain, anamorphic streaks,
chromatic split on hits. Audio: synthesized trailer score (braams, sub booms,
reverse swells, Shepard risers, heartbeat sub pulses, reverb). numpy + PIL only.
"""
import numpy as np
from PIL import Image, ImageDraw, ImageFont

SR = 44100
_rng = np.random.default_rng(11)

# ======================================================================= text
_fc = {}
def _font(path, px):
    k = (path, int(px))
    if k not in _fc: _fc[k] = ImageFont.truetype(path, max(int(px), 6))
    return _fc[k]

def tracked_mask(s, path, px, track):
    """L-mode image of centred multi-line text with letter spacing `track` (fraction of px)."""
    fnt = _font(path, px)
    lines = s.split('\n'); sp = px * track; lh = px * 1.12
    widths = [sum(fnt.getlength(ch) for ch in ln) + sp * max(len(ln) - 1, 0) for ln in lines]
    asc, desc = fnt.getmetrics()
    w = int(max(widths) + 40); h = int(lh * (len(lines) - 1) + asc + desc + 40)
    im = Image.new('L', (w, h), 0); dr = ImageDraw.Draw(im)
    for j, ln in enumerate(lines):
        x = (w - widths[j]) / 2; y = 20 + j * lh
        for ch in ln:
            dr.text((x, y), ch, font=fnt, fill=255)
            x += fnt.getlength(ch) + sp
    return im

def tracked_width(s, path, px, track):
    fnt = _font(path, px)
    return max(sum(fnt.getlength(ch) for ch in ln) + px * track * max(len(ln) - 1, 0) for ln in s.split('\n'))

# ============================================================== cold open
def cold_open(W, H, U, now, vert, lines, font_path, dur):
    """Black screen, faint drifting stars, two tracked lines that fade in and flicker out."""
    c = np.zeros((H, W, 3), np.float32)
    r = np.random.default_rng(5); n = 900
    sx, sy, sb = r.uniform(0, W, n), r.uniform(0, H, n), r.uniform(0.2, 1, n) ** 3
    sx = (sx + now * 6 * U) % W
    ok = (sx < W - 1) & (sy < H - 1)
    np.add.at(c, (sy[ok].astype(int), sx[ok].astype(int)), (sb[ok] * 200 * min(1, now / 1.5))[:, None] * np.array([0.8, 0.9, 1.0]))
    seg = dur / len(lines)
    for i, s in enumerate(lines):
        a = now - i * seg
        if a < 0 or a > seg: continue
        al = min(1, a / 0.7) * (1 - min(1, max(0, (a - (seg - 0.45)) / 0.3)))
        if a > seg - 0.45: al *= 0.6 + 0.4 * (int(now * 30) % 2)       # flicker out
        txt = s.replace('|', '\n' if vert else ' ')
        px = 58 * U
        tk = 0.2 if vert else 0.35
        while tracked_width(txt, font_path, px, tk) > W * 0.86 and px > 12: px *= 0.94
        m = np.asarray(tracked_mask(txt, font_path, px, tk), np.float32) / 255 * al
        y0 = int(H / 2 - m.shape[0] / 2); x0 = int(W / 2 - m.shape[1] / 2)
        c[y0:y0 + m.shape[0], x0:x0 + m.shape[1]] += m[..., None] * np.array([215, 228, 240.])
    return c

# ================================================================== grading
class Grade:
    def __init__(self, W, H, vert, hits, big):
        self.W, self.H, self.hits, self.big = W, H, hits, big
        self.bar = int(H * 0.05) if vert else int(H * 0.07)
        yy, xx = np.mgrid[0:H, 0:W]
        self.vig = (1 - 0.55 * (((xx - W / 2) / (W / 2)) ** 2 + ((yy - H / 2) / (H / 2)) ** 2) / 2).astype(np.float32)[..., None]
        g = np.random.default_rng(9)
        self.grain = [g.normal(0, 1, (H // 2, W // 2)).astype(np.float32) for _ in range(6)]

    def _streak(self, c):
        """Anamorphic horizontal streak from bright pixels (blue tint)."""
        small = np.asarray(Image.fromarray(np.clip(c, 0, 255).astype(np.uint8)).resize((self.W // 8, self.H // 8), Image.BILINEAR), np.float32)
        lum = small.mean(2); m = np.clip((lum - 170) / 85, 0, 1)
        k = max(9, self.W // 8 // 3) | 1
        cs = np.cumsum(np.pad(m, ((0, 0), (k // 2 + 1, k // 2))), 1)
        sm = (cs[:, k:] - cs[:, :-k]) / k
        st = np.asarray(Image.fromarray(np.clip(sm * 255, 0, 255).astype(np.uint8)).resize((self.W, self.H), Image.BILINEAR), np.float32) / 255
        return st[..., None] * np.array([60, 110, 200.])

    def __call__(self, c, now, fi):
        c = c.astype(np.float32)
        c = c + 0.9 * self._streak(c)
        # chromatic split + flash on hits
        k = 0.0
        for h in self.hits:
            a = now - h
            if 0 <= a < 0.25: k = max(k, (1 - a / 0.25) * (2.0 if h in self.big else 1.0))
        if k > 0:
            s = int(10 * k)
            c[..., 0] = np.roll(c[..., 0], s, 1); c[..., 2] = np.roll(c[..., 2], -s, 1)
        # teal shadows, warm highlights, gentle S-curve
        l = c.mean(2, keepdims=True) / 255
        c = c + np.sqrt(l) * (1 - l) * np.array([-6, 6, 18.]) * 2.0 + l * l * np.array([14, 4, -10.])
        x = np.clip(c / 255, 0, 1); c = 255 * (x * x * (3 - 2 * x) * 0.35 + x * 0.65)
        c *= self.vig
        g = self.grain[fi % 6]; g = np.repeat(np.repeat(g, 2, 0), 2, 1)[:self.H, :self.W]
        c += g[..., None] * 7
        if self.bar: c[:self.bar] = 0; c[-self.bar:] = 0
        return np.clip(c, 0, 255).astype(np.uint8)

# ==================================================================== audio
def _fft_lp(x, fc, order=2):
    X = np.fft.rfft(x); f = np.fft.rfftfreq(len(x), 1 / SR)
    return np.fft.irfft(X / (1 + (f / fc) ** (2 * order)), len(x))

def _fft_hp(x, fc, order=2):
    X = np.fft.rfft(x); f = np.fft.rfftfreq(len(x), 1 / SR); f[0] = 1e-3
    return np.fft.irfft(X / (1 + (fc / f) ** (2 * order)), len(x))

def _saw(f, tt, ph=0.0):
    p = np.cumsum(f) / SR + ph if np.ndim(f) else f * tt + ph
    return 2 * (p % 1) - 1

def braam(L=4.0, f0=41.2, g=1.0):
    """Big brassy trailer horn: detuned saws, filter opening then closing, distorted, with sub."""
    n = int(L * SR); x = np.arange(n) / SR
    raw = np.zeros(n)
    for m, d in [(1, 1.0), (1, 1.006), (1, 0.994), (2, 1.003), (2, 0.997), (3, 1.002), (4, 0.999)]:
        raw += _saw(f0 * m * d, x, _rng.uniform()) / m ** 0.7
    lo, mid, hi = _fft_lp(raw, 140), _fft_lp(raw, 450), _fft_lp(raw, 1600)
    op = np.exp(-x * 1.6) * np.clip(x / 0.04, 0, 1)        # brightness envelope
    s = lo * (1 - op) + mid * op * 0.8 + hi * op ** 2 * 0.6
    env = np.clip(x / 0.03, 0, 1) * np.exp(-x * 0.75) * (1 + 0.12 * np.sin(2 * np.pi * 6 * x) * np.exp(-x))
    s = np.tanh(2.6 * s * env) * 0.55
    sub = np.sin(2 * np.pi * np.cumsum(f0 * (1 - 0.25 * (1 - np.exp(-x * 1.2)))) / SR) * np.exp(-x * 0.9) * np.clip(x / 0.02, 0, 1)
    thump = np.sin(2 * np.pi * (35 + 90 * np.exp(-x * 25)) * x) * np.exp(-x * 4)
    nz = _fft_lp(_rng.normal(0, 1, n), 900) * np.exp(-x * 9) * 0.8
    return g * (s + 0.75 * sub + 0.7 * thump + nz)

def boom(L=2.5, g=1.0):
    """Sub drop impact."""
    n = int(L * SR); x = np.arange(n) / SR
    s = np.sin(2 * np.pi * np.cumsum(28 + 110 * np.exp(-x * 9)) / SR) * np.exp(-x * 2.0)
    nz = _fft_lp(_rng.normal(0, 1, n), 2500) * np.exp(-x * 14)
    return g * (np.tanh(1.8 * s) * 0.9 + 0.6 * nz)

def hit_small(g=1.0):
    n = int(0.9 * SR); x = np.arange(n) / SR
    s = np.sin(2 * np.pi * (48 + 70 * np.exp(-x * 30)) * x) * np.exp(-x * 6)
    nz = _fft_hp(_rng.normal(0, 1, n), 1500) * np.exp(-x * 40) * 0.25
    return g * (s * 0.7 + nz)

def suck(L=0.7, g=1.0):
    """Reverse swell that pulls into a hit (ends exactly at the hit)."""
    n = int(L * SR); x = np.linspace(0, 1, n)
    nz = _fft_lp(_rng.normal(0, 1, n), 3000) * x ** 3
    tone = np.sin(2 * np.pi * np.cumsum(80 + 300 * x ** 2) / SR) * x ** 4
    return g * (0.6 * nz + 0.4 * tone)

def shepard(L=3.0, g=1.0):
    """Endless-rising tension tone plus noise riser."""
    n = int(L * SR); x = np.arange(n) / SR; out = np.zeros(n)
    for k in range(7):
        oc = (k + x / L * 1.0) % 7                      # rises one octave over L
        fr = 40 * 2 ** oc
        amp = np.exp(-((oc - 3.5) / 1.6) ** 2)
        out += amp * np.sin(2 * np.pi * np.cumsum(fr) / SR)
    cres = (x / L) ** 2
    nz = _fft_hp(_rng.normal(0, 1, n), 800) * cres * 0.25
    return g * (out * 0.18 * cres + nz)

def ping(g=1.0):
    n = int(2.5 * SR); x = np.arange(n) / SR
    return g * (np.sin(2 * np.pi * 1318.5 * x) + 0.4 * np.sin(2 * np.pi * 1975.5 * x)) * np.exp(-x * 2.2) * 0.25

def reverb(x, secs=2.8, mix=0.35):
    n = int(secs * SR); t = np.arange(n) / SR
    ir = _fft_lp(_rng.normal(0, 1, n), 4000) * np.exp(-t * 6.9 / secs); ir[0] = 0
    ir /= np.sqrt((ir ** 2).sum())
    N = 1 << int(np.ceil(np.log2(len(x) + n)))
    wet = np.fft.irfft(np.fft.rfft(x, N) * np.fft.rfft(ir, N), N)[:len(x)]
    return x + mix * wet

def score(dur, open_end, braams=(), booms=(), smalls=(), sucks=(), risers=(), pings=(), pulses=(), extra=None, silences=()):
    """Mix a trailer score. Times in seconds of the full video.
    pulses: list of (t0, t1, bpm0, bpm1) heartbeat sub thumps. silences: list of (t0, t1) where the bed drops out."""
    n = int(dur * SR); tt = np.arange(n) / SR
    fx = np.zeros(n); bed = np.zeros(n)
    def add(buf, t0, sig):
        i0 = int(t0 * SR)
        if i0 < 0: sig = sig[-i0:]; i0 = 0
        L = min(len(sig), n - i0)
        if L > 0: buf[i0:i0 + L] += sig[:L]
    for t0, g in braams: add(fx, t0, braam(g=g))
    for t0, g in booms: add(fx, t0, boom(g=g))
    for t0, g in smalls: add(fx, t0, hit_small(g))
    for t0, L, g in sucks: add(fx, t0 - L, suck(L, g))
    for t1, L, g in risers: add(fx, t1 - L, shepard(L, g))
    for t0, g in pings: add(fx, t0, ping(g))
    # drone bed: low sub + dark pad, swelling over the piece
    sw = np.clip(tt / open_end, 0, 1) ** 2 * 0.6 + 0.4 * np.clip((tt - open_end) / (dur - open_end), 0, 1)
    pad = np.zeros(n)
    for f0, gg in [(32.7, .5), (65.4, .25), (49.0, .18), (98.0, .08), (130.8, .05)]:
        pad += gg * np.sin(2 * np.pi * f0 * tt + 0.5 * np.sin(2 * np.pi * 0.07 * tt + f0))
    bed += _fft_lp(pad, 400) * (0.35 + 0.25 * sw) * np.clip(tt / 1.5, 0, 1)
    for t0, t1, b0, b1 in pulses:
        t = t0
        while t < t1:
            a = (t - t0) / (t1 - t0); bpm = b0 + (b1 - b0) * a
            for d, gg in [(0.0, 1.0), (0.18, 0.6)]:
                m = int(0.5 * SR); x = np.arange(m) / SR
                add(bed, t + d, gg * (0.5 + 0.5 * a) * np.sin(2 * np.pi * (38 + 40 * np.exp(-x * 20)) * x) * np.exp(-x * 7))
            t += 60 / bpm
    duck = np.ones(n)
    for t0, t1 in silences:
        i0, i1 = int(t0 * SR), int(t1 * SR); duck[i0:i1] = 0.05
    k = int(0.03 * SR); duck = np.convolve(duck, np.ones(k) / k, 'same')
    if extra is not None:
        e = np.zeros(n); e[:min(n, len(extra))] = extra[:n]
        bed += e
    mix = reverb(fx, 3.2, 0.45) + bed * duck
    mix *= 1 - np.clip((tt - (dur - 1.2)) / 1.2, 0, 1) ** 1.5           # fade the last hit out
    mix = _fft_hp(mix, 22, 1)
    mix = np.tanh(mix / np.percentile(np.abs(mix), 99.9) * 1.3)
    mix /= np.abs(mix).max() / 0.92
    d = int(0.011 * SR)
    st = np.stack([mix, 0.85 * mix + 0.15 * np.roll(mix, d)], 1)
    return (st * 32767).astype(np.int16)
