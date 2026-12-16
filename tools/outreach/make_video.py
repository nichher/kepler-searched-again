#!/usr/bin/env python3
"""30-second explainer video (1920x1080, 30 fps) from real Kepler data, via ffmpeg.
Usage: make_video.py DATA_DIR OUT.mp4"""
import sys, subprocess
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

D, OUTF = sys.argv[1], sys.argv[2]
FPS, W, H = 30, 1920, 1080
NAVY, INK, GOLD, SKY, GREY = '#0b1630', '#e8edf7', '#f5b942', '#6fb7ff', '#8a96b3'
plt.rcParams.update({'font.family': 'DejaVu Sans'})
k = np.load(f'{D}/k7287677.npz'); s = np.load(f'{D}/k10284655.npz')


def ppm(y, x, T):
    return (y / np.median(y[np.abs(x) > 0.75 * T]) - 1) * 1e6


def binned(x, y, w, lo=-12, hi=12):
    e = np.arange(lo, hi + w, w); i = np.digitize(x, e); c, m, er = [], [], []
    for j in range(1, len(e)):
        v = y[i == j]
        if v.size >= 3: c.append(0.5 * (e[j - 1] + e[j])); m.append(v.mean()); er.append(v.std(ddof=1) / np.sqrt(v.size))
    return np.array(c), np.array(m), np.array(er)


t, f = k['t'], (k['f'] - 1) * 1e6
P, E, T = k['new_24d_meta']; xn = k['new_24d_x_d'] * 24; yn = ppm(k['new_24d_y'], xn, T); nn = k['new_24d_n']
order = np.unique(nn)
P2, E2, T2 = k['K04815.01_meta']; xk = k['K04815.01_x_d'] * 24; yk = ppm(k['K04815.01_y'], xk, T2)
xs = s['single_raw_t'] * 24; ys = s['single_raw_pdc']; ys = (ys / np.median(ys[np.abs(xs) > 12]) - 1) * 1e6

fig = plt.figure(figsize=(W / 100, H / 100), dpi=100, facecolor=NAVY)


def ease(a): a = min(max(a, 0), 1); return a * a * (3 - 2 * a)


def txt(x, y, s, a=1, size=40, col=INK, **kw):
    fig.text(x, y, s, color=col, alpha=ease(a), fontsize=size, **kw)


def style(ax):
    ax.set_facecolor(NAVY); ax.tick_params(colors=INK, labelsize=16)
    for sp in ax.spines.values(): sp.set_color(GREY)


def frame(sec):
    fig.clf()
    if sec < 3.5:                      # S1 title
        txt(0.5, 0.58, 'Kepler watched ~200,000 stars for four years.', sec / 0.8, 52, ha='center')
        txt(0.5, 0.42, "We rebuilt NASA's planet search and ran it again.", (sec - 1.4) / 0.8, 44, GOLD, ha='center')
    elif sec < 8:                      # S2 raw light curve
        a = (sec - 3.5)
        ax = fig.add_axes((0.08, 0.2, 0.86, 0.55)); style(ax)
        upto = t.min() + (t.max() - t.min()) * ease(a / 2.5)
        w = t <= upto
        ax.plot(t[w], f[w], ',', color=INK, alpha=0.5)
        ax.set_xlim(t.min() - 10, t.max() + 10); ax.set_ylim(-2000, 2000)
        ax.set_xlabel('days (2009 to 2013)', color=INK, fontsize=18); ax.set_ylabel('brightness (ppm)', color=INK, fontsize=18)
        txt(0.08, 0.86, 'One Sun-like star, KIC 7287677. Four years of brightness.', a / 0.6, 36)
        txt(0.08, 0.80, 'Hidden in this noise: a dip of 0.012%, once every 24.25 days.', (a - 1.8) / 0.6, 30, GOLD)
    elif sec < 18:                     # S3 stacking
        a = sec - 8
        nshow = max(1, int(round(len(order) * ease(a / 8.0))))
        w = np.isin(nn, order[:nshow])
        ax = fig.add_axes((0.08, 0.16, 0.6, 0.62)); style(ax)
        ax.plot(xn[w], yn[w], '.', ms=3, color=GREY, alpha=0.35)
        if nshow >= 3:
            c, m, er = binned(xn[w], yn[w], 0.75)
            ax.errorbar(c, m, er, fmt='o', ms=9, color=GOLD, ecolor=GOLD, elinewidth=2)
        ax.axhline(0, color=GREY, lw=1); ax.set_xlim(-12.5, 12.5); ax.set_ylim(-700, 600)
        if nshow >= 20: ax.set_ylim(-700 + 400 * ease((nshow - 20) / 25), 600 - 350 * ease((nshow - 20) / 25))
        ax.set_xlabel('hours from mid-transit', color=INK, fontsize=18); ax.set_ylabel('ppm', color=INK, fontsize=18)
        txt(0.08, 0.86, 'Stack every 24.25-day orbit on top of the last...', a / 0.6, 36)
        txt(0.72, 0.62, f'{nshow}', 1, 96, GOLD, weight='bold')
        txt(0.72, 0.56, 'transits stacked', 1, 28)
        txt(0.72, 0.40, 'A dip 120 ppm deep\nand 5.5 hours long\nrises out of the noise.', (a - 7.2) / 0.8, 30, GOLD, va='top', linespacing=1.4)
    elif sec < 22:                     # S4 next to the known candidate
        a = sec - 18
        for i, (x, y, col, ttl) in enumerate(((xk, yk, SKY, 'Already listed by NASA: 18.37 days'), (xn, yn, GOLD, 'New, in no NASA list: 24.25 days'))):
            ax = fig.add_axes((0.07 + 0.47 * i, 0.2, 0.41, 0.52)); style(ax)
            c, m, er = binned(x, y, 0.75)
            ax.errorbar(c, m, er, fmt='o', ms=8, color=col, ecolor=col, elinewidth=2)
            ax.axhline(0, color=GREY, lw=1); ax.set_xlim(-12.5, 12.5); ax.set_ylim(-280, 180)
            ax.set_title(ttl, color=col, fontsize=24, pad=12, alpha=ease((a - 0.8 * i) / 0.5))
            ax.set_xlabel('hours', color=INK, fontsize=16)
        txt(0.07, 0.86, 'Two small signals on one star. About Earth-sized, if real.', a / 0.6, 36)
        txt(0.07, 0.07, 'Why NASA missed it (best guess): once the first signal is removed, it is barely above the search threshold.', (a - 1.5) / 0.6, 22, GREY)
    elif sec < 25.5:                   # S5 single transit
        a = sec - 22
        ax = fig.add_axes((0.08, 0.2, 0.55, 0.55)); style(ax)
        upto = -80 + 140 * ease(a / 1.8); w = xs <= upto
        ax.plot(xs[w], ys[w], 'o', ms=5, color=INK, alpha=0.8)
        ax.set_xlim(-80, 60); ax.set_ylim(-2200, 1300)
        ax.set_xlabel('hours', color=INK, fontsize=18); ax.set_ylabel('ppm', color=INK, fontsize=18)
        txt(0.08, 0.86, 'Another star, KIC 10284655: one dip, seen once.', a / 0.6, 36)
        txt(0.67, 0.62, "NASA's search needs\nat least 3 transits.\nThis one happened once.", (a - 1.2) / 0.6, 30, GOLD, va='top', linespacing=1.4)
    else:                              # S6 end card
        a = sec - 25.5
        txt(0.5, 0.70, 'Signals of interest, not confirmed planets.', a / 0.6, 48, ha='center', weight='bold')
        txt(0.5, 0.58, 'Next: false-alarm tests across every star, then telescope follow-up.', (a - 0.6) / 0.6, 30, GREY, ha='center')
        txt(0.5, 0.42, "NASA's Kepler search, rebuilt for rented GPUs: about 350x cheaper.", (a - 1.2) / 0.6, 32, ha='center')
        txt(0.5, 0.30, 'Open code and data:  github.com/nichher/kepler-tps-rewrite', (a - 1.8) / 0.6, 34, GOLD, ha='center')
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())[:, :, :3]


cmd = ['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(FPS), '-i', '-',
       '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '20', '-preset', 'medium', '-movflags', '+faststart', OUTF]
p = subprocess.Popen(cmd, stdin=subprocess.PIPE)
for i in range(30 * FPS):
    p.stdin.write(frame(i / FPS).tobytes())
p.stdin.close(); p.wait()
print('wrote', OUTF, p.returncode)
