#!/usr/bin/env python3
"""Figures for the public results page (site/) from the files tools/outreach/export_lc.py writes.
Usage: make_figures.py DATA_DIR OUT_DIR"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

D, O = sys.argv[1], sys.argv[2]
os.makedirs(O, exist_ok=True)
NAVY, INK, GOLD, SKY, GREY = '#0b1630', '#e8edf7', '#f5b942', '#6fb7ff', '#8a96b3'


def binned(x, y, w):
    e = np.arange(x.min(), x.max() + w, w)
    i = np.digitize(x, e)
    c, m, s = [], [], []
    for k in range(1, len(e)):
        v = y[i == k]
        if v.size >= 5:
            c.append(0.5 * (e[k - 1] + e[k])); m.append(v.mean()); s.append(v.std(ddof=1) / np.sqrt(v.size))
    return np.array(c), np.array(m), np.array(s)


def ppm(y, x, T):
    base = np.median(y[np.abs(x) > 0.75 * T])
    return (y / base - 1) * 1e6


def trapezoid(x, depth, T14, Tflat):
    a = np.abs(x)
    m = np.zeros_like(x)
    m[a <= Tflat / 2] = -depth
    r = (a > Tflat / 2) & (a < T14 / 2)
    m[r] = -depth * (T14 / 2 - a[r]) / ((T14 - Tflat) / 2)
    return m


k = np.load(f'{D}/k7287677.npz')
s = np.load(f'{D}/k10284655.npz')
k7 = np.load(f'{D}/kepler7.npz')

# ---------- hero (marketing, dark) ----------
plt.rcParams.update({'font.family': 'DejaVu Sans'})
fig, axs = plt.subplots(1, 2, figsize=(16, 7.2), facecolor=NAVY, sharey=True)
for ax, lab, col, title in ((axs[0], 'K04815.01', SKY, 'Known: NASA candidate K04815.01, 18.37 days'),
                            (axs[1], 'new_24d', GOLD, 'New signal of interest, 24.25 days')):
    P, E, T = k[lab + '_meta']; x = k[lab + '_x_d'] * 24; y = ppm(k[lab + '_y'], x, T)
    ax.set_facecolor(NAVY)
    ax.plot(x, y, '.', ms=2, color=GREY, alpha=0.25)
    c, m, e = binned(x, y, 0.75)
    ax.errorbar(c, m, e, fmt='o', ms=6, color=col, ecolor=col, elinewidth=1.2, capsize=0)
    ax.axhline(0, color=GREY, lw=0.8, alpha=0.6)
    ax.set_ylim(-420, 320); ax.set_xlim(-13, 13)
    ax.set_title(title, color=INK, fontsize=17, pad=12)
    ax.set_xlabel('hours from mid-transit', color=INK, fontsize=13)
    ax.tick_params(colors=INK, labelsize=11)
    for sp in ax.spines.values(): sp.set_color(GREY)
axs[0].set_ylabel('brightness change (parts per million)', color=INK, fontsize=13)
fig.suptitle('KIC 7287677: two tiny, repeating dips on one Sun-like star', color=INK, fontsize=22, y=0.99)
fig.text(0.5, 0.005, 'Kepler data, all transits stacked. Gold: found by our rerun of NASA\'s search; not in any NASA list. '
         'Signal of interest, not a confirmed planet.', color=GREY, ha='center', fontsize=12)
fig.tight_layout(rect=(0, 0.04, 1, 0.95))
fig.savefig(f'{O}/hero.png', dpi=110, facecolor=NAVY); plt.close(fig)

# ---------- scientist figures (light) ----------
plt.rcParams.update(plt.rcParamsDefault); plt.rcParams.update({'font.size': 10})
fig, axs = plt.subplots(2, 2, figsize=(12, 8))
t, f = k['t'], k['f']
ax = axs[0, 0]; ax.plot(t, (f - 1) * 1e6, ',', color='k', alpha=0.4)
for lab, col in (('new_24d', 'C1'), ('K04815.01', 'C0')):
    P, E, T = k[lab + '_meta']; n = np.arange(int((t.min() - E) / P) - 1, int((t.max() - E) / P) + 2)
    tc = E + n * P; tc = tc[(tc > t.min()) & (tc < t.max())]
    ax.plot(tc, np.full(tc.size, 1500 if col == 'C1' else 1800), '|', color=col, ms=8)
ax.set_ylim(-2500, 2300); ax.set_xlabel('MJD'); ax.set_ylabel('PDCSAP flux - 1 (ppm)')
ax.set_title('KIC 7287677, Q1-Q17 PDCSAP (quality 0); ticks: predicted transits')
for ax, lab, col, ttl in ((axs[0, 1], 'new_24d', 'C1', 'New: P 24.2479 d, MJD 54982.0279'),
                          (axs[1, 0], 'K04815.01', 'C0', 'K04815.01: P 18.3722 d (DR25 candidate)')):
    P, E, T = k[lab + '_meta']; x = k[lab + '_x_d'] * 24; y = ppm(k[lab + '_y'], x, T)
    nt = len(np.unique(k[lab + '_n']))
    ax.plot(x, y, '.', ms=1.5, color='0.6')
    c, m, e = binned(x, y, 0.5)
    ax.errorbar(c, m, e, fmt='o', ms=4, color=col)
    if lab == 'new_24d':
        xx = np.linspace(-12, 12, 800); ax.plot(xx, trapezoid(xx, 122, 5.5, 4.3), 'k-', lw=1, label='trapezoid, 122 ppm, T14 5.5 h (fit: batman, b<0.9)')
        ax.legend(loc='lower left', fontsize=8)
    ax.axhline(0, color='k', lw=0.5); ax.set_ylim(-450, 350); ax.set_xlim(-14, 14)
    ax.set_xlabel('hours from mid-transit'); ax.set_ylabel('ppm')
    ax.set_title(f'{ttl}; {nt} transits, 30 min bins')
ax = axs[1, 1]
P, E, T = k['new_24d_meta']; x = k['new_24d_x_d'] * 24; y = ppm(k['new_24d_y'], x, T); n = k['new_24d_n']
dep, err, num = [], [], []
for j in np.unique(n):
    w = n == j; inn = w & (np.abs(x) < 0.4 * 5.5); out = w & (np.abs(x) > 0.75 * 5.5)
    if inn.sum() >= 3 and out.sum() >= 8:
        dep.append(-y[inn].mean()); err.append(y[out].std(ddof=1) / np.sqrt(inn.sum())); num.append(j)
dep, err, num = map(np.array, (dep, err, num))
ax.errorbar(num, dep, err, fmt='o', ms=3, color='C1', alpha=0.8)
wm = np.sum(dep / err ** 2) / np.sum(1 / err ** 2)
ax.axhline(wm, color='k', lw=1, label=f'weighted mean {wm:.0f} ppm'); ax.axhline(0, color='0.5', lw=0.5)
ax.set_xlabel('transit number'); ax.set_ylabel('in-transit depth (ppm)'); ax.legend(fontsize=8)
ax.set_title('Per-transit depths (central 40% of T14)')
fig.suptitle('KIC 7287677: new 24.25 d signal of interest beside DR25 candidate K04815.01', fontsize=13)
fig.tight_layout(); fig.savefig(f'{O}/kic7287677.png', dpi=110); plt.close(fig)
print('7287677 per-transit weighted mean', wm, 'n', num.size, 'chi2/dof', np.sum(((dep - wm) / err) ** 2) / (num.size - 1))

fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
x = s['single_raw_t'] * 24
for ax, key, ttl in ((axs[0], 'single_raw_pdc', 'PDCSAP'), (axs[1], 'single_raw_sap', 'SAP')):
    y = s[key]; base = np.median(y[np.abs(x) > 12]); y = (y / base - 1) * 1e6
    ax.plot(x, y, '.', ms=3, color='0.4')
    c, m, e = binned(x, y, 1.0); ax.errorbar(c, m, e, fmt='o', ms=3, color='C3')
    ax.set_xlabel('hours from MJD 55990.74'); ax.set_ylabel('ppm'); ax.set_title(f'KIC 10284655, {ttl}, quality 0')
    ax.set_ylim(-2500, 1500)
fig.suptitle('KIC 10284655: one transit-shaped dip of ~1,100 ppm (1 h bins); found at the search\'s longest trial duration, 15 h', fontsize=11)
fig.tight_layout(); fig.savefig(f'{O}/kic10284655.png', dpi=110); plt.close(fig)

# social card 1200x630 (dark)
fig = plt.figure(figsize=(12, 6.3), facecolor=NAVY)
ax = fig.add_axes((0.06, 0.14, 0.5, 0.62)); ax.set_facecolor(NAVY)
P, E, T = k['new_24d_meta']; x = k['new_24d_x_d'] * 24; y = ppm(k['new_24d_y'], x, T)
c, m, e = binned(x, y, 0.75); ax.errorbar(c, m, e, fmt='o', ms=5, color=GOLD)
ax.axhline(0, color=GREY, lw=0.7); ax.set_ylim(-300, 200); ax.set_xlim(-13, 13)
ax.tick_params(colors=INK); [sp.set_color(GREY) for sp in ax.spines.values()]
ax.set_xlabel('hours', color=INK); ax.set_ylabel('ppm', color=INK)
fig.text(0.06, 0.86, 'Kepler, searched again', color=INK, fontsize=30, weight='bold')
fig.text(0.60, 0.66, "NASA's planet-search code,\nrebuilt for cheap GPUs,\nrerun on Kepler\'s ~200,000 stars.", color=INK, fontsize=17, va='top', linespacing=1.5)
fig.text(0.60, 0.33, 'Open code. Open data.\nSignals of interest,\nnot yet confirmed planets.', color=GOLD, fontsize=15, va='top', linespacing=1.5)
fig.text(0.06, 0.04, 'KIC 7287677, 24.25-day signal, 52 transits stacked   ·   github.com/nichher/kepler-tps-rewrite', color=GREY, fontsize=11)
fig.savefig(f'{O}/social-card.png', dpi=100, facecolor=NAVY); plt.close(fig)
print('done')
