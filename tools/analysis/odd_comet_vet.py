#!/usr/bin/env python3
"""Look at shortlisted lopsided dips from the full comet search: for each dip, measure depth, length and
shape on the detrended light curve and draw a panel (raw PDCSAP flux over 6 days, detrended flux over
1.5 days) so a person can tell a comet-like tail from an eclipse, a data glitch or a variable star.

  python3 tools/analysis/odd_comet_vet.py --shortlist data/odd_full/comet01/shortlist_ses20.csv --smin 50 \
      --cache /tmp/vetcache --out data/odd_full/comet01/vet50
Writes dips.csv (one row per dip) and sheet_NN.png contact sheets (12 dips each).
"""
import argparse, csv, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import odd_transits as ot  # noqa: E402
import odd_pilot as op  # noqa: E402
import odd_batch as ob  # noqa: E402


def measure(tg, r, t0):
    """Depth (ppm, 3-cadence mean at the bottom; snr_point = that depth over the single-point scatter), points below half depth before/after the bottom,
    and post-dip deficit over the next 1 day relative to the scatter."""
    w = (tg > t0 - 0.75) & (tg < t0 + 1.5)
    x, y = tg[w], r[w]
    ok = np.isfinite(y)
    if ok.sum() < 20:
        return None
    sm = np.convolve(np.where(ok, y, np.nan), np.ones(3) / 3, mode='same')
    i = int(np.nanargmin(sm))
    depth = -sm[i]
    out = r[(tg > t0 - 3) & (tg < t0 + 3) & ~((tg > t0 - 0.75) & (tg < t0 + 1.5))]
    sig = 1.4826 * np.nanmedian(np.abs(out - np.nanmedian(out))) if np.isfinite(out).sum() > 20 else np.nan
    half = sm < -depth / 2
    j = i
    while j > 0 and half[j - 1]:
        j -= 1
    k = i
    while k < len(sm) - 1 and half[k + 1]:
        k += 1
    return {'t_min': round(float(x[i]), 3), 'depth_ppm': round(float(depth) * 1e6, 1),
            'snr_point': round(float(depth / sig), 1) if sig > 0 else '',
            'fall_h': round(float((x[i] - x[j]) * 24), 2), 'rise_h': round(float((x[k] - x[i]) * 24), 2),
            'n_valid_window': int(ok.sum())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--shortlist', required=True); ap.add_argument('--smin', type=float, default=50)
    ap.add_argument('--cache', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--keep-cache', action='store_true')
    a = ap.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    rows = [r for r in csv.DictReader(open(a.shortlist)) if float(r['ses']) >= a.smin]
    rows.sort(key=lambda r: (-float(r['ses'])))
    res = []
    panels = []
    for r in rows:
        kic, t0 = int(r['kic']), float(r['t_bkjd'])
        d = os.path.join(a.cache, f'{kic:09d}')
        try:
            if not os.path.isdir(d) or not os.listdir(d):
                ob.fetch_star(kic, d)
            t, f = ot.load(kic, a.cache)
            tg, rr, _ = op.prep(kic, a.cache, False, 3.0)
        except Exception as e:
            print(kic, 'error', repr(e)); continue
        m = measure(tg, rr, t0) or {}
        row = {'kic': kic, 't_bkjd': t0, 'ses': r['ses'], 'asym': r['asym'], 'tau_d': r['tau_d'], **m}
        res.append(row); print(row, flush=True)
        w6 = (t > t0 - 3) & (t < t0 + 3)
        w1 = (tg > t0 - 0.5) & (tg < t0 + 1.0)
        panels.append((kic, t0, r['ses'], m.get('depth_ppm'), t[w6], f[w6], tg[w1], rr[w1]))
        if not a.keep_cache:
            for p in os.listdir(d):
                os.remove(os.path.join(d, p))
    keys = ['kic', 't_bkjd', 'ses', 'asym', 'tau_d', 't_min', 'depth_ppm', 'snr_point', 'fall_h', 'rise_h', 'n_valid_window']
    with open(os.path.join(a.out, 'dips.csv'), 'w') as fo:
        w = csv.DictWriter(fo, keys); w.writeheader()
        for row in res:
            w.writerow({k: row.get(k, '') for k in keys})
    for s in range(0, len(panels), 12):
        chunk = panels[s:s + 12]
        fig, ax = plt.subplots(len(chunk), 2, figsize=(11, 1.6 * len(chunk)), squeeze=False)
        for i, (kic, t0, ses, dep, t6, f6, t1, r1) in enumerate(chunk):
            med = np.nanmedian(f6) if np.isfinite(f6).any() else 1
            ax[i, 0].plot(t6 - t0, f6 / med - 1, ',', color='k'); ax[i, 0].axvline(0, color='r', lw=0.5)
            ax[i, 0].set_ylabel(f'{kic}', fontsize=7)
            ax[i, 1].plot((t1 - t0) * 24, r1 * 1e6, '.', ms=2, color='k'); ax[i, 1].axvline(0, color='r', lw=0.5)
            ax[i, 1].set_title(f'KIC {kic}  t={t0:.2f}  SES {ses}  depth {dep} ppm', fontsize=7, pad=2)
            for j in (0, 1):
                ax[i, j].tick_params(labelsize=6)
        ax[-1, 0].set_xlabel('days from dip (raw PDCSAP)', fontsize=7)
        ax[-1, 1].set_xlabel('hours from dip (detrended, ppm)', fontsize=7)
        fig.tight_layout(h_pad=0.3)
        fig.savefig(os.path.join(a.out, f'sheet_{s // 12:02d}.png'), dpi=90); plt.close(fig)
    print('done', len(res), 'dips')


if __name__ == '__main__':
    main()
