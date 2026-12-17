#!/usr/bin/env python3
"""Weirdness-search pilot, step 3: one review picture per star.

Panels: (1) the whole cleaned PDCSAP light curve (grey cadences, black 1-day means), with the strongest dip
(red) and brightening (blue) events marked; (2) a 6-day zoom on the strongest event; (3) the light curve folded
at weird_features' best periodic model period; (4) a 6-day zoom of the SAP (raw aperture) flux at the same event,
so a feature PDC added or removed shows up.

Usage: weird_plot.py RANKED.csv --cache DIR --outdir DIR [--top 40] [--kics 1,2]
"""
import argparse, csv, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import weird_features as wf  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ranked'); ap.add_argument('--cache', required=True); ap.add_argument('--outdir', required=True)
    ap.add_argument('--top', type=int, default=40); ap.add_argument('--kics', default='')
    a = ap.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows = list(csv.DictReader(open(a.ranked)))
    want = {x.strip() for x in a.kics.split(',') if x.strip()}
    sel = [r for r in rows if r['kic'] in want] if want else rows[:a.top]
    os.makedirs(a.outdir, exist_ok=True)
    for r in sel:
        kic = int(r['kic'])
        z = np.load(os.path.join(a.cache, f'{kic}.npz'))
        t, f, q, qu = wf.clean(z)
        ev = []
        for nm, col in (('dip_top', 'r'), ('brt_top', 'b')):
            for tok in (r[nm] or '').split(';'):
                if tok:
                    tt, d, dur, rb = (float(x) for x in tok.split(':'))
                    ev.append((d, tt, col))
        ev.sort(reverse=True)
        fig, ax = plt.subplots(4, 1, figsize=(11, 11))
        ax[0].plot(t, f * 1e3, ',', color='0.6')
        b = np.floor(t - t[0]).astype(int)
        c = np.bincount(b)
        m = c > 10
        ax[0].plot((np.bincount(b, t)[m] / c[m]), (np.bincount(b, f)[m] / c[m]) * 1e3, 'k.', ms=2)
        for d, tt, col in ev:
            ax[0].axvline(tt, color=col, alpha=0.4, lw=0.8)
        ax[0].set_ylabel('flux - 1 (ppt)')
        ax[0].set_title(f"KIC {kic}  rank {r['rank']}  weirdness {r['weirdness']}  [{r['drivers']}]\n"
                        f"KOI: {r['koi'] or '-'}  TCE: {r['has_tce']}  shared {r['shared']}  rb {r['rb']}  "
                        f"season {r['season']}  {r['answer_key']}", fontsize=9)
        if ev:
            tt = ev[0][1]
            w = (t > tt - 3) & (t < tt + 3)
            ax[1].plot(t[w], f[w] * 1e3, '.', ms=2, color='k')
            ax[1].axvline(tt, color=ev[0][2], alpha=0.3)
            ax[1].set_title(f'strongest event at BKJD {tt:.2f} ({ev[0][0]:.0f} noise units)', fontsize=9)
            ts, sap, qs = z['time'], z['sap'].astype(float), z['qual']
            w2 = np.isfinite(ts) & np.isfinite(sap) & (ts > tt - 3) & (ts < tt + 3)
            if w2.any():
                ax[3].plot(ts[w2], sap[w2] / np.nanmedian(sap[w2]) * 1e3 - 1e3, '.', ms=2, color='g')
                bad = w2 & ((qs & wf.HARD) != 0)
                ax[3].plot(ts[bad], sap[bad] / np.nanmedian(sap[w2]) * 1e3 - 1e3, 'x', ms=3, color='m')
            ax[3].set_title('SAP (raw aperture) flux around the same event; magenta x = flagged cadences', fontsize=9)
        P = float(r['per_p_d'] or 'nan')
        if np.isfinite(P) and P > 0:
            ph = ((t - t[0]) / P) % 1.0
            ax[2].plot(ph, f * 1e3, ',', color='0.5')
            k = np.minimum((ph * 200).astype(int), 199)
            cc = np.bincount(k, minlength=200)
            ax[2].plot((np.arange(200) + 0.5) / 200, np.bincount(k, f, minlength=200) / np.maximum(cc, 1) * 1e3, 'r-')
            ax[2].set_title(f'folded at {P:.4f} d (periodic part explains {float(r["per_frac"]) * 100:.0f}% of the variance)', fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(a.outdir, f"r{int(r['rank']):04d}_{kic}.png"), dpi=70)
        plt.close(fig)


if __name__ == '__main__':
    sys.exit(main())
