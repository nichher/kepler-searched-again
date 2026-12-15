#!/usr/bin/env python3
"""Look-elsewhere test for gp_depth.py: spot-aware depth SNR at random (period, epoch) trials.

Holds the GP hyperparameters at the candidate's MAP fit (from gp_depth.py --out-json) and measures the
box depth / error at N random log-uniform periods in [PMIN, PMAX] d with random epochs, same T14.
Prints the SNR distribution and the top trials; writes all trials to --out (JSON).
Usage: gp_random_trials.py --fit FIT.json --cache DIR [--n 10000] [--seed 1] [--pmin 5] [--pmax 60] [--out f.json]
Run with OMP_NUM_THREADS=1 (BLAS threads oversubscribe and slow it down ~50x when several run at once).
"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gp_depth as g


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--fit', required=True, help='gp_depth.py --out-json output for the candidate')
    ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--n', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--pmin', type=float, default=5.0)
    ap.add_argument('--pmax', type=float, default=60.0)
    ap.add_argument('--min-windows', type=int, default=10)
    ap.add_argument('--out', default=None)
    a = ap.parse_args(argv)
    d = json.load(open(a.fit))
    theta, t14 = d['fit']['theta'], d['t14_h']
    files, _ = g.fetch(d['kic'], a.cache)
    lc = g.load_pdcsap(files)
    rng = np.random.default_rng(a.seed)
    t0 = float(lc['t'].min())
    rows = []
    for _ in range(a.n):
        P = float(np.exp(rng.uniform(np.log(a.pmin), np.log(a.pmax))))
        ep = t0 + rng.uniform(0, P)
        w = g.extract_windows(lc, g.transit_centres(lc['t'].min(), lc['t'].max(), P, ep), t14)
        if len(w) < a.min_windows:
            continue
        dep, err = g.depth_at_hyper(w, theta)
        rows.append([P, ep, dep, err, len(w)])
    r = np.array(rows)
    snr = r[:, 2] / r[:, 3]
    real = d['fit']['depth_ppm'] / d['fit']['depth_err_ppm']
    print('KIC %d: %d trials, P %.1f-%.1f d; SNR mean %.2f std %.2f max %.2f; candidate %.2f; trials >= candidate: %d'
          % (d['kic'], len(r), a.pmin, a.pmax, snr.mean(), snr.std(), snr.max(), real, int((snr >= real).sum())))
    for k in (3, 4, 5, 6):
        print('  SNR >= %d: %d' % (k, int((snr >= k).sum())))
    if a.out:
        json.dump({'kic': d['kic'], 'candidate_snr': real, 'trials': rows}, open(a.out, 'w'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
