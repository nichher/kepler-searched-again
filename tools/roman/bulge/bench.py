"""Throughput benchmark for the season cost estimate (synthetic data; no network).
usage: bench.py [N_LC] [CAD_MIN] [SEASON_D]   prints seconds per light curve for the search (kfold or numpy
backend) and per star-frame for the fixed-pointing photometry solve."""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lc as LC  # noqa: E402
import search as S  # noqa: E402

DURS = [1.0, 1.5, 2.0, 3.0, 4.5, 6.0, 9.0]


def bench_search(n=20, cad_min=12.1, season=72.0, pmin=0.5, pmax=36.0):
    rng = np.random.default_rng(0)
    t = np.arange(0, season, cad_min / 1440)
    t = t[rng.random(len(t)) > 0.05]
    tt = []
    for i in range(n):
        f = 1 + rng.normal(0, 3e-3, len(t))
        s = np.full(len(t), 3e-3)
        t0 = time.time()
        b = LC.beta_func(f - 1, t, cad_min / 1440)
        r = S.search_star(t, f, s, b, DURS, cad_min, pmin, pmax)
        tt.append(time.time() - t0)
    return float(np.median(tt)), len(t), r


def bench_phot(size=256, nstar=3600, nframe=30):
    import psfphot
    rng = np.random.default_rng(1)
    half, over = 6, 4
    n = 2 * half * over + 1
    yy, xx = (np.mgrid[0:n, 0:n] - half * over) / over
    g = np.exp(-0.5 * (xx ** 2 + yy ** 2) / 0.55 ** 2)
    g /= g.sum() / over ** 2
    psf = psfphot.EPSF(g, half, over)
    x, y = rng.uniform(3, size - 3, nstar), rng.uniform(3, size - 3, nstar)
    fl = 10 ** rng.uniform(2, 4.5, nstar)
    w = np.ones((size, size))
    t0 = time.time()
    S_ = psfphot.FixedSolver((size, size), x, y, psf, fl, w)
    setup = time.time() - t0
    img = rng.normal(20, 1, (size, size))
    bad = np.zeros((size, size), bool)
    t0 = time.time()
    for _ in range(nframe):
        S_.solve(img, bad)
    per = (time.time() - t0) / nframe
    return setup, per, per / nstar


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    cad = float(sys.argv[2]) if len(sys.argv) > 2 else 12.1
    season = float(sys.argv[3]) if len(sys.argv) > 3 else 72.0
    med, npts, r = bench_search(n, cad, season)
    print(f'search backend={S.backend()} points={npts} durations={len(DURS)} s_per_lc={med:.3f}')
    setup, per, pss = bench_phot()
    print(f'phot fixed-pointing: setup {setup:.2f} s per 256x256 cutout, {per * 1e3:.1f} ms per frame, {pss * 1e6:.2f} us per star-frame')
