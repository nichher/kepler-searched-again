#!/usr/bin/env python3
"""False-alarm calibration of the glow search's z from null light curves (review finding 2).

Why: z is a chi2(4)-like statistic of the best of ~14,000 trial frequencies (~2,800 independent over the
0.1-2 c/d grid and a 1,470-d baseline), re-scored with a local red-noise factor and then filtered by tests that
are not independent of each other or of z. No analytic per-star false-alarm probability follows from z >= 30;
for white chi2(4) noise alone, P(z >= 30) per frequency is 16 exp(-15) = 4.9e-6, i.e. ~1.4 % per star over
~2,800 independent frequencies, and red noise and the heavier tails of real light curves add to that. So the
threshold is set from nulls: the whole pipeline (`glow_search.analyse`, same masks, detrending, rescoring and
tests) run on light curves whose phase coherence has been destroyed but whose noise is kept.

Two steps:
  nulls   for each star of --list (its FITS from --cache, as glow_search), --nulls realisations of
          `glow_search.null_lc` (--kind roll: each segment's detrended residual circularly shifted by a random lag,
          i.e. quarters shuffled in time; phase: Fourier phases randomised; shuffle: white). Per realisation:
          z_max (largest z of any row) and z_pass (largest z of a row passing every test except `weak`).
          Output CSV: kic, null, kind, z_max, z_pass, n_rows.
  table   pool one or more nulls CSVs (a global calibration: many stars, most of them quiet, so that real signals
          do not dominate) into fap(z) = P(z_pass >= z) and fap_any(z) = P(z_max >= z) per star, with an
          exponential tail beyond the 90th percentile (`glow_search.fap_from_nulls`); prints the z at per-star FAP
          1e-2, 1e-3, 1e-4 and at one expected false alarm in --n-stars stars. `glow_search.py --fap-table` then
          adds the fap columns and fails `weak` at fap > --fap-max.

Cost: one null costs about one star's analysis (~5 CPU-s), so 2,000 stars x 5 nulls is ~14 CPU-hours. Not run at
scale here; the run decision is someone else's. Nulls keep a star's real coherent signal as incoherent power (roll,
phase), so calibrating on all stars is conservative; pass --subtract-z to remove the star's own rows above that z
before scrambling.

Usage:
  glow_fap.py nulls --list KICS.txt --cache DIR --out nulls.csv [--known data/known/dr25_koi_ephem.csv]
                    [--nulls 5] [--kind roll] [--seed 1] [--workers 4] [--subtract-z 100]
  glow_fap.py table nulls1.csv [nulls2.csv ...] --out fap_table.csv [--n-stars 200038]
"""
import argparse, csv, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glow_search as gs  # noqa: E402

NULL_FIELDS = ['kic', 'null', 'kind', 'z_max', 'z_pass', 'n_rows']


def star_nulls(kic, lc, ephems=(), n=5, kind='roll', seed=1, subtract_z=None, opts=None):
    """Null statistics of one star: list of dicts (NULL_FIELDS)."""
    opts = dict(opts or {})
    rng = np.random.default_rng([seed, kic])
    sub = None
    if subtract_z is not None:
        rows = gs.analyse(kic, lc, ephems, **opts)
        sub = []
        for r in rows:
            if r['z'] >= subtract_z:
                c = [0.0, r['a1'] * 1e-6, r['b1'] * 1e-6, r['a2'] * 1e-6, r['b2'] * 1e-6]
                sub.append((r['period_d'], c))
    out = []
    for j in range(n):
        nl = gs.null_lc(lc, ephems, kind, rng, opts.get('trend_scale', 15.0), sub)
        rows = gs.analyse(kic, nl, ephems, **opts)
        zm, zp = gs.null_stats(rows)
        out.append(dict(kic=kic, null=j, kind=kind, z_max=zm, z_pass=zp, n_rows=len(rows)))
    return out


def _one(job):
    kic, cache, eph, n, kind, seed, subz, opts = job
    try:
        d = os.path.join(cache, f'{kic:09d}')
        if os.path.exists(os.path.join(d, 'MANIFEST')):
            files = [os.path.join(d, x) for x in open(os.path.join(d, 'MANIFEST')).read().split()]
        else:
            from vet_events import fetch
            files = fetch(kic, cache)
        lc = gs.load_lc(files)
        if lc is None:
            return kic, [], 'no-data'
        return kic, star_nulls(kic, lc, eph, n, kind, seed, subz, opts), 'ok'
    except Exception as e:  # noqa: BLE001
        return kic, [], f'error: {type(e).__name__}: {e}'[:200]


def build_table(zmax, zpass, zgrid=None):
    zgrid = np.r_[np.arange(5, 100, 1.0), np.arange(100, 1001, 10.0)] if zgrid is None else zgrid
    return zgrid, gs.fap_from_nulls(zpass, zgrid), gs.fap_from_nulls(zmax, zgrid)


def z_at(zgrid, fap, target):
    """Smallest grid z with fap <= target (nan when the grid never gets there)."""
    i = np.flatnonzero(np.isfinite(fap) & (fap <= target))
    return float(zgrid[i[0]]) if i.size else np.nan


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    a1 = sub.add_parser('nulls')
    a1.add_argument('--list', required=True); a1.add_argument('--cache', required=True)
    a1.add_argument('--out', required=True); a1.add_argument('--known')
    a1.add_argument('--nulls', type=int, default=5); a1.add_argument('--kind', default='roll',
                                                                     choices=['roll', 'phase', 'shuffle'])
    a1.add_argument('--seed', type=int, default=1); a1.add_argument('--workers', type=int, default=1)
    a1.add_argument('--subtract-z', type=float)
    a1.add_argument('--pmin', type=float, default=0.5); a1.add_argument('--pmax', type=float, default=10.0)
    a1.add_argument('--top', type=int, default=3); a1.add_argument('--trend-scale', type=float, default=15.0)
    a2 = sub.add_parser('table')
    a2.add_argument('nulls_csv', nargs='+'); a2.add_argument('--out', required=True)
    a2.add_argument('--n-stars', type=int, default=200038)
    a = ap.parse_args(argv)
    if a.cmd == 'nulls':
        ids = [int(x) for x in open(a.list).read().split() if x.strip().isdigit()]
        known = gs.read_known(a.known)
        opts = dict(pmin=a.pmin, pmax=a.pmax, top=a.top, trend_scale=a.trend_scale)
        jobs = [(k, a.cache, [(P, ep, dur) for P, ep, dur, _ in known.get(k, [])], a.nulls, a.kind, a.seed,
                 a.subtract_z, opts) for k in ids]
        bad = 0
        with open(a.out, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=NULL_FIELDS)
            w.writeheader()
            if a.workers > 1:
                from concurrent.futures import ProcessPoolExecutor
                with ProcessPoolExecutor(a.workers) as ex:
                    res = ex.map(_one, jobs, chunksize=1)
                    for kic, rows, st in res:
                        bad += st != 'ok'
                        w.writerows(rows); fh.flush()
            else:
                for j in jobs:
                    kic, rows, st = _one(j)
                    bad += st != 'ok'
                    w.writerows(rows)
        print(f'{len(ids)} stars, {bad} not analysed', file=sys.stderr)
        return 0
    zmax, zpass = [], []
    for p in a.nulls_csv:
        with open(p) as fh:
            for r in csv.DictReader(fh):
                zmax.append(float(r['z_max'])); zpass.append(float(r['z_pass']))
    if not zmax:
        print('no null rows', file=sys.stderr)
        return 1
    zg, fp, fa = build_table(np.array(zmax), np.array(zpass))
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['z', 'fap', 'fap_any'])
        for row in zip(zg, fp, fa):
            w.writerow([f'{row[0]:g}', f'{row[1]:.4g}', f'{row[2]:.4g}'])  # nan: beyond the nulls
    print(f'{len(zmax)} null light curves; per-star FAP of a passing row / of any row:')
    for tgt in (1e-2, 1e-3, 1e-4, 1.0 / a.n_stars):
        zp_, za_ = z_at(zg, fp, tgt), z_at(zg, fa, tgt)
        txt = lambda v: f'z >= {v:.0f}' if np.isfinite(v) else 'not reached (more nulls needed)'
        print(f'  FAP {tgt:.2g}: {txt(zp_)} (passing row), {txt(za_)} (any row)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
