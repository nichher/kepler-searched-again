#!/usr/bin/env python3
"""TLS re-score: an independent second detection statistic for vetted candidates, with an empirical SDE
threshold from inverted (flipped) light curves.

For each input row (kic, period_d, epoch_mjd, duration_h; period may be empty for control stars) and each
requested light-curve variant (real, inv = flux reflected about 1 so dips become bumps and bumps dips):
  - window search: TLS restricted to period_d * (1 +- WIN), reporting the best peak there;
  - blind search: TLS over PMIN-PMAX days.
Light curves: Kepler long-cadence PDCSAP, SAP_QUALITY == 0, each quarter normalised by its median
(vet_periodic.load_lc), detrended with wotan biweight, window max(3 x duration, 0.75 d).
TLS 2.3.0 fused-pl backend. Output: one CSV row per (row, variant, search).
Optional column 'others' = 'P/epoch_mjd/duration_h|...': other known transiting signals on the star, whose
transits (+-1 duration) are removed before searching, so a blind search is not just re-finding them.
Control stars (empty period_d) get a window search around a period drawn from --window-periods, so the
window-search SDE threshold is calibrated on the same kind of search.

Usage: tls_rescore.py IN.csv OUT.csv --cache DIR [--variants real,inv] [--searches window,blind]
       [--pmin 1 --pmax 100 --win 0.02] [--window-periods P1,P2,...] [--seed N] [--threads N]
"""
import argparse, csv, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def load(kic, cache):
    from vet_events import fetch
    from vet_periodic import load_lc
    lc = load_lc(fetch(int(kic), cache))
    t, f, q = lc['t'], lc['pdc'], lc['q']
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    o = np.argsort(t[ok])
    return t[ok][o], f[ok][o]


def detrend(t, f, dur_d, fixed_window=0.0):
    """biweight; window = fixed_window if > 0 (same for candidates and controls), else max(3*dur, 0.75 d)"""
    import wotan
    w = fixed_window if fixed_window > 0 else max(3 * dur_d, 0.75)
    flat = wotan.flatten(t, f, method='biweight', window_length=w)
    ok = np.isfinite(flat)
    return t[ok], flat[ok]


def run_tls(t, f, pmin, pmax, threads):
    import transitleastsquares as tls
    m = tls.transitleastsquares(t, f)
    return m.power(period_min=pmin, period_max=pmax, backend='fused-pl', use_threads=threads,
                   show_progress_bar=False, verbose=False)


def match(r, P, ep, dur_d):
    """strict period match (k=1 only; tls_period is written so 1/2x and 2x aliases can be checked later)
    and epoch match within one duration (or 2 h)"""
    if not (P and np.isfinite(P)):
        return '', ''
    rp = float(r.period)
    k = min((0.5, 1, 2), key=lambda k: abs(rp / (P * k) - 1))
    pm = abs(rp / (P * k) - 1) < 2e-3
    tol = max(dur_d, 2 / 24)
    d = ((float(r.T0) - ep) / P + 0.5) % 1 - 0.5
    em = abs(d * P) < tol
    return int(pm and k == 1), int(pm and k == 1 and em)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp'); ap.add_argument('out'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--variants', default='real,inv'); ap.add_argument('--searches', default='window,blind')
    ap.add_argument('--pmin', type=float, default=1.0); ap.add_argument('--pmax', type=float, default=100.0)
    ap.add_argument('--win', type=float, default=0.02)
    ap.add_argument('--detrend-window', type=float, default=0.0, help='fixed biweight window in days (0: per-star from duration)')
    ap.add_argument('--window-periods', default='')
    ap.add_argument('--seed', type=int, default=1); ap.add_argument('--threads', type=int, default=os.cpu_count())
    a = ap.parse_args()
    if not hasattr(np, 'row_stack'):
        np.row_stack = np.vstack
    rng = np.random.default_rng(a.seed)
    wper = [float(x) for x in a.window_periods.split(',') if x.strip()]
    keys = ['kic', 'label', 'variant', 'search', 'period_d', 'epoch_mjd', 'duration_h', 'win_period', 'tls_period',
            'tls_t0', 'tls_duration_h', 'sde', 'snr', 'depth_ppm', 'odd_even_sigma', 'transit_count',
            'distinct_transit_count', 'period_match', 'epoch_match', 'seconds', 'error']
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        for row in csv.DictReader(open(a.inp)):
            kic = row['kic']
            P = float(row['period_d']) if row.get('period_d') else float('nan')
            ep = float(row['epoch_mjd']) if row.get('epoch_mjd') else float('nan')
            dur_h = float(row['duration_h']) if row.get('duration_h') else 5.0
            label = row.get('label', '')
            try:
                t, f = load(kic, a.cache)
                for oth in filter(None, (row.get('others') or '').split('|')):
                    op, oe, od = (float(x) for x in oth.split('/'))
                    ph = ((t - oe) / op + 0.5) % 1 - 0.5
                    keep = np.abs(ph * op) > od / 24
                    t, f = t[keep], f[keep]
            except Exception as e:  # one star's download problem must not stop the shard
                w.writerow(dict(kic=kic, label=label, error=('load: ' + repr(e))[:200])); fh.flush(); continue
            wp = P if np.isfinite(P) else (float(rng.choice(wper)) if wper else float('nan'))
            for var in a.variants.split(','):
                fv = f if var == 'real' else 2.0 - f
                try:
                    tt, ff = detrend(t, fv, dur_h / 24, a.detrend_window)
                except Exception as e:
                    w.writerow(dict(kic=kic, label=label, variant=var, error=('detrend: ' + repr(e))[:200])); continue
                for s in a.searches.split(','):
                    if s == 'window' and not np.isfinite(wp):
                        continue
                    lo, hi = (wp * (1 - a.win), wp * (1 + a.win)) if s == 'window' else (a.pmin, a.pmax)
                    t0 = time.perf_counter()
                    try:
                        r = run_tls(tt, ff, lo, hi, a.threads)
                        pm, em = match(r, P, ep, dur_h / 24)
                        w.writerow(dict(kic=kic, label=label, variant=var, search=s, period_d=row.get('period_d', ''),
                                        epoch_mjd=row.get('epoch_mjd', ''), duration_h=dur_h,
                                        win_period=round(wp, 6) if s == 'window' else '',
                                        tls_period=round(float(r.period), 6), tls_t0=round(float(r.T0), 5),
                                        tls_duration_h=round(float(r.duration) * 24, 3), sde=round(float(r.SDE), 3),
                                        snr=round(float(r.snr), 3), depth_ppm=round((1 - float(r.depth)) * 1e6, 1),
                                        odd_even_sigma=round(float(r.odd_even_mismatch), 3),
                                        transit_count=int(r.transit_count),
                                        distinct_transit_count=int(r.distinct_transit_count),
                                        period_match=pm, epoch_match=em, seconds=round(time.perf_counter() - t0, 1)))
                    except Exception as e:
                        w.writerow(dict(kic=kic, label=label, variant=var, search=s, error=('tls: ' + repr(e))[:200]))
                    fh.flush()
                    print(kic, var, s, f'{time.perf_counter() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
