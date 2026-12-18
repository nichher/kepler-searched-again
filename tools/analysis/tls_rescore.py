#!/usr/bin/env python3
"""TLS re-score: an independent second detection statistic for vetted candidates, with an empirical SDE
threshold from inverted (flipped) light curves.

For each input row (kic, period_d, epoch_mjd, duration_h; period may be empty for control stars) and each
requested light-curve variant (real, inv = flux reflected about 1 so dips become bumps and bumps dips):
  - window search: TLS restricted to period_d * (1 +- WIN), reporting the best peak there;
  - blind search: TLS over PMIN-PMAX days.
Light curves: Kepler long-cadence PDCSAP, SAP_QUALITY == 0, each quarter normalised by its median
(vet_periodic.load_lc), detrended with wotan biweight. The window is max(3 x duration, 0.75 d) snapped to the nearest
of WINDOW_CLASSES (0.75 / 1.0 / 1.5 / 1.875 d), so every candidate belongs to a class and the control stars are run
(--detrend-window W) with exactly the window of the class they calibrate: the SDE threshold of a class is measured on
identically detrended curves (tls_threshold.py).
TLS 2.3.0 fused-pl backend. Output: one CSV row per (row, variant, search).
Known signals: with --known (data/known/all_known_signals.csv: KOI, Q1-Q16/DR24/DR25 TCE, Kirk+2016 EB) every
catalogued signal on the star (its own period and its 1/2x, 2x aliases excepted) has its transits (+-1 duration, EBs
without a duration: +-EB_DEFAULT_DUR_H) removed before searching, for candidates and control stars alike, so neither a
blind search nor the SDE threshold is driven by a signal that is already catalogued. Without --known the optional
column 'others' = 'P/epoch_mjd/duration_h|...' is used (candidates only).
Control stars (empty period_d) get a window search around a period drawn from --window-periods, so the
window-search SDE threshold is calibrated on the same kind of search.
Exit status is 1 if any output row is an error (a partial CSV is never silently accepted).

Usage: tls_rescore.py IN.csv OUT.csv --cache DIR [--variants real,inv] [--searches window,blind]
       [--pmin 1 --pmax 100 --win 0.02] [--window-periods P1,P2,...] [--detrend-window W] [--known CSV] [--seed N]
       [--threads N]
"""
import argparse, csv, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


WINDOW_CLASSES = (0.75, 1.0, 1.5, 1.875)   # biweight windows (d): candidates snap to the nearest, controls run at each
TLS_MIN_PERIOD = 0.6                        # TLS 2.3.0's period grid is empty below ~0.58 d (R_star = M_star = 1)
EB_DEFAULT_DUR_H = 6.0                      # eclipse width assumed for catalogued EBs that list no duration
BKJD_TO_MJD = 54832.5


def window_class(dur_d):
    """detrend window (d) of a candidate: max(3 x duration, 0.75 d) snapped to the nearest WINDOW_CLASSES entry"""
    w = max(3 * dur_d, 0.75)
    return min(WINDOW_CLASSES, key=lambda c: abs(c - w))


def known_others(kic, known, own_period=None):
    """'P/epoch_mjd/duration_h|...' for every catalogued signal on kic in the known-signals table
    (rows: dicts with source, kic, period_d, epoch_bkjd, duration_h), except those at own_period or its 1/2x, 2x
    aliases (a candidate must not mask itself). Rows with no period or epoch cannot be masked and are skipped
    (known_unmaskable counts them); an EB without a duration gets EB_DEFAULT_DUR_H."""
    out = []
    for k in known.get(str(int(kic)), ()):
        if not (k['period_d'] and k['epoch_bkjd']):
            continue
        p, e = float(k['period_d']), float(k['epoch_bkjd']) + BKJD_TO_MJD
        d = float(k['duration_h']) if k['duration_h'] else EB_DEFAULT_DUR_H
        if p <= 0 or d <= 0:
            continue
        if own_period and any(abs(p / (own_period * m) - 1) < 2e-3 for m in (0.5, 1, 2)):
            continue
        out.append(f'{p:.6f}/{e:.5f}/{d:.3f}')
    return '|'.join(out)


def known_unmaskable(kic, known):
    return sum(1 for k in known.get(str(int(kic)), ()) if not (k['period_d'] and k['epoch_bkjd']))


def load_known(path):
    import collections
    kn = collections.defaultdict(list)
    for r in csv.DictReader(open(path)):
        kn[str(int(r['kic']))].append(r)
    return kn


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


def finite_result(r):
    return all(np.isfinite(float(getattr(r, k))) for k in ('SDE', 'period', 'T0', 'duration', 'depth', 'transit_count',
                                                          'distinct_transit_count'))


def run_tls(t, f, pmin, pmax, threads):
    import transitleastsquares as tls
    m = tls.transitleastsquares(t, f)
    return m.power(period_min=pmin, period_max=pmax, backend='fused-pl', use_threads=threads,
                   show_progress_bar=False, verbose=False)


def overlap_frac(delta, d1, d2):
    """overlap of two boxes of widths d1, d2 whose centres are delta apart, as a fraction of the narrower box"""
    lo, hi = max(-d1 / 2, delta - d2 / 2), min(d1 / 2, delta + d2 / 2)
    return max(0.0, hi - lo) / min(d1, d2)


EPOCH_MIN_OVERLAP = 0.5   # the TLS transit box must overlap the candidate's by >= 50 % of the narrower one
EPOCH_MAX_PERIOD_FRAC = 0.1   # ... and the centres must be within this fraction of the period


def match(r, P, ep, dur_d):
    """strict period match (k=1 only; tls_period is written so 1/2x and 2x aliases can be checked later) and epoch
    match: the TLS box (centre T0, width r.duration) overlaps the candidate's box (centre ep, width dur_d) by >= 50 %
    of the narrower one, with centres no more than 10 % of the period apart"""
    if not (P and np.isfinite(P)):
        return '', ''
    rp = float(r.period)
    k = min((0.5, 1, 2), key=lambda k: abs(rp / (P * k) - 1))
    pm = abs(rp / (P * k) - 1) < 2e-3
    delta = ((float(r.T0) - ep) / P + 0.5) % 1 - 0.5
    delta *= P
    em = (overlap_frac(delta, dur_d, float(r.duration)) >= EPOCH_MIN_OVERLAP
          and abs(delta) <= EPOCH_MAX_PERIOD_FRAC * P)
    return int(pm and k == 1), int(pm and k == 1 and em)


MIN_KEPT = 8000          # cadences left after masking (~170 d; a full 4-year long-cadence light curve has ~65,000)
MIN_KEPT_FRAC = 0.7     # ... and at least this fraction of the star's valid cadences


def check_only(a, known):
    """usability of each input star as a control: its light curve loads, masking known signals leaves enough data,
    and the detrend works"""
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['kic', 'n_total', 'n_kept', 'usable', 'reason'])
        for row in csv.DictReader(open(a.inp)):
            kic, n0, n1, why = row['kic'], 0, 0, ''
            try:
                t, f = load(kic, a.cache); n0 = len(t)
                for oth in filter(None, (known_others(kic, known) if known is not None else row.get('others') or '').split('|')):
                    op, oe, od = (float(x) for x in oth.split('/'))
                    keep = np.abs((((t - oe) / op + 0.5) % 1 - 0.5) * op) > od / 24
                    t, f = t[keep], f[keep]
                n1 = len(t)
                if n1 < MIN_KEPT or n1 < MIN_KEPT_FRAC * n0:
                    why = f'masking leaves {n1} of {n0} cadences'
                else:
                    detrend(t, 2.0 - f, 0.1, a.detrend_window if a.detrend_window > 0 else 0.75)
            except Exception as e:
                why = repr(e)[:150]
            w.writerow([kic, n0, n1, int(not why), why]); fh.flush()
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp'); ap.add_argument('out'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--variants', default='real,inv'); ap.add_argument('--searches', default='window,blind')
    ap.add_argument('--pmin', type=float, default=1.0); ap.add_argument('--pmax', type=float, default=100.0)
    ap.add_argument('--win', type=float, default=0.02)
    ap.add_argument('--detrend-window', type=float, default=0.0,
                    help='fixed biweight window in days for every row (controls: one run per WINDOW_CLASSES entry); '
                         '0: the row\'s class from its duration')
    ap.add_argument('--known', default='', help='all_known_signals.csv: mask every catalogued signal (rows with none: skip)')
    ap.add_argument('--window-periods', default='')
    ap.add_argument('--check-only', action='store_true',
                    help='no TLS: write kic, n_total, n_kept (after masking), usable (0/1), reason for every row; exit 0')
    ap.add_argument('--seed', type=int, default=1); ap.add_argument('--threads', type=int, default=os.cpu_count())
    a = ap.parse_args()
    if not hasattr(np, 'row_stack'):
        np.row_stack = np.vstack
    rng = np.random.default_rng(a.seed)
    # control window periods must be searchable by TLS (a window below TLS_MIN_PERIOD has no period grid)
    wper = [float(x) for x in a.window_periods.split(',') if x.strip() and float(x) * (1 - a.win) >= TLS_MIN_PERIOD]
    known = load_known(a.known) if a.known else None
    nerr = 0
    keys = ['kic', 'label', 'variant', 'search', 'period_d', 'epoch_mjd', 'duration_h', 'win_period', 'tls_period',
            'tls_t0', 'tls_duration_h', 'sde', 'snr', 'depth_ppm', 'odd_even_sigma', 'transit_count',
            'distinct_transit_count', 'period_match', 'epoch_match', 'detrend_window_d', 'n_masked', 'seconds', 'note', 'error']
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    if a.check_only:
        return check_only(a, known)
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
                others = known_others(kic, known, P if np.isfinite(P) else None) if known is not None else row.get('others') or ''
                if known is not None and known_unmaskable(kic, known):
                    raise ValueError('catalogued signal without period/epoch cannot be masked')
                nmask = 0
                for oth in filter(None, others.split('|')):
                    op, oe, od = (float(x) for x in oth.split('/'))
                    ph = ((t - oe) / op + 0.5) % 1 - 0.5
                    keep = np.abs(ph * op) > od / 24
                    nmask += int((~keep).sum())
                    t, f = t[keep], f[keep]
            except Exception as e:  # one star's problem must not stop the shard; the exit status reports it
                w.writerow(dict(kic=kic, label=label, error=('load: ' + repr(e))[:200])); fh.flush(); nerr += 1; continue
            win = a.detrend_window if a.detrend_window > 0 else window_class(dur_h / 24)
            wp = P if np.isfinite(P) else (float(rng.choice(wper)) if wper else float('nan'))
            # a control whose drawn window period TLS cannot search on this star (TLS raises 'cannot convert float NaN
            # to integer', seen on short periods after masking) falls back to the nearest period (in log) of the list
            # that fits in half the baseline
            span = float(t.max() - t.min())
            fallbacks = [] if np.isfinite(P) else sorted((x for x in wper if x != wp and x * (1 + a.win) <= span / 2),
                                                         key=lambda x: abs(math.log(x / wp)))
            for var in a.variants.split(','):
                fv = f if var == 'real' else 2.0 - f
                try:
                    tt, ff = detrend(t, fv, dur_h / 24, win)
                except Exception as e:
                    w.writerow(dict(kic=kic, label=label, variant=var, error=('detrend: ' + repr(e))[:200])); nerr += 1; continue
                for s in a.searches.split(','):
                    if s == 'window' and not np.isfinite(wp):
                        continue
                    lo, hi = (wp * (1 - a.win), wp * (1 + a.win)) if s == 'window' else (a.pmin, a.pmax)
                    t0 = time.perf_counter()
                    if lo < TLS_MIN_PERIOD:   # not an error: TLS cannot search here; the star's row says so
                        w.writerow(dict(kic=kic, label=label, variant=var, search=s, period_d=row.get('period_d', ''),
                                        epoch_mjd=row.get('epoch_mjd', ''), duration_h=dur_h, detrend_window_d=win,
                                        n_masked=nmask, note=f'untestable: search range starts below {TLS_MIN_PERIOD} d'))
                        fh.flush(); continue
                    try:
                        r, err = None, None
                        for attempt in range(1 + (len(fallbacks) if s == 'window' else 0)):
                            if attempt:
                                wp = fallbacks.pop(0); lo, hi = wp * (1 - a.win), wp * (1 + a.win)
                            try:
                                r = run_tls(tt, ff, lo, hi, a.threads)
                                if not finite_result(r):
                                    r, err = None, ValueError('no finite TLS result (no transit fit)')
                            except ValueError as e:
                                r, err = None, e
                                if 'NaN' not in str(e) and 'finite' not in str(e):
                                    break
                            if r is not None:
                                break
                        if r is None:
                            raise err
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
                                        period_match=pm, epoch_match=em, detrend_window_d=win, n_masked=nmask, seconds=round(time.perf_counter() - t0, 1)))
                    except ValueError as e:
                        if any(m in str(e) for m in ('zero-size array', 'Empty period grid', 'no finite TLS result')):   # nothing left to search after masking
                            w.writerow(dict(kic=kic, label=label, variant=var, search=s, period_d=row.get('period_d', ''),
                                            epoch_mjd=row.get('epoch_mjd', ''), duration_h=dur_h, detrend_window_d=win,
                                            n_masked=nmask, note=('untestable: ' + str(e))[:120]))
                        else:
                            w.writerow(dict(kic=kic, label=label, variant=var, search=s, error=('tls: ' + repr(e))[:200])); nerr += 1
                    except Exception as e:
                        w.writerow(dict(kic=kic, label=label, variant=var, search=s, error=('tls: ' + repr(e))[:200])); nerr += 1
                    fh.flush()
                    print(kic, var, s, f'{time.perf_counter() - t0:.0f}s', flush=True)
    if nerr:
        print(f'{nerr} error row(s) in {a.out}', file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    sys.exit(main() or 0)
