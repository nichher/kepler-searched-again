#!/usr/bin/env python3
"""Shared-glitch finder: times when many stars show a strong single event at once.

A real transit, flare or self-lensing pulse happens on one star; an instrument artifact (momentum dump,
safe-mode recovery, thermal settling, rolling-band noise on a CCD channel) shows up on many stars at the
same moment. With the whole catalogue searched, those moments can be found from the data.

Input: per-star result files (kr_search with KR_SES_PEAKS=N) containing lines
    ses <kic> <dur_h> <rank> <ses> <time_mjd> [<edge>]
(edge = 1: the pulse window touches a gap or the series end; counted unless --no-edge)
Each star counts at most once per window (over all durations and ranks) when it has SES >= --min-ses there.

Test. Windows of several widths (--widths, hours; default 1.5,3,6,12 to span the 1.5-15 h templates), each
on two grids offset by half a width, so an event on a window edge is still caught whole. A window's count
is compared with a Poisson background whose rate is LOCAL: the larger of the median counts of nonzero windows of the
same width in the --local-days before and the --local-days after. That follows the number of stars observed (it changes by quarter and
with data gaps) instead of one rate for the whole mission. Flag when P(X >= count) < --p / (number of
windows tested over all widths and grids): Bonferroni over everything tested. Flagged windows are merged
into intervals.

Limits (keep in mind when using the output):
  - The output is a list of CANDIDATE shared events, not a mask. A bright eclipsing binary or flare leaking
    into neighbouring apertures (crosstalk, shared pixels) also makes many stars brighten or dim at once.
    Confirm an interval (same shape in the stars, confined to a CCD module/output, spacecraft event logs)
    before masking it catalogue-wide; each interval lists its stars for that check.
  - No CCD channel stratification yet: a glitch on one module/output is tested against the whole
    catalogue's background and needs more stars to reach significance. (To add: KIC -> module/output map.)
  - Only events in each star's top N SES per duration are seen (KR_SES_PEAKS=N); a shared event weaker than
    a star's N-th strongest is invisible for that star. Use a generous N (30+).
  - Durations are pooled (a star counts once per window whatever duration fired).

Usage: shared_glitches.py STARDIR [STARDIR ...] [--widths 1.5,3,6,12] [--min-ses 7.1] [--p 0.01]
                          [--local-days 15] [--out PREFIX]
Writes PREFIX_windows.csv (every nonzero window tested), PREFIX_flagged.csv (merged intervals with their
stars) and PREFIX_rejected.txt (malformed input lines), and prints a summary.
"""
import argparse, bisect, glob, math, os, sys
from collections import defaultdict

try:
    from scipy.stats import poisson as _poisson
except Exception:  # scipy is optional
    _poisson = None


def poisson_sf(k, lam):
    """P(X >= k) for X ~ Poisson(lam)."""
    if k <= 0:
        return 1.0
    if lam <= 0:
        return 0.0
    if _poisson is not None:
        return float(_poisson.sf(k - 1, lam))
    if k <= lam:            # at or below the mean: 1 - lower tail (no underflow problem there)
        lt, term = 0.0, math.exp(-lam)
        if term == 0.0:     # lam > ~745: P(X < k <= lam) is far from mattering; the tail is ~1
            return 1.0
        for i in range(k):
            lt += term
            term *= lam / (i + 1)
        return max(0.0, min(1.0, 1.0 - lt))
    # k > lam: terms of the upper tail decrease monotonically; sum in log space from the first term
    lt = -lam + k * math.log(lam) - math.lgamma(k + 1)
    s, term, i = 1.0, 1.0, k
    while term > 1e-17 * s and i < k + 100000:
        i += 1
        term *= lam / i
        s += term
    return min(1.0, math.exp(lt + math.log(s)))


def read_events(dirs, min_ses, rejected, no_edge=False):
    per_star = defaultdict(list)   # kic -> [time]
    nfiles = nlines = 0
    for d in dirs:
        for f in glob.glob(os.path.join(d, '**', '*.txt'), recursive=True):
            nfiles += 1
            with open(f, errors='replace') as fh:
                for ln, line in enumerate(fh, 1):
                    if not line.startswith('ses '):
                        continue
                    nlines += 1
                    p = line.split()
                    try:
                        if len(p) not in (6, 7):
                            raise ValueError('expected 6 or 7 fields')
                        edge = len(p) == 7 and p[6] == '1'
                        kic, dur, rank = int(p[1]), float(p[2]), int(p[3])
                        ses, t = float(p[4]), float(p[5])
                        if kic <= 0 or rank < 1 or not (0 < dur <= 48):
                            raise ValueError('kic/rank/duration out of range')
                        if not (math.isfinite(ses) and math.isfinite(t)):
                            raise ValueError('non-finite SES or time')
                    except ValueError as e:
                        rejected.append(f'{f}:{ln}: {e}: {line.strip()}')
                        continue
                    if ses >= min_ses and not (edge and no_edge):
                        per_star[kic].append(t)
    return per_star, nfiles, nlines


def test_width(per_star, width_d, offset_d, t0, local_days):
    """Counts per window for one grid; returns {window_index: set(kics)} and the window start of index 0."""
    base = t0 - offset_d
    stars_in = defaultdict(set)
    for kic, ts in per_star.items():
        for t in ts:
            stars_in[int((t - base) // width_d)].add(kic)
    return stars_in, base


def local_rates(stars_in, width_d, local_days):
    """Median nonzero count within +-local_days of each nonzero window (floored at 0.5)."""
    idx = sorted(stars_in)
    cnt = [len(stars_in[i]) for i in idx]
    half = max(1, int(round(local_days / width_d)))
    rates = {}
    def med(v):
        v = sorted(v)
        return v[len(v) // 2] if v else 0
    for i in idx:
        lo = bisect.bisect_left(idx, i - half)
        mid = bisect.bisect_left(idx, i)
        hi = bisect.bisect_right(idx, i + half)
        # the larger of the medians before and after: at a step in exposure (quarter boundary, gap edge)
        # a pooled median would understate the busier side and flag ordinary windows there
        rates[i] = max(med(cnt[lo:mid]), med(cnt[mid + 1:hi]), 0.5)
    return rates


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dirs', nargs='+')
    ap.add_argument('--widths', default='1.5,3,6,12', help='window widths in hours, comma-separated')
    ap.add_argument('--min-ses', type=float, default=7.1)
    ap.add_argument('--p', type=float, default=0.01)
    ap.add_argument('--local-days', type=float, default=15.0)
    ap.add_argument('--out', default='shared_glitches')
    ap.add_argument('--no-edge', action='store_true', help='ignore events whose pulse window touches a gap')
    a = ap.parse_args()
    try:
        widths = [float(w) for w in a.widths.split(',') if w.strip()]
    except ValueError:
        ap.error('--widths must be numbers')
    if not widths or any(not math.isfinite(w) or w <= 0 for w in widths):
        ap.error('--widths must be positive')
    if not (math.isfinite(a.p) and 0 < a.p <= 1):
        ap.error('--p must be in (0, 1]')
    if not math.isfinite(a.min_ses):
        ap.error('--min-ses must be finite')
    if not (math.isfinite(a.local_days) and a.local_days > 0):
        ap.error('--local-days must be positive')

    rejected = []
    per_star, nfiles, nlines = read_events(a.dirs, a.min_ses, rejected, a.no_edge)
    with open(a.out + '_rejected.txt', 'w') as f:
        f.write('\n'.join(rejected) + ('\n' if rejected else ''))
    if rejected:
        print(f'warning: {len(rejected)} of {nlines} ses lines rejected (see {a.out}_rejected.txt)', file=sys.stderr)
    if not per_star:
        print(f'no ses lines with SES >= {a.min_ses} in {nfiles} files (run kr_search with KR_SES_PEAKS=N)')
        return 1
    t0 = min(min(ts) for ts in per_star.values())
    t1 = max(max(ts) for ts in per_star.values())

    grids = []    # (width_h, offset_h, stars_in, base, rates)
    ntests = 0
    for wh in widths:
        wd = wh / 24.0
        for off in (0.0, wd / 2):
            stars_in, base = test_width(per_star, wd, off, t0, a.local_days)
            rates = local_rates(stars_in, wd, a.local_days)
            grids.append((wh, off * 24.0, stars_in, base, rates))
            ntests += int((t1 - base) // wd) + 1     # every window of the span counts as tested
    thr = a.p / ntests

    flagged = []  # (start, end, width_h, count, rate, p, kics)
    with open(a.out + '_windows.csv', 'w') as f:
        f.write('width_h,offset_h,start_mjd,end_mjd,stars,local_rate,p\n')
        for wh, offh, stars_in, base, rates in grids:
            wd = wh / 24.0
            for i in sorted(stars_in):
                k = len(stars_in[i]); lam = rates[i]
                p = poisson_sf(k, lam)
                s0, s1 = base + i * wd, base + (i + 1) * wd
                f.write(f'{wh:g},{offh:g},{s0:.5f},{s1:.5f},{k},{lam:g},{p:.3e}\n')
                if k >= 3 and p < thr:
                    flagged.append((s0, s1, wh, k, lam, p, stars_in[i]))

    # merge overlapping/touching flagged windows (all widths) into intervals
    flagged.sort(key=lambda x: x[0])
    iv = []
    for s0, s1, wh, k, lam, p, ks in flagged:
        if iv and s0 <= iv[-1]['end']:
            v = iv[-1]
            v['end'] = max(v['end'], s1); v['kics'] |= ks
            if p < v['p']:
                v.update(p=p, width=wh, count=k, rate=lam)
        else:
            iv.append(dict(start=s0, end=s1, kics=set(ks), p=p, width=wh, count=k, rate=lam))
    with open(a.out + '_flagged.csv', 'w') as f:
        f.write('start_mjd,end_mjd,stars,best_width_h,best_count,local_rate,best_p,kics\n')
        for v in iv:
            f.write(f"{v['start']:.5f},{v['end']:.5f},{len(v['kics'])},{v['width']:g},{v['count']},"
                    f"{v['rate']:g},{v['p']:.3e},{' '.join(map(str, sorted(v['kics'])[:200]))}\n")
    span = sum(v['end'] - v['start'] for v in iv)
    print(f'{len(per_star)} stars with SES >= {a.min_ses} events ({nfiles} files, {nlines} ses lines); '
          f'widths {widths} h x 2 grids, {ntests} windows tested, threshold p < {thr:.2e}; '
          f'flagged {len(flagged)} windows in {len(iv)} intervals covering {span:.2f} d '
          f'({100.0 * span / max(t1 - t0, 1e-9):.2f}% of {t1 - t0:.1f} d). Candidates only: check before masking.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
