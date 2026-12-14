#!/usr/bin/env python3
"""Shared-glitch finder: times when many stars show a strong single event at once.

A real transit, flare or self-lensing pulse happens on one star; an instrument artifact (momentum dump,
safe-mode recovery, thermal settling, rolling-band noise on a CCD channel) shows up on many stars at the
same moment. With the whole catalogue searched, those moments can be found from the data and masked
everywhere.

Input: per-star result files (results of kr_search with KR_SES_PEAKS=N) containing lines
    ses <kic> <dur_h> <rank> <ses> <time_mjd>
Each star contributes at most one count per time bin (over all durations and ranks) with SES >= --min-ses.
A bin is flagged when its star count is improbably high for a Poisson background whose rate is the median
count of all bins (one-sided p < --p / number of bins, i.e. Bonferroni over bins).

Usage: shared_glitches.py STARDIR [STARDIR ...] [--bin-hours 1.0] [--min-ses 7.1] [--p 0.01] [--out PREFIX]
Writes PREFIX_bins.csv (every bin: start/end MJD, stars) and PREFIX_flagged.csv (flagged bins, merged into
intervals, with the stars involved), and prints a summary.
"""
import argparse, glob, math, os, sys
from collections import defaultdict


def poisson_sf(k, lam):
    """P(X >= k) for X ~ Poisson(lam), by summing the lower tail (k small) or a normal-free upper sum."""
    if k <= 0:
        return 1.0
    # upper tail summed directly; terms fall fast once k > lam
    term = math.exp(-lam + k * math.log(lam) - math.lgamma(k + 1)) if lam > 0 else 0.0
    s, i = 0.0, k
    while term > 1e-300 and i < k + 10000:
        s += term
        i += 1
        term *= lam / i
    return min(1.0, s)


def read_events(dirs, min_ses):
    per_star = defaultdict(list)   # kic -> [(time, ses, dur)]
    nfiles = 0
    for d in dirs:
        files = glob.glob(os.path.join(d, '**', '*.txt'), recursive=True)
        for f in files:
            with open(f) as fh:
                for line in fh:
                    if not line.startswith('ses '):
                        continue
                    p = line.split()
                    if len(p) < 6:
                        continue
                    ses, t = float(p[4]), float(p[5])
                    if ses >= min_ses and math.isfinite(t):
                        per_star[int(p[1])].append((t, ses, float(p[2])))
            nfiles += 1
    return per_star, nfiles


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dirs', nargs='+')
    ap.add_argument('--bin-hours', type=float, default=1.0)
    ap.add_argument('--min-ses', type=float, default=7.1)
    ap.add_argument('--p', type=float, default=0.01)
    ap.add_argument('--out', default='shared_glitches')
    a = ap.parse_args()
    per_star, nfiles = read_events(a.dirs, a.min_ses)
    if not per_star:
        print(f'no ses lines with SES >= {a.min_ses} in {nfiles} files (run kr_search with KR_SES_PEAKS=N)')
        return 1
    bw = a.bin_hours / 24.0
    t0 = min(t for ev in per_star.values() for t, _, _ in ev)
    t1 = max(t for ev in per_star.values() for t, _, _ in ev)
    nb = int((t1 - t0) / bw) + 1
    stars_in = defaultdict(set)
    for kic, ev in per_star.items():
        for t, _, _ in ev:
            stars_in[int((t - t0) / bw)].add(kic)
    counts = [len(stars_in.get(b, ())) for b in range(nb)]
    srt = sorted(counts)
    lam = max(srt[len(srt) // 2], 0.5)            # median as background (robust to the glitches themselves)
    thr_p = a.p / nb
    flagged = [b for b in range(nb) if counts[b] >= 2 and poisson_sf(counts[b], lam) < thr_p]
    with open(a.out + '_bins.csv', 'w') as f:
        f.write('bin,start_mjd,end_mjd,stars\n')
        for b in range(nb):
            if counts[b]:
                f.write(f'{b},{t0 + b * bw:.5f},{t0 + (b + 1) * bw:.5f},{counts[b]}\n')
    # merge adjacent flagged bins into intervals
    iv = []
    for b in flagged:
        if iv and b == iv[-1][1] + 1:
            iv[-1][1] = b
        else:
            iv.append([b, b])
    with open(a.out + '_flagged.csv', 'w') as f:
        f.write('start_mjd,end_mjd,stars,max_bin_stars,kics\n')
        for b0, b1 in iv:
            ks = set().union(*(stars_in[b] for b in range(b0, b1 + 1)))
            f.write(f'{t0 + b0 * bw:.5f},{t0 + (b1 + 1) * bw:.5f},{len(ks)},'
                    f'{max(counts[b] for b in range(b0, b1 + 1))},{" ".join(map(str, sorted(ks)[:50]))}\n')
    nev = sum(len(stars_in[b]) for b in flagged)
    tot = sum(counts)
    print(f'{len(per_star)} stars with SES >= {a.min_ses} events ({nfiles} files); {nb} bins of {a.bin_hours} h; '
          f'background {lam:g} stars/bin; flagged {len(flagged)} bins in {len(iv)} intervals '
          f'({100.0 * len(flagged) / nb:.2f}% of time), holding {nev} of {tot} star-bin events '
          f'({100.0 * nev / max(tot, 1):.1f}%)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
