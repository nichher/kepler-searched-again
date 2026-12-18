"""Recovery proxy for known circumbinary planets: dips above the star's own flipped-curve maximum, and
whether their spacings sit near integer multiples of the published planet period (CBP transits are not
strictly periodic, so +-12% per multiple is allowed). Usage: cbp_known_check.py EVENTS.csv KNOWN.txt"""
import csv, sys, collections
ev = list(csv.DictReader(open(sys.argv[1])))
known = {}
for line in open(sys.argv[2]):
    if line.strip() and not line.startswith('#'):
        k, name, pp = line.split()[:3]
        known[k] = (name, float(pp))
by = collections.defaultdict(lambda: collections.defaultdict(list))
for e in ev:
    if float(e['gap_dist_d']) < 0.3 or abs(float(e['depth_ppm'])) > 5e4:
        continue
    by[e['kic']][e['kind']].append(e)
for k, (name, pp) in known.items():
    fl = max([float(e['snr']) for e in by[k]['flip']] or [0])
    thr = max(fl, 7.0)
    d = sorted([e for e in by[k]['dip'] if float(e['snr']) > thr], key=lambda e: float(e['t']))
    ts = [float(e['t']) for e in d]
    good = 0
    for i in range(len(ts)):
        for j in range(i + 1, len(ts)):
            n = round((ts[j] - ts[i]) / pp)
            if n >= 1 and abs(ts[j] - ts[i] - n * pp) <= 0.12 * pp * max(1, n) ** 0.5:
                good += 1
    print(f"{name:8s} Pp={pp:7.1f} flipmax={fl:5.1f} dips>thr={len(d):2d} pairs_at_nPp={good:2d} ",
          [(round(float(e['t']), 1), int(float(e['depth_ppm'])), float(e['dur_h']), float(e['snr'])) for e in d][:8])
