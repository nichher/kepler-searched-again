"""Recovery proxy for known circumbinary planets: dips above the star's own flipped-curve maximum, and
whether their spacings sit near integer multiples of the published planet period (CBP transits are not
strictly periodic, so +-12% per multiple is allowed). With THR.json (written by cbp_group.py) the same flare-cleaned, duration-binned thresholds and the same
event cleaning as the candidate list are used; without it, the star's own largest flipped event (old rule).
Usage: cbp_known_check.py EVENTS.csv KNOWN.txt [THR.json]"""
import csv, sys, collections, json
TJ = json.load(open(sys.argv[3])) if len(sys.argv) > 3 else None
def thr_for(d):
    return next(t for (lo, hi), t in zip(TJ['bins'], TJ['thr']) if lo <= d < hi)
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
    if TJ and (int(float(e.get('n_detrend') or 2)) < 2 or int(float(e.get('in_pad') or 0))
               or float(e['cover']) < 0.75):
        continue
    by[e['kic']][e['kind']].append(e)
for k, (name, pp) in known.items():
    fl = max([float(e['snr']) for e in by[k]['flip']] or [0])
    thr = max(fl, 7.0)
    d = sorted([e for e in by[k]['dip'] if float(e['snr']) >= (thr_for(float(e['dur_h'])) if TJ else thr)],
               key=lambda e: float(e['t']))
    ts = [float(e['t']) for e in d]
    good = 0
    for i in range(len(ts)):
        for j in range(i + 1, len(ts)):
            n = round((ts[j] - ts[i]) / pp)
            if n >= 1 and abs(ts[j] - ts[i] - n * pp) <= 0.12 * pp * max(1, n) ** 0.5:
                good += 1
    print(f"{name:8s} Pp={pp:7.1f} flipmax={fl:5.1f} dips>thr={len(d):2d} pairs_at_nPp={good:2d} ",
          [(round(float(e['t']), 1), int(float(e['depth_ppm'])), float(e['dur_h']), float(e['snr'])) for e in d][:8])
