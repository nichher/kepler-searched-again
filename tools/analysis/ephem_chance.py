"""Chance-match control (known signals only; candidate-candidate pairs are not in the shifted pool) for ephem_match: the same candidates with their epochs moved to random phases (N trials);
counts matches within each separation bin, real vs mean shifted, per candidate."""
import csv, random, sys, math
sys.path.insert(0, sys.path[0])
import ephem_match as E

cands = list(csv.DictReader(open(sys.argv[1]))); N = int(sys.argv[4]) if len(sys.argv) > 4 else 20
pos = {r['kepid']: (float(r['ra']), float(r['dec'])) for r in csv.DictReader(open(sys.argv[3])) if r['ra'] and r['dec']}
known = []
for r in csv.DictReader(open(sys.argv[2])):
    try:
        p = float(r['period_d']); t = float(r['epoch_bkjd']) + E.BKJD_TO_MJD; d = float(r['duration_h'] or 3) / 24
    except ValueError:
        continue
    if p > 0 and r['kic'] in pos:
        known.append((r['kic'], p, t, d, pos[r['kic']]))
LIM = 30.0
rng = random.Random(1)
print('kic,period_d,real_lt2,real_lt30,chance_lt2,chance_lt30')
for c in cands:
    k = c['kic']; ra, de = (float(c['ra']), float(c['dec'])) if c.get('ra') else pos.get(k, (None, None))
    if ra is None:
        print(f'{k},{c["period_d"]},,,,  # skipped: no coordinates'); continue
    p1, t1, d1 = float(c['period_d']), float(c['epoch_mjd']), float(c['duration_h']) / 24
    near = [(kk, p, t, d, E.sep_arcmin(ra, de, *pp)) for kk, p, t, d, pp in known if kk != k and abs(pp[1] - de) < LIM / 60 + 0.01]
    near = [x for x in near if x[4] <= LIM]
    def count(tt):
        a = b = 0
        for kk, p, t, d, s in near:
            if E.match(p1, tt, d1, p, t, d):
                b += 1; a += s <= 2
        return a, b
    r2, r30 = count(t1); c2 = c30 = 0
    for _ in range(N):
        x, y = count(t1 + rng.random() * p1); c2 += x; c30 += y
    print(f'{k},{p1},{r2},{r30},{c2/N:.2f},{c30/N:.2f}')
