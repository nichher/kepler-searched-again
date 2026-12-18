#!/usr/bin/env python3
"""Draw a seeded random false-alarm calibration list from the main search lists.

Usage: make_fa_list.py MAIN_LISTS... --exclude fa10k.txt --n 80000 --seed 20261218 --out data/lists/fa80k.txt
Lines whose first comma-separated field is not a plain KIC number are ignored (so a CSV such as
data/known/dr25_koi_ephem.csv works as an exclude list); stars in --exclude (earlier false-alarm stages) are skipped,
so the new noise sample is independent of fainv10k / fascr10k. The order is a seeded shuffle, so the first
M lines of a bigger list are themselves a random sample (smaller stages can use a prefix).
"""
import argparse, random, re

ap = argparse.ArgumentParser()
ap.add_argument('lists', nargs='+'); ap.add_argument('--exclude', action='append', default=[])
ap.add_argument('--n', type=int, required=True); ap.add_argument('--seed', type=int, default=20261218)
ap.add_argument('--out', required=True)
a = ap.parse_args()
num = re.compile(r'^\d+$')
def read(paths):
    out = []
    for p in paths:
        out += [l.split(',')[0].strip() for l in open(p) if num.match(l.split(',')[0].strip())]
    return out
pool = list(dict.fromkeys(read(a.lists)))
excl = set(read(a.exclude))
pool = [k for k in pool if k not in excl]
random.Random(a.seed).shuffle(pool)
if a.n > len(pool):
    raise SystemExit(f'asked for {a.n} stars, only {len(pool)} available')
with open(a.out, 'w') as f:
    f.write(f'# false-alarm calibration list: {a.n} of {len(pool)} main-list stars not in {",".join(a.exclude) or "-"}, seed {a.seed}\n')
    f.write('\n'.join(pool[:a.n]) + '\n')
print(f'{a.out}: {a.n} stars (pool {len(pool)})')
