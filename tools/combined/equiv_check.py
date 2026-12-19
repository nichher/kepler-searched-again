#!/usr/bin/env python3
"""Correctness gate of the combined pass on the rented GPUs (scripts/combined_star.sh CMB_EQUIV_LIST).
For each star with equivalence runs under ROOT (a machine's out/ directory, or extracted batches/live pulls; searched
recursively), compare byte for byte:
  combined dumps   p_eqcmbreal/dumps/K.dump   vs  p_eqreal/dumps/K.dump    (real, 14 durations)
                   p_eqcmbreal/dumps/K.x.dump vs  p_eqext/dumps/K.dump     (real, 18)
                   p_eqcmbflip/dumps/K.dump   vs  p_eqflip/dumps/K.dump    (inverted, 14)
                   p_eqcmbflip/dumps/K.x.dump vs  p_eqflipx/dumps/K.dump   (inverted, 18)
and the printed results p_{real,ext,flip,flipx}/stars/K.txt vs p_eq{...}/stars/K.txt without the status line and the
timing fields. Usage: equiv_check.py ROOT [ROOT ...]   Exit 0 = every pair identical and at least one star checked."""
import os, re, sys
PAIRS = [('p_eqcmbreal', '.dump', 'p_eqreal', 'p_real'), ('p_eqcmbreal', '.x.dump', 'p_eqext', 'p_ext'),
         ('p_eqcmbflip', '.dump', 'p_eqflip', 'p_flip'), ('p_eqcmbflip', '.x.dump', 'p_eqflipx', 'p_flipx')]
TIMING = re.compile(r'\b(whiten_s|fold_s|gpu_wait_s) [0-9.]+')


def index(roots):
    files = {}
    for r in roots:
        for d, _, fs in os.walk(r):
            for f in fs:
                p = os.path.join(d, f)
                parts = p.split(os.sep)
                if len(parts) >= 3 and parts[-3].startswith('p_') and parts[-2] in ('dumps', 'stars'):
                    files[(parts[-3], parts[-2], f)] = p
    return files


def body(p):
    lines = open(p).read().splitlines()[1:]   # without the status line (timings, combined fields)
    out = []
    for l in lines:
        if l.startswith('split '):
            continue
        if l.startswith('fold '):   # last column = per-fold time in ms (timing, not a result)
            l = l.rsplit(None, 1)[0]
        out.append(TIMING.sub(r'\1 T', l))
    return out


def main(roots):
    files = index(roots)
    kics = sorted({f.split('.')[0] for (d, kind, f) in files if d == 'p_eqreal' and kind == 'dumps'})
    bad = checked = 0
    for k in kics:
        for cd, ext, rd, pd in PAIRS:
            a, b = files.get((cd, 'dumps', k + ext)), files.get((rd, 'dumps', k + '.dump'))
            if not a or not b:
                print(f'{k} {rd}: MISSING dump ({cd}{ext}: {bool(a)}, {rd}: {bool(b)})'); bad += 1; continue
            da, db = open(a, 'rb').read(), open(b, 'rb').read()
            sa, sb = files.get((pd, 'stars', k + '.txt')), files.get((rd, 'stars', k + '.txt'))
            same_txt = bool(sa and sb) and body(sa) == body(sb)
            ok = da == db and len(da) > 0 and same_txt
            ntce = sum(l.startswith(b'tce ') for l in da.splitlines())
            print(f'{k} {pd:8s} vs {rd:10s} dump {"IDENTICAL" if da == db and da else "DIFFERENT"} ({len(da)} B, {ntce} tce)'
                  f'  printed {"identical" if same_txt else "DIFFERENT"}')
            bad += not ok; checked += 1
    print(f'{len(kics)} stars, {checked} pairs checked, {bad} problems')
    return 0 if checked and not bad else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:] or ['.']))
