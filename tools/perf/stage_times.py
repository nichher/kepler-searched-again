#!/usr/bin/env python3
"""Per-stage seconds from result files. Usage: stage_times.py NAME=DIR ..."""
import glob, statistics as st, sys
for arg in sys.argv[1:]:
    name, d = arg.split('=', 1)
    T = {k: [] for k in ('download', 'stitch', 'search', 'whiten_s', 'fold_s', 'gpu_wait_s')}
    nf = 0
    for fn in glob.glob(d + '/*.txt'):
        L = open(fn).read().split('\n'); h = L[0].split()
        if h[2:3] != ['ok']:
            nf += 1; continue
        for k in ('download', 'stitch', 'search'):
            T[k].append(float(h[h.index(k) + 1]))
        s = [x.split() for x in L if x.startswith('star ')]
        if s:
            for k in ('whiten_s', 'fold_s', 'gpu_wait_s'):
                T[k].append(float(s[0][s[0].index(k) + 1]))
    print(f'STAGES {name}: ok {len(T["download"])} other {nf} | ' + ' | '.join(
        f'{k} mean {st.mean(v):.2f} med {st.median(v):.2f} sum {sum(v):.0f}' for k, v in T.items() if v))
