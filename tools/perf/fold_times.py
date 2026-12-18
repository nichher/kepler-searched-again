#!/usr/bin/env python3
"""GPU fold time of kr_search outputs. Usage: fold_times.py DIR ...  (fold_s of the star line; kernel ms = last
field of the first pass's fold lines)."""
import glob, os, sys
ref = None
for d in sys.argv[1:]:
    fs = km = 0.0; n = 0; per = {}
    for fn in glob.glob(d + '/*.txt'):
        for ln in open(fn):
            f = ln.split()
            if f[:1] == ['star'] and 'fold_s' in f:
                v = float(f[f.index('fold_s') + 1]); fs += v; n += 1; per[os.path.basename(fn)] = v
            elif f[:1] == ['fold'] and len(f) == 11:
                km += float(f[10])
    if ref is None:
        ref = (fs, per)
    r = sorted(ref[1][k] / per[k] for k in per if k in ref[1] and per[k] > 0)
    q = (lambda p: r[int(p * (len(r) - 1))]) if r else (lambda p: float('nan'))
    print(f'FOLD {os.path.basename(os.path.dirname(d))}: {n} sources, fold_s sum {fs:.1f} (mean {fs / max(n, 1):.2f}), pass-1 screen+refine kernels {km / 1000:.1f} s; '
          f'speed-up vs first set: total {ref[0] / fs if fs else float("nan"):.2f}x, per source p10 {q(0.1):.2f} median {q(0.5):.2f} p90 {q(0.9):.2f}')
