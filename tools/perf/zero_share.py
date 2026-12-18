#!/usr/bin/env python3
"""Share of zero-weight samples in the fold inputs (KR_DUMP_FOLD dirs under ROOT). Usage: zero_share.py ROOT"""
import glob, sys, numpy as np
z = []; zl = []
for d in sorted(glob.glob(sys.argv[1] + '/*')):
    try:
        c = np.fromfile(d + '/d01_corr.f32', '<f4'); n = np.fromfile(d + '/d01_norm.f32', '<f4')
    except OSError:
        continue
    zero = (c == 0) & (n == 0); e = np.diff(np.r_[0, zero.astype(np.int8), 0])
    L = np.flatnonzero(e == -1) - np.flatnonzero(e == 1)
    z.append(zero.mean()); zl.append(np.sort(L)[::-1][:8][np.sort(L)[::-1][:8] >= 512].sum() / zero.size)
z, zl = np.array(z), np.array(zl)
if z.size:
    print(f'ZERO SHARE: {z.size} sources; all zero-weight samples: median {np.median(z):.2f} p10 {np.quantile(z, .1):.2f} p90 {np.quantile(z, .9):.2f}; '
          f'in the 8 longest runs (what the screen skips): median {np.median(zl):.2f} p10 {np.quantile(zl, .1):.2f} p90 {np.quantile(zl, .9):.2f}')
