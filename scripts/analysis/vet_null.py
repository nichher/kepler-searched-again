#!/usr/bin/env python3
"""Null test for vet_periodic.py's depth: run its detrending and per-transit box depth at the candidate's
epoch and at 40 random epochs (same period and duration). Also print the mean and median of the
out-of-transit residuals: x / running median - 1 has a non-zero mean when the noise is skewed, and the box
depth (a mean) then reports that offset as a dip at every epoch.
Usage: vet_null.py KIC PERIOD EPOCH_MJD DUR_H"""
import sys, os, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import vet_periodic as vp
from vet_events import fetch

kic, P, ep, dur_h = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
files = fetch(kic, '/tmp/c')
base = dict(kic=kic, period_d=P, duration_h=dur_h)
o, _ = vp.vet(dict(base, epoch_mjd=ep), files)
print('candidate epoch:', {k: o.get(k) for k in ('depth_ppm', 'snr', 'n_tr', 'fails')})
lc = vp.load_lc(files)
good = (lc['q'] == 0) & np.isfinite(lc['t']) & np.isfinite(lc['pdc'])
t, x, qt = lc['t'][good], lc['pdc'][good], lc['qt'][good]
none = np.zeros(t.size, bool)
r = x / vp.detrend(t, x, qt, none, max(1.0, 4 * dur_h / 24)) - 1
r = r[np.isfinite(r)]
print(f'residuals: mean {1e6*r.mean():.1f} ppm, median {1e6*np.median(r):.1f} ppm, '
      f'skew {float(((r-r.mean())**3).mean()/r.std()**3):.2f}, n {r.size}')
rng = np.random.default_rng(5)
d = []
for k in range(40):
    oo, _ = vp.vet(dict(base, epoch_mjd=ep + rng.uniform(0.1, 0.9) * P), files)
    d.append((oo.get('depth_ppm'), oo.get('snr')))
d = np.array(d, float)
print(f'random epochs: depth median {np.nanmedian(d[:,0]):.1f} ppm, spread {np.nanstd(d[:,0]):.1f}; '
      f'SNR median {np.nanmedian(d[:,1]):.2f}, max {np.nanmax(d[:,1]):.2f}, fraction SNR>=7.1 {np.mean(d[:,1]>=7.1):.2f}')
