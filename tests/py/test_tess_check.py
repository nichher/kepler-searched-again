"""Synthetic checks of tools/analysis/tess_check.py's measuring and labelling (no network)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import tess_check as tc

rng = np.random.default_rng(1)
t = np.arange(1700.0, 1755.0, 2 / 1440)            # two 27-day sectors at 2-min cadence
noise = 300e-6
P, t0, dur = 5.0, 1702.3, 3 / 24


def curve(depth):
    f = 1 + rng.normal(0, noise, t.size)
    ph = ((t - t0) / P + 0.5) % 1 - 0.5
    f[np.abs(ph * P) < dur / 2] -= depth
    return f


def row(**kw):
    r = dict(toi_match='', have_tess=1, ntr_cov=10, snr_exp=20.0, depth_exp=500e-6, sig_pred=np.nan, depth_pred=np.nan,
             sig_best=np.nan, depth_best=np.nan, phase_known=1)
    r.update(kw); return r


# a 500 ppm dip is measured near 500 ppm, well above 3 sigma; no dip gives ~0
d, e, n, ntr = tc.box_depth(t, curve(500e-6), P, t0, dur)
assert abs(d - 500e-6) < 100e-6 and d / e > 10 and ntr >= 10, (d, e, ntr)
d0, e0, _, _ = tc.box_depth(t, curve(0), P, t0, dur)
assert abs(d0 / e0) < 4, d0 / e0
snr, _ = tc.expected_snr(t, curve(0), P, dur, 500e-6)
assert 20 < snr < 60, snr
# the scan finds a dip whose phase is off by 0.1 d
b = tc.scan(t, curve(500e-6), P, t0 + 0.1, dur, 0.2, 0.0)
assert b[0] > 10 and abs(b[5] - t0) < 0.02, b
# labels
assert tc.label(row(toi_match='TOI 1234.01 PC'))[0] == 'TOI match'
assert tc.label(row(have_tess=0))[0] == 'TESS-silent'
assert tc.label(row(ntr_cov=1))[0] == 'TESS-silent'
assert tc.label(row(snr_exp=4))[0] == 'TESS-silent'
assert tc.label(row(sig_pred=12, depth_pred=480e-6))[0] == 'TESS-consistent'
assert tc.label(row(sig_pred=1, depth_pred=30e-6, sig_best=1.5, depth_best=40e-6))[0] == 'TESS-contradicts'
assert tc.label(row(sig_pred=1, depth_pred=30e-6, sig_best=9, depth_best=500e-6))[0] == 'TESS-unclear'
assert tc.label(row(phase_known=0, sig_pred=1, depth_pred=30e-6, sig_best=9, depth_best=500e-6))[0] == 'TESS-consistent'
assert tc.label(row(sig_pred=20, depth_pred=5000e-6))[0] == 'TESS-unclear'
# TOI period matching, harmonics included
tois = {'111': [{'TOI': '9.01', 'Period (days)': '10.0', 'TFOPWG Disposition': 'PC'}]}
assert tc.toi_lookup(tois, '111', 5.0)[0].startswith('TOI 9.01')
assert tc.toi_lookup(tois, '111', 7.0)[0] == ''
assert abs(tc.mjd_to_btjd(58000.0) - 1000.5) < 1e-9
print('tess_check ok')
# nan expected SNR is silent, not contradicts; outlier clip keeps a real dip and drops a lone spike
assert tc.label(row(snr_exp=float('nan'), sig_pred=-5))[0] == 'TESS-silent'
f = curve(500e-6); f[100] = 0.8; f[200] = 1.2
k = tc.clip(f, 500e-6)
assert not k[100] and not k[200] and k.sum() > f.size - 50
d, e, _, _ = tc.box_depth(t[k], f[k], P, t0, dur)
assert abs(d - 500e-6) < 100e-6
print('tess_check nan/clip ok')
