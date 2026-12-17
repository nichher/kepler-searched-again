"""Simple front end for gate 3a: Kepler long-cadence PDCSAP light curves -> super-resolution
SES inputs (corr, norm2) for one trial transit duration, as float32 binaries.
NOT NASA's wavelet whitener (that is gate 3b); a robust stand-in so the fold kernels can be
compared on real data. Usage: make_ses.py <fits dir> <duration hours> <out prefix>"""
import glob, sys, numpy as np
from astropy.io import fits
from numpy.lib.stride_tricks import sliding_window_view as swv

d, dur_h, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
CAD_MIN, SR = 29.4243814, 3
BAD = 1 | 2 | 4 | 8 | 32 | 128 | 1024 | 2048 | 4096 | 16384   # attitude tweak, safe mode, coarse point, earth point, desat, manual excl, impulsive outlier, argabrightening, ...
fs = sorted(glob.glob(f'{d}/*_llc.fits'))
c0 = c1 = None; rows = []
for f in fs:
    t = fits.open(f)[1].data
    rows.append((t['CADENCENO'].astype(np.int64), t['PDCSAP_FLUX'].astype(np.float64), t['SAP_QUALITY']))
c0 = min(r[0][0] for r in rows); c1 = max(r[0][-1] for r in rows); n = int(c1 - c0 + 1)
r = np.full(n, np.nan); qid = np.full(n, -1)
for q, (cad, fl, qual) in enumerate(rows):
    ok = np.isfinite(fl) & ((qual & BAD) == 0)
    med = np.nanmedian(fl[ok])
    r[cad[ok] - c0] = fl[ok] / med - 1.0
    qid[cad - c0] = q

def run_median(x, w):           # NaN-aware running median, window w (odd), per quarter
    y = np.full_like(x, np.nan)
    for q in np.unique(qid[qid >= 0]):
        idx = np.where(qid == q)[0]; seg = x[idx]
        pad = np.pad(seg, w // 2, constant_values=np.nan)
        y[idx] = np.nanmedian(swv(pad, w), axis=1)
    return y

import warnings; warnings.simplefilter('ignore')
w_trend = int(2.0 * 24 * 60 / CAD_MIN) | 1          # 2-day median detrend (transit <= 15 h)
res = r - run_median(r, w_trend)
mad = run_median(np.abs(res), int(1.0 * 24 * 60 / CAD_MIN) | 1)
sig = 1.4826 * mad
good = np.isfinite(res) & np.isfinite(sig) & (sig > 0)
clip = good & (res > 6 * sig)                          # drop upward outliers only (transits are dips)
good &= ~clip
a = np.where(good, -res / np.where(good, sig, 1) ** 2, 0.0)    # matched-filter numerator per cadence
b = np.where(good, 1.0 / np.where(good, sig, 1) ** 2, 0.0)     # inverse variance
A = np.concatenate([[0], np.cumsum(a)]); B = np.concatenate([[0], np.cumsum(b)]); G = np.concatenate([[0], np.cumsum(good)])

D = dur_h * 60 / CAD_MIN                               # box width, cadences
ns = n * SR
c = np.arange(ns) / SR                                 # sub-sample centre, cadence units (cadence k spans [k-0.5,k+0.5])
lo, hi = c - D / 2, c + D / 2
kl = np.floor(lo + 0.5).astype(np.int64); kr = np.floor(hi + 0.5).astype(np.int64)
fl_ = (kl + 0.5) - lo; fr_ = hi - (kr - 0.5)           # partial overlaps of the end cadences
same = kl == kr
klc, krc = np.clip(kl, 0, n - 1), np.clip(kr, 0, n - 1)
inner_lo, inner_hi = np.clip(kl + 1, 0, n), np.clip(kr, 0, n)
corr = A[inner_hi] - A[np.minimum(inner_lo, inner_hi)]
norm2 = B[inner_hi] - B[np.minimum(inner_lo, inner_hi)]
cover = G[inner_hi] - G[np.minimum(inner_lo, inner_hi)]
vl = (kl >= 0) & (kl < n); vr = (kr >= 0) & (kr < n) & ~same
corr += np.where(vl, fl_ * a[klc], 0) + np.where(vr, fr_ * a[krc], 0)
norm2 += np.where(vl, fl_ ** 2 * b[klc], 0) + np.where(vr, fr_ ** 2 * b[krc], 0)
cover = cover + np.where(vl, fl_ * good[klc], 0) + np.where(vr, fr_ * good[krc], 0)
dead = cover < 0.5 * D                                 # mostly gap: de-emphasize, as TPS does
corr[dead] = 0; norm2[dead] = 0
corr.astype(np.float32).tofile(out + '.corr.f32'); norm2.astype(np.float32).tofile(out + '.norm2.f32')
ses = np.where(norm2 > 0, corr / np.sqrt(np.where(norm2 > 0, norm2, 1)), 0)
print(f'n_lc={n} n_sr={ns} first_cadence={c0} dur={dur_h}h box={D:.2f} cad  live={np.mean(norm2>0):.3f}  '
      f'SES std={np.std(ses[norm2>0]):.3f}  max SES={ses.max():.1f} at sub-sample {ses.argmax()}')
