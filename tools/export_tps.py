"""Kepler long-cadence FITS -> flat table for building a NASA tpsInputStruct (gate 3b).
Columns: cadence, startMJD, midMJD, endMJD, flux, sigma, targetGap, cadenceGap, quarter, quality.
Covers cadences start..end (DR25 TPS used 1105..72531, i.e. Q1-Q17)."""
import glob, sys, numpy as np
from astropy.io import fits
d, out = sys.argv[1], sys.argv[2]
c_start, c_end = int(sys.argv[3]), int(sys.argv[4])
n = c_end - c_start + 1
mid = np.full(n, np.nan); flux = np.full(n, np.nan); sig = np.full(n, np.nan)
qtr = np.full(n, -1); qual = np.zeros(n, np.int64); present = np.zeros(n, bool)
for f in sorted(glob.glob(f'{d}/*_llc.fits')):
    h = fits.open(f); t = h[1].data; q = h[0].header['QUARTER']
    cad = t['CADENCENO'].astype(np.int64); k = cad - c_start; m = (k >= 0) & (k < n)
    k = k[m]
    tt = t['TIME'][m]; okt_ = np.isfinite(tt)
    mid[k[okt_]] = tt[okt_]; flux[k] = t['PDCSAP_FLUX'][m]; sig[k] = t['PDCSAP_FLUX_ERR'][m]
    qtr[k] = q; qual[k] = t['SAP_QUALITY'][m]; present[k[okt_]] = True   # no valid TIME -> cadence gap
idx = np.arange(n); okt = np.isfinite(mid)
# fill missing timestamps: interpolate inside, extrapolate at the long-cadence spacing outside
step = 29.4243814 / 1440
fill = np.interp(idx, idx[okt], mid[okt])
lo, hi = idx[okt][0], idx[okt][-1]
fill[:lo] = mid[lo] - (lo - idx[:lo]) * step
fill[hi + 1:] = mid[hi] + (idx[hi + 1:] - hi) * step
mid = fill
half = 29.4243814 / 1440 / 2
bkjd2mjd = 2454833.0 - 2400000.5
cadgap = ~present
# quarter label for absent cadences: nearest present neighbour's quarter
qf = qtr.copy()
for i in np.where(qf < 0)[0]:
    j = np.argmin(np.abs(np.where(qtr >= 0)[0] - i)); qf[i] = qtr[np.where(qtr >= 0)[0][j]]
tgtgap = ~np.isfinite(flux)
flux[tgtgap] = 0; sig[tgtgap] = 0
tab = np.column_stack([c_start + idx, mid - half + bkjd2mjd, mid + bkjd2mjd, mid + half + bkjd2mjd,
                       flux, sig, tgtgap, cadgap, qf, qual])
np.savetxt(out, tab, fmt=['%d', '%.8f', '%.8f', '%.8f', '%.6f', '%.6f', '%d', '%d', '%d', '%d'])
print(f'{n} cadences {c_start}-{c_end}; target gaps {tgtgap.sum()}, cadence gaps {cadgap.sum()}, quarters {sorted(set(qf))}')
