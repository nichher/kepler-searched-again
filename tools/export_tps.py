"""Kepler long-cadence FITS -> flat table for building a NASA tpsInputStruct (gate 3b).
Columns: cadence, startMJD, midMJD, endMJD, flux, sigma, targetGap, cadenceGap, quarter, quality.
Covers cadences start..end (DR25 TPS used 1105..72531, i.e. Q1-Q17).
Usage: export_tps.py FITSDIR OUT START END [KIC]   (with KIC, every file's KEPLERID must match)
KR_INVERT=1: invert the flux about its per-quarter median (false-alarm runs; self-lensing search)."""
import glob, sys, numpy as np
from astropy.io import fits
d, out = sys.argv[1], sys.argv[2]
c_start, c_end = int(sys.argv[3]), int(sys.argv[4])
kic = int(sys.argv[5]) if len(sys.argv) > 5 else None
n = c_end - c_start + 1
mid = np.full(n, np.nan); flux = np.full(n, np.nan); sig = np.full(n, np.nan)
qtr = np.full(n, -1); qual = np.zeros(n, np.int64); present = np.zeros(n, bool)
for f in sorted(glob.glob(f'{d}/*_llc.fits')):
    h = fits.open(f); t = h[1].data; q = h[0].header['QUARTER']
    assert kic is None or int(h[0].header['KEPLERID']) == kic, f'{f}: KEPLERID {h[0].header["KEPLERID"]} is not {kic}'
    cad = t['CADENCENO'].astype(np.int64); k = cad - c_start; m = (k >= 0) & (k < n)
    k = k[m]
    assert not present[k].any() and not (qtr[k] >= 0).any(), f'{f}: cadences already filled by another file'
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
# Cadences in no file keep quarter -1: NASA's stitching treats quarters < 0 as inter-quarter gaps
# (it relabels intra-quarter gaps itself, get_segments_and_gap_fill_info.m).
qf = qtr.copy()
# KR_INVERT=1: inverted light curve (as DR25's false-alarm runs: flux reflected about its median, per
# quarter). Real transits become brightenings and drop out; what the search then finds is false alarms,
# or genuine brightenings (self-lensing binaries: a white dwarf magnifying its companion once per orbit).
import os
if os.environ.get('KR_INVERT') == '1':
    for q in np.unique(qtr[qtr >= 0]):
        sel = (qtr == q) & np.isfinite(flux) & ~cadgap
        if sel.any():
            med = np.median(flux[sel]); flux[sel] = 2 * med - flux[sel]
tgtgap = ~np.isfinite(flux) | cadgap | ~(np.isfinite(sig) & (sig >= 0))
flux[tgtgap] = 0; sig[tgtgap] = 0
tab = np.column_stack([c_start + idx, mid - half + bkjd2mjd, mid + bkjd2mjd, mid + half + bkjd2mjd,
                       flux, sig, tgtgap, cadgap, qf, qual])
np.savetxt(out, tab, fmt=['%d', '%.8f', '%.8f', '%.8f', '%.6f', '%.6f', '%d', '%d', '%d', '%d'])
assert okt.sum() >= 2, 'need at least two valid timestamps'
print(f'{n} cadences {c_start}-{c_end}; target gaps {tgtgap.sum()}, cadence gaps {cadgap.sum()}, quarters {sorted(set(qf))}')
