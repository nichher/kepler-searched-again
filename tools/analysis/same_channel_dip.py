#!/usr/bin/env python3
"""Same-channel check for a single transit: do other stars on the same CCD channel dip at the same time?
For each cached Kepler light curve of a quarter that covers the epoch, the depth of a window of 15 h around T0
(median of the window vs the median of 0.75-3 d either side) is compared with the same statistic at 40 null
epochs within +-24 d. Prints the target, the same-channel stars (z = depth / null sd) and the other channels
of the module. Needs a cache from vet_events.fetch (one directory per star)."""
import glob, json, os, sys
import numpy as np
from astropy.io import fits

T0 = float(sys.argv[1]) - 54832.5 if len(sys.argv) > 1 else 55990.74 - 54832.5     # BKJD
QUARTER = int(sys.argv[2]) if len(sys.argv) > 2 else 12
TARGET = sys.argv[3] if len(sys.argv) > 3 else '010284655'
CACHE = sys.argv[4] if len(sys.argv) > 4 else '/work/lc_cache'
HW = 7.5 / 24
out = []
for d in sorted(glob.glob(CACHE + '/*')):
    kic = os.path.basename(d)
    for f in glob.glob(d + '/*_llc.fits'):
        try:
            h = fits.getheader(f)
            if h.get('QUARTER') != QUARTER:
                continue
            with fits.open(f) as hh:
                dd = hh[1].data
                t = np.asarray(dd['TIME'], float); x = np.asarray(dd['PDCSAP_FLUX'], float); q = np.asarray(dd['SAP_QUALITY'])
            ch, mod = int(h['CHANNEL']), int(h['MODULE'])
        except Exception:
            continue
        ok = np.isfinite(t) & np.isfinite(x) & (q == 0)
        t, x = t[ok], x[ok]
        if t.size < 500 or t.min() > T0 - 4 or t.max() < T0 + 4:
            continue
        x = x / np.median(x)

        def depth(c):
            w = np.abs(t - c) < HW; b = (np.abs(t - c) > 0.75) & (np.abs(t - c) < 3.0)
            return float(np.median(x[b]) - np.median(x[w])) if w.sum() >= 20 and b.sum() >= 60 else np.nan
        nul = np.array([v for v in (depth(T0 + s) for s in np.arange(-24, 24.1, 1.0)
                                    if abs(s) > 3.2 and t.min() < T0 + s - 3 and t.max() > T0 + s + 3) if np.isfinite(v)])
        out.append(dict(kic=kic, ch=ch, mod=mod, depth_ppm=depth(T0) * 1e6,
                        null_sd_ppm=float(nul.std()) * 1e6 if nul.size > 5 else np.nan))
tg = [x for x in out if x['kic'] == TARGET][0]
print('target depth %.0f ppm, null sd %.0f ppm (z %.1f), channel %d' % (tg['depth_ppm'], tg['null_sd_ppm'], tg['depth_ppm'] / tg['null_sd_ppm'], tg['ch']))
for name, sel in (('same channel', [x for x in out if x['ch'] == tg['ch'] and x['kic'] != TARGET]),
                  ('other channels, same module', [x for x in out if x['ch'] != tg['ch'] and x['mod'] == tg['mod']])):
    z = np.array([x['depth_ppm'] / x['null_sd_ppm'] for x in sel if np.isfinite(x['depth_ppm']) and x['null_sd_ppm'] > 0])
    print('%s: %d stars, median z %.2f, max z %.2f, z>3: %d, z>5: %d' % (name, z.size, np.median(z), z.max(), (z > 3).sum(), (z > 5).sum()))
