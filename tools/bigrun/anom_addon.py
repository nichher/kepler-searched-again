#!/usr/bin/env python3
"""Big-run CPU add-on: anomaly (weirdness) features of one KBonus background source, from the light curve the
search passes already used (scripts/bigrun_star.sh cache: <pid09>/*_llc.fits from tools/kbonus/kbonus_to_llc.py).
Builds the same npz layout tools/analysis/weird_fetch.py writes (time, pdc, sap, qual, quarter; sorted by time) and
calls the unchanged tools/analysis/weird_features.features(), so background sources get the same features as the
main-run stars and can be scored together by tools/analysis/weird_score.py.
Note: PDCSAP_FLUX in the cache is KBonus flux (KB_FLUX, default flat = KBonus's 2-day-flattened PSF flux), not
Kepler PDC: slow-variability features (slow_brt, amp, per_frac at P > 2 d) are therefore not comparable with the
main-run stars; score background sources against each other (weird_score.py on the background features alone).
Usage: anom_addon.py CACHE_DIR PID OUT.json"""
import glob, json, os, sys, tempfile

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'analysis'))
import weird_features  # noqa: E402


def to_npz(cdir, pid, out):
    parts = []
    for p in sorted(glob.glob(os.path.join(cdir, '*_llc.fits'))):
        with fits.open(p, memmap=False) as h:
            if int(h[0].header.get('KEPLERID', -1)) != pid:
                raise IOError(f'{os.path.basename(p)}: KEPLERID mismatch')
            q = int(h[0].header.get('QUARTER', -1))
            d = h[1].data
            parts.append((np.asarray(d['TIME'], float), np.asarray(d['PDCSAP_FLUX'], float),
                          np.asarray(d['SAP_FLUX'], float), np.asarray(d['SAP_QUALITY'], np.int64),
                          np.full(len(d), q, np.int32)))
    if not parts:
        raise IOError('no cached quarters')
    t, pdc, sap, qual, quarter = (np.concatenate(x) for x in zip(*parts))
    o = np.argsort(t)
    np.savez_compressed(out, time=t[o], pdc=pdc[o].astype(np.float32), sap=sap[o].astype(np.float32),
                        qual=qual[o].astype(np.int32), quarter=quarter[o])


def main():
    cdir, pid, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    with tempfile.TemporaryDirectory() as td:
        npz = os.path.join(td, f'{pid}.npz')   # features() takes the id from the file name
        to_npz(cdir, pid, npz)
        row = weird_features.features(npz)
    row['source'] = 'kbonus'
    tmp = out + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(row, fh, default=lambda x: x.item() if hasattr(x, 'item') else str(x))
    os.replace(tmp, out)
    print(row.get('status'))


if __name__ == '__main__':
    main()
