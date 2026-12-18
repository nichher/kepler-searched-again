#!/usr/bin/env python3
"""Post-search shared-glitch veto for big-run detections (docs/bigrun_plan.md).

The shared-glitch mask (data/glitch_mask/weird_full_intervals.csv, branch glitch-mask e8cdcfc3; reviewed epochs in
data/glitch_mask/reviewed_epochs.csv: BKJD 996.3 and 1446.1 are real eclipses and stay unmasked) is applied AFTER
the search, not as cadence masking inside it: masking would change the whitening input and break the
NASA-equivalence of the search and its comparability with the earlier normal pass. A detection is flagged
'glitch' when its transit epochs fall in mask intervals so often that the signal could be built from them:
  frac = masked epochs / epochs inside the data span (centre within dur/2 of an interval), and
  veto if frac >= --max-frac (0.5) or the unmasked epochs number < --min-left (3, the search's own minimum).
Default mask: the mid-data intervals only (near_gap = 0); --gap-edges adds the rest.
The data span per source is, per cached quarter, its first..last valid time (--cache); without a cache the
mission's quarter boundaries are used and the row says span=approx.

Usage: glitch_veto.py OUTDIR [--mask CSV] [--cache DIR] [--out veto.csv] [--min-mes 7.1]
  OUTDIR holds p_<pass>/stars/<pid>.txt from scripts/bigrun_star.sh."""
import argparse, csv, glob, math, os, re

import numpy as np

MJD_BKJD = 54832.5
# Kepler quarter boundaries (BKJD, approximate, Q0-Q17), for the cached-quarter data span
QB = {0: (120.5, 131.5), 1: (131.5, 164.0), 2: (169.7, 258.5), 3: (260.2, 349.5), 4: (352.4, 442.2), 5: (443.5, 538.2),
      6: (539.4, 629.3), 7: (630.2, 719.6), 8: (735.4, 802.3), 9: (808.5, 905.9), 10: (906.8, 1000.3), 11: (1001.2, 1098.3),
      12: (1099.4, 1182.0), 13: (1182.8, 1273.1), 14: (1274.1, 1371.3), 15: (1373.0, 1471.1), 16: (1472.1, 1558.0),
      17: (1559.2, 1591.0)}


def load_mask(path, gap_edges=False):
    # default: the 32 mid-data intervals (near_gap = 0, 2.5 % of the mission; data/glitch_mask/README.md). The 114
    # gap-edge intervals (12.6 %) are where the search's own edge handling already acts; --gap-edges adds them.
    iv = sorted((float(r['start_bkjd']), float(r['end_bkjd'])) for r in csv.DictReader(open(path))
                if gap_edges or r.get('near_gap', '0') == '0')
    merged = []
    for s, e in iv:                     # merge overlaps so the binary search below is valid
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return np.array([m[0] for m in merged]), np.array([m[1] for m in merged])


def span(cache, pid):
    """(data span segments, exact?) : per cached quarter, first..last time with finite flux (BKJD); without a
    cache the approximate quarter boundaries of the whole mission (flagged in the output)."""
    if cache:
        d = os.path.join(cache, f'{pid:09d}')
        segs = []
        for p in sorted(glob.glob(os.path.join(d, '*_llc.fits'))):
            from astropy.io import fits
            with fits.open(p, memmap=False) as h:
                t = np.asarray(h[1].data['TIME'], float); f = np.asarray(h[1].data['PDCSAP_FLUX'], float)
            ok = np.isfinite(t) & np.isfinite(f)
            if ok.any():
                segs.append((t[ok].min(), t[ok].max()))
        if segs:
            return segs, True
    return [QB[q] for q in sorted(QB)], False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('outdir'); ap.add_argument('--mask', default='data/glitch_mask/weird_full_intervals.csv')
    ap.add_argument('--cache'); ap.add_argument('--out', default='glitch_veto.csv')
    ap.add_argument('--min-mes', type=float, default=7.1); ap.add_argument('--max-frac', type=float, default=0.5)
    ap.add_argument('--min-left', type=int, default=3)
    ap.add_argument('--gap-edges', action='store_true', help='also use the 114 gap-edge intervals')
    a = ap.parse_args()
    ms, me = load_mask(a.mask, a.gap_edges)

    def masked(tc, half):
        k = np.searchsorted(ms, tc + half, side='right') - 1
        return k >= 0 and tc - half <= me[k]

    rows = []
    for f in sorted(glob.glob(os.path.join(a.outdir, 'p_*', 'stars', '*.txt'))):
        ps = f.split(os.sep)[-3][2:]
        pid = int(os.path.basename(f)[:-4])
        sp = None
        for line in open(f):
            x = line.split()
            if not x or x[0] != 'tce' or float(x[4]) < a.min_mes:
                continue
            if sp is None:
                sp, exact = span(a.cache, pid)
            P, ep, dur = float(x[5]), float(x[6]) - MJD_BKJD, float(x[3]) / 24
            n_in = n_m = 0
            for lo, hi in sp:
                for tc in ep + P * np.arange(math.ceil((lo - ep) / P), math.floor((hi - ep) / P) + 1):
                    n_in += 1
                    n_m += masked(tc, dur / 2)
            frac = n_m / n_in if n_in else float('nan')
            veto = n_in > 0 and (frac >= a.max_frac or n_in - n_m < a.min_left)
            rows.append(dict(pid=pid, pass_=ps, search_pass=x[2], mes=x[4], period_d=x[5], epoch_mjd=x[6], duration_h=x[3],
                             epochs_in_data=n_in, epochs_masked=n_m, masked_frac=round(frac, 3) if n_in else '',
                             glitch_veto=int(veto), span='cache' if exact else 'approx'))
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ['pid'])
        w.writeheader(); w.writerows(rows)
    print(f'{len(rows)} detections, {sum(r["glitch_veto"] for r in rows)} vetoed by the shared-glitch mask')


if __name__ == '__main__':
    main()
