#!/usr/bin/env python3
"""Short-cadence (1-minute) front end for tools/kr_search.cu.

Kepler short-cadence light curves (kplr<KIC>-<stamp>_slc.fits, one file per month, 58.85 s cadences)
-> the dump that tests/octave/pilot/stitch_dump.m writes for long cadence (flux.f64, qlabel.f64, ...,
meta.txt), so the C whitening, de-emphasis and GPU fold run unchanged on 1-minute data.

NASA never ran TPS on short cadence, so this is not NASA's stitching. Per month (one file = one
whitening segment, its own label):
  * PDCSAP flux, cadences with SAP_QUALITY anomaly bits (as tools/inj_depth.py) or NaN dropped;
  * optional binning of BIN consecutive cadences (default 2: ~2 min, still >= 7 samples in a 15 min
    transit; halves the fold's work);
  * flux / median - 1, minus a slow trend (median of 0.5 d windows, linearly interpolated), which removes
    spot modulation that the wavelet whitener would otherwise have to absorb; a transit of <= 2 h moves a
    12 h median by little;
  * positive outliers (flares, > POS_SIG robust sigma above the detrended series) are filled like gaps;
  * gaps inside a month filled linearly plus white noise of the month's point-to-point scatter, listed as
    fill cadences (weight 0 in the fold).
Cadences between months get label -1 and are listed as gaps (weight 0).

The star's months are split into blocks wherever two observed months are more than MAX_GAP_D days apart,
or where a month would make the block longer than MAX_SPAN_D days (defaults: no split). Each block is its own dump DUMP/bNN, because the fold's work grows with
(span of the cadence series) x (number of trial periods), and the period grid grows with the span too.

Usage: sc_dump.py FITSDIR DUMPDIR KIC [--bin 2] [--max-gap-d D] [--max-span-d D] (or env SC_BIN, SC_MAX_GAP_D, SC_MAX_SPAN_D)
Writes DUMPDIR/bNN/{flux.f64,...,meta.txt} and DUMPDIR/blocks.txt ("bNN months ncad span_d t0_bkjd").
"""
import argparse, glob, os, sys
import numpy as np

SC_D = 58.84876 / 86400            # Kepler short cadence, days
ANOMALY_BITS = 1 | 2 | 4 | 8 | 16 | 128
BKJD2MJD = 2454833.0 - 2400000.5


def read_month(path):
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        cad = np.asarray(d['CADENCENO'], np.int64)
        t = np.asarray(d['TIME'], float)
        f = np.asarray(d['PDCSAP_FLUX'], float)
        q = np.asarray(d['SAP_QUALITY'], np.int64)
        hdr = h[0].header
        return dict(cad=cad, t=t, f=f, q=q, quarter=hdr.get('QUARTER', -1), month=hdr.get('SEASON', -1),
                    name=os.path.basename(path))


def slow_trend(x, good, per_bin, win):
    """median of consecutive windows of `win` samples (good samples only), interpolated to every sample"""
    n = x.size
    centres, meds = [], []
    for a in range(0, n, win):
        g = good[a:a + win]
        if g.sum() >= max(10, win // 4):
            centres.append(a + win / 2.0); meds.append(np.median(x[a:a + win][g]))
    if len(centres) < 2:
        return np.full(n, np.median(x[good]) if good.any() else 0.0)
    return np.interp(np.arange(n), centres, meds)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fitsdir'); ap.add_argument('dumpdir'); ap.add_argument('kic', type=int)
    ap.add_argument('--bin', type=int, default=int(os.environ.get('SC_BIN', 2)))
    ap.add_argument('--max-gap-d', type=float, default=float(os.environ.get('SC_MAX_GAP_D', 1e9)))
    ap.add_argument('--max-span-d', type=float, default=float(os.environ.get('SC_MAX_SPAN_D', 1e9)),
                    help='start a new block when a month would make the block span more than this')
    ap.add_argument('--trend-d', type=float, default=float(os.environ.get('SC_TREND_D', 0.5)))
    ap.add_argument('--safemode-d', type=float, default=float(os.environ.get('SC_SAFEMODE_D', 0.5)))
    ap.add_argument('--pos-sig', type=float, default=float(os.environ.get('SC_POS_SIG', 5.0)))
    ap.add_argument('--inject', default=os.environ.get('SC_INJECT', ''),
                    help='"P_d,t0_bkjd,depth_ppm,dur_h": box transit multiplied into the flux (tests)')
    a = ap.parse_args()
    B = max(1, a.bin)
    files = sorted(glob.glob(os.path.join(a.fitsdir, '*_slc.fits')))
    if not files:
        print('no slc files', file=sys.stderr); return 2
    months = []
    for p in files:
        m = read_month(p)
        ok = np.isfinite(m['t']) & np.isfinite(m['f']) & ((m['q'] & ANOMALY_BITS) == 0) & (m['f'] > 0)
        if ok.sum() < 1000:
            print(f'skip {m["name"]}: {ok.sum()} good cadences', file=sys.stderr); continue
        m['ok'] = ok
        months.append(m)
    if not months:
        print('no usable months', file=sys.stderr); return 2
    months.sort(key=lambda m: m['cad'][0])
    # a cadence-number -> time map from every month (linear: SC cadences are uniform within ~1e-6 d)
    allc = np.concatenate([m['cad'][np.isfinite(m['t'])] for m in months])
    allt = np.concatenate([m['t'][np.isfinite(m['t'])] for m in months])
    slope, icpt = np.polyfit(allc - allc[0], allt, 1); icpt -= slope * allc[0]
    # blocks
    blocks, cur = [], [months[0]]
    for m in months[1:]:
        gap_d = (m['cad'][0] - cur[-1]['cad'][-1]) * SC_D
        span_d = (m['cad'][-1] - cur[0]['cad'][0]) * SC_D
        if gap_d > a.max_gap_d or span_d > a.max_span_d:
            blocks.append(cur); cur = [m]
        else:
            cur.append(m)
    blocks.append(cur)
    inj = None
    if a.inject:
        P, t0, dep, dh = (float(v) for v in a.inject.split(','))
        inj = (P, t0, dep * 1e-6, dh / 24)
    os.makedirs(a.dumpdir, exist_ok=True)
    rng = np.random.default_rng(a.kic)
    summary = []
    for bi, blk in enumerate(blocks):
        c0 = blk[0]['cad'][0]; c1 = blk[-1]['cad'][-1]
        n = (c1 - c0) // B + 1
        flux = np.zeros(n); lab = np.full(n, -1.0); gapmask = np.ones(n, bool); fillmask = np.zeros(n, bool)
        for k, m in enumerate(blk):
            ok = m['ok']
            f = m['f'].copy()
            if inj is not None:
                P, t0, dep, dd = inj
                ph = ((m['t'] - t0 + 0.5 * P) % P) - 0.5 * P
                f[np.isfinite(ph) & (np.abs(ph) < dd / 2)] *= (1 - dep)
            bidx = (m['cad'] - c0) // B
            lo, hi = bidx.min(), bidx.max()
            nb = hi - lo + 1
            s = np.bincount(bidx[ok] - lo, weights=f[ok], minlength=nb)
            cnt = np.bincount(bidx[ok] - lo, minlength=nb)
            # a bin needs all B cadences good (a half-empty bin has a different noise level)
            good = cnt == B
            x = np.zeros(nb); x[good] = s[good] / B
            med = np.median(x[good])
            x[good] = x[good] / med - 1
            win = max(20, int(round(a.trend_d / (SC_D * B))))
            x[good] -= slow_trend(x, good, B, win)[good]
            sig = 1.4826 * np.median(np.abs(x[good] - np.median(x[good])))
            pos = good & (x > a.pos_sig * sig)
            # widen each flare by two bins on each side
            if pos.any():
                pi = np.flatnonzero(pos)
                for d in (-2, -1, 1, 2):
                    j = pi + d; j = j[(j >= 0) & (j < nb)]; pos[j] = True
                pos &= good
            good2 = good & ~pos
            p2p = 1.4826 * np.median(np.abs(np.diff(x[good2]))) / np.sqrt(2)
            gi = np.flatnonzero(good2)
            y = np.interp(np.arange(nb), gi, x[gi])
            bad = ~good2
            y[bad] += p2p * rng.standard_normal(bad.sum())
            sl = slice(lo, hi + 1)
            flux[sl] = y; lab[sl] = k + 1; gapmask[sl] = False; fillmask[sl] = bad
        d = os.path.join(a.dumpdir, f'b{bi:02d}')
        os.makedirs(d, exist_ok=True)
        w = lambda name, v: np.asarray(v, '<f8').tofile(os.path.join(d, name))  # noqa: E731
        w('flux.f64', flux); w('qlabel.f64', lab); w('outind.f64', np.zeros(n)); w('outfill.f64', [])
        w('posout.f64', []); w('gapidx.f64', np.flatnonzero(gapmask) + 1.0); w('fillidx.f64', np.flatnonzero(fillmask) + 1.0)
        w('outidx.f64', []); w('discidx.f64', []); w('deemph0.f64', np.ones(n)); w('durations.f64', [0.5, 1, 2])
        cad_d = SC_D * B
        cph = 1 / (cad_d * 24)
        # mid-time of the first bin and start of the first bin (BKJD -> MJD), from the cadence -> time fit
        tmid = icpt + slope * (c0 + (B - 1) / 2.0)
        tstart = tmid - cad_d / 2
        with open(os.path.join(d, 'meta.txt'), 'w') as fo:
            fo.write(f'kic {a.kic}\nncad {n}\nsr 3\ncph {cph:.17g}\ncpd {24 * cph:.17g}\nt0mjd {tmid + BKJD2MJD:.10f}\n'
                     f'minses 3\nrho 0.95\nt0start_mjd {tstart + BKJD2MJD:.10f}\ntweak_cad {12 * 30 // B}\nsafemode_days {a.safemode_d}\n'
                     f'max_ar_order 25\nmax_corr_win_x 5\ndropout_thr 1000000\ntransit_thr 7.1\nvar_win_x 7\n'
                     f'zero_cross 0\ndisc_shape 0 1\nsc_bin {B}\nsc_months {len(blk)}\n')
        span = n * cad_d
        summary.append(f'b{bi:02d} {len(blk)} {n} {span:.2f} {tmid:.6f} ' + ','.join(str(m['quarter']) for m in blk))
    with open(os.path.join(a.dumpdir, 'blocks.txt'), 'w') as fo:
        fo.write('\n'.join(summary) + '\n')
    print('\n'.join(summary))
    return 0


if __name__ == '__main__':
    sys.exit(main())
