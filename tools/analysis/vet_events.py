#!/usr/bin/env python3
"""Look at the light curve around single events: plot + shape metrics, to sort real transit-like dips
from the usual Kepler single-event impostors.

Impostors and what separates them:
  - sudden pixel sensitivity dropout (SPSD): a step down that does not recover -> large 'step'
  - stellar variability / spot: no flat baseline, the dip is part of a wave -> large 'wiggle'
  - systematic at a gap edge or momentum dump -> 'gap_near', 'qual' flags
  - eclipsing-binary eclipse: V-shaped and/or deep (shape needs a look; depth > ~3% is suspicious)
A transit: flat baseline both sides at the same level, a dip of duration ~ the matched template, and
the same dip in SAP flux (so not made by PDC's corrections).

Input: CSV with columns kic, time_mjd, dur_h (single_events.py output; double candidates are passed with
--double: t1_mjd/t2_mjd). Downloads long-cadence FITS from STScI's AWS mirror into --cache.
Output: --outdir/<kic>.png and --outdir/metrics.csv, with pass=1 for events that look transit-like by the
numbers (SNR >= 7 in PDC, same depth in SAP within 2x, >= 3 unflagged in-event cadences and < 50% of them
flagged, no step > 4 sigma, out-of-event variability < 1.5x the depth, no data gap within the event).
Pass is a pre-filter for looking, not a verdict.
Usage: vet_events.py candidates.csv --top 40 --outdir vet --cache lc_cache
"""
import argparse, csv, glob, math, os, re, sys, urllib.request
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S3 = 'https://stpubdata.s3.amazonaws.com'
BKJD_TO_MJD = 2454833.0 - 2400000.5


def fetch(kic, cache):
    kp = f'{kic:09d}'
    d = os.path.join(cache, kp)
    if os.path.isdir(d) and glob.glob(os.path.join(d, '*_llc.fits')):
        return sorted(glob.glob(os.path.join(d, '*_llc.fits')))
    os.makedirs(d, exist_ok=True)
    pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    xml = urllib.request.urlopen(f'{S3}/?list-type=2&prefix={pre}', timeout=60).read().decode()
    keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_llc\.fits)</Key>', xml)))
    out = []
    for k in keys:
        p = os.path.join(d, os.path.basename(k))
        if not os.path.exists(p):
            urllib.request.urlretrieve(f'{S3}/{k}', p + '.part'); os.replace(p + '.part', p)
        out.append(p)
    return out


def load(files):
    T, P, S, Q, QT = [], [], [], [], []
    for f in files:
        with fits.open(f) as h:
            t = h[1].data
            q = h[0].header.get('QUARTER', -1)
            tt = np.asarray(t['TIME'], float) + BKJD_TO_MJD
            for arr, col in ((P, 'PDCSAP_FLUX'), (S, 'SAP_FLUX')):
                x = np.asarray(t[col], float); m = np.nanmedian(x); arr.append(x / m if m else x)
            T.append(tt); Q.append(np.asarray(t['SAP_QUALITY'], int)); QT.append(np.full(tt.size, q))
    return (np.concatenate(T), np.concatenate(P), np.concatenate(S), np.concatenate(Q), np.concatenate(QT))


def metrics(t, f, q, tc, dur_h):
    d = dur_h / 24
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f = t[ok], f[ok]
    inn = np.abs(t - tc) <= d / 2
    pre = (t >= tc - d / 2 - 1.0) & (t < tc - d / 2 - 0.1 * d)
    post = (t > tc + d / 2 + 0.1 * d) & (t <= tc + d / 2 + 1.0)
    if inn.sum() < 2 or pre.sum() < 5 or post.sum() < 5:
        return dict(n_in=int(inn.sum()), depth_ppm=np.nan, n_good_in=int(inn.sum()), snr=np.nan, step_sig=np.nan, wiggle=np.nan, gap_near=1)
    base = np.median(np.r_[f[pre], f[post]])
    noise = 1.4826 * np.median(np.abs(np.r_[f[pre], f[post]] - base))
    depth = base - np.median(f[inn])
    step = np.median(f[pre]) - np.median(f[post])
    # wider context: scatter of 'depth-like' dips across +-3 days (variability) relative to noise
    ctx = np.abs(t - tc) <= 3
    nk = max(3, int(d * 48))   # smooth over one event duration; 'valid' so edges are not zero-padded
    sm = np.convolve(f[ctx], np.ones(nk) / nk, mode='valid') if ctx.sum() > nk + 5 else f[ctx]
    # exclude the event itself from the variability estimate
    tm = t[ctx][nk // 2: nk // 2 + sm.size] if ctx.sum() > nk + 5 else t[ctx]
    sm = sm[np.abs(tm - tc) > d] if np.any(np.abs(tm - tc) > d) else sm
    wig = (np.percentile(sm, 95) - np.percentile(sm, 5)) / depth if depth > 0 else np.inf
    # data gap within a duration of the event?
    near = np.sort(t[np.abs(t - tc) <= 2 * d + 0.5])
    gap_near = int(near.size < 2 or np.max(np.diff(near)) > 0.1)
    return dict(n_in=int(inn.sum()), depth_ppm=round(depth * 1e6, 1),
                n_good_in=int(inn.sum()),
                snr=round(depth / (noise / math.sqrt(max(inn.sum(), 1))), 1) if noise > 0 else np.nan,
                step_sig=round(step / (noise / math.sqrt(min(pre.sum(), post.sum()))), 1) if noise > 0 else np.nan,
                wiggle=round(wig, 2), gap_near=gap_near)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv'); ap.add_argument('--top', type=int, default=40)
    ap.add_argument('--outdir', default='vet'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--double', action='store_true')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.csv)))[:a.top]
    out = []
    for r in rows:
        kic = int(r['kic'])
        events = ([(float(r['t1_mjd']), float(r['dur1_h'])), (float(r['t2_mjd']), float(r['dur2_h']))]
                  if a.double else [(float(r['time_mjd']), float(r['dur_h']))])
        try:
            t, pdc, sap, q, qt = load(fetch(kic, a.cache))
        except Exception as e:
            print(f'{kic}: download/read failed: {e}', file=sys.stderr); continue
        fig, axs = plt.subplots(len(events), 2, figsize=(12, 3.2 * len(events)), squeeze=False)
        for j, (tc, dur) in enumerate(events):
            m = metrics(t, pdc, q, tc, dur); ms = metrics(t, sap, q, tc, dur)
            win = np.abs(t - tc) <= dur / 48
            out.append(dict(kic=kic, event=j + 1, time_mjd=tc, dur_h=dur, quarter=int(qt[np.nanargmin(np.abs(t - tc))]),
                            flagged_frac_in=round(float(np.mean(q[win] != 0)), 2) if win.any() else 1.0,
                            **m, sap_depth_ppm=ms['depth_ppm'], qual_flags_near=int(np.any(q[np.abs(t - tc) <= dur / 24] != 0))))
            for k, (w, ax) in enumerate(zip((3.0, 0.5 + 1.5 * dur / 24), axs[j])):
                s = np.abs(t - tc) <= w
                ax.plot(t[s] - tc, sap[s] - np.nanmedian(sap[s]) + np.nanmedian(pdc[s]) - 3 * np.nanstd(pdc[s]), '.', ms=2, color='0.6', label='SAP (offset)')
                bad = s & (q != 0)
                ax.plot(t[s] - tc, pdc[s], '.', ms=3, color='C0', label='PDCSAP')
                ax.plot(t[bad] - tc, pdc[bad], 'x', ms=4, color='C3', label='quality flag')
                ax.axvspan(-dur / 48, dur / 48, color='C1', alpha=0.15)
                ax.set_xlabel(f'days from MJD {tc:.3f}'); ax.set_ylabel('relative flux')
                if k == 0:
                    ax.set_title(f'KIC {kic} event {j+1}: dur {dur} h, depth {m["depth_ppm"]} ppm, SNR {m["snr"]}, step {m["step_sig"]}σ, wiggle {m["wiggle"]}', fontsize=9)
                    ax.legend(fontsize=7, loc='lower left')
        fig.tight_layout(); fig.savefig(os.path.join(a.outdir, f'{kic}.png'), dpi=90); plt.close(fig)
        print(f'{kic}: done', file=sys.stderr)
    for r in out:
        f = lambda k: float(r[k]) if r[k] is not None else float('nan')
        d, sd = f('depth_ppm'), f('sap_depth_ppm')
        r['pass'] = int(f('snr') >= 7 and d > 0 and sd > 0 and 0.5 < sd / d < 2 and r['n_good_in'] >= 3
                        and f('flagged_frac_in') < 0.5 and abs(f('step_sig')) < 4 and f('wiggle') < 1.5 and r['gap_near'] == 0)
    if out:
        with open(os.path.join(a.outdir, 'metrics.csv'), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    return 0


if __name__ == '__main__':
    sys.exit(main())
