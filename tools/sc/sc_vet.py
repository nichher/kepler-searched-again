#!/usr/bin/env python3
"""Vet one short-cadence detection on the 1-minute light curve.

Usage: sc_vet.py FITSDIR KIC P_d EPOCH_BKJD DUR_H [--json]
FITSDIR holds the star's *_slc.fits. The light curve goes through tools/sc/sc_dump.py (same cleaning and
0.5-day trend removal as the search, one block, no span cap), and the checks run on the good bins only:

  snr        depth / error of the in-transit mean (white-noise estimate, so only a guide)
  odd_even   odd and even transit depths differ by this many sigma (EB at twice the period: > 3)
  secondary  depth at phase 0.5 in sigma (deep: EB; shallow: maybe a hot planet's occultation), and the
             strongest dip anywhere else off transit (max_offtransit: a second signal or noise)
  sub_k      true period k x P: one of the k phase classes holds the depth and the others are flat
  halves     depth in the first and second half of the data differ by this many sigma
  shape      depth in the central half of the transit over the depth in the outer half (V-shaped EB: < 0.6)
  top_event  share of the summed signal in the single strongest event (one event carrying it: > 0.3)
  oot_chi2   out-of-transit phase curve against flat (a wave there: pulsation, spots, contact binary)

Flags in the last line; no flag does not make a planet. It makes a signal of interest worth a closer look.
"""
import argparse, json, os, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BKJD2MJD = 2454833.0 - 2400000.5


def load(fitsdir, kic):
    d = tempfile.mkdtemp(prefix=f'scvet{kic}_')
    subprocess.run([sys.executable, os.path.join(HERE, 'sc_dump.py'), fitsdir, d, str(kic), '--max-span-d', '1e9', '--max-gap-d', '1e9'],
                   check=True, stdout=subprocess.DEVNULL)
    b = os.path.join(d, 'b00')
    meta = dict(l.split(None, 1) for l in open(os.path.join(b, 'meta.txt')) if l.strip())
    f = np.fromfile(os.path.join(b, 'flux.f64'), '<f8')
    n = f.size
    bad = np.zeros(n, bool)
    for nm in ('fillidx.f64', 'gapidx.f64'):
        ix = np.fromfile(os.path.join(b, nm), '<f8').astype(int) - 1
        bad[ix[(ix >= 0) & (ix < n)]] = True
    cad = 1 / float(meta['cpd'])
    t = float(meta['t0mjd']) - BKJD2MJD + cad * np.arange(n)
    return t[~bad], f[~bad]


def box(t, f, P, t0, dur, ph0=0.0, sel=None):
    """Depth at phase ph0 (fraction of P) and its error from the scatter of single-event depths (each event against
    its own neighbouring out-of-transit flux), so red noise and season-to-season changes count in the error."""
    x = (t - t0 - ph0 * P) / P
    ep = np.round(x).astype(np.int64)
    ph = (x - ep) * P
    inn = np.abs(ph) < dur / 2
    out = (np.abs(ph) > dur) & (np.abs(ph) < 3 * dur)
    if sel is not None:
        inn &= sel; out &= sel
    if inn.sum() < 3 or out.sum() < 3:
        return np.nan, np.nan
    e0 = ep.min(); nE = ep.max() - e0 + 1
    si = np.bincount(ep[inn] - e0, f[inn], nE); ni = np.bincount(ep[inn] - e0, None, nE)
    so = np.bincount(ep[out] - e0, f[out], nE); no = np.bincount(ep[out] - e0, None, nE)
    ok = (ni >= 2) & (no >= 4)
    if ok.sum() < 3:
        return np.nan, np.nan
    d = so[ok] / no[ok] - si[ok] / ni[ok]
    w = ni[ok]
    dep = np.average(d, weights=w)
    err = np.sqrt(np.average((d - dep) ** 2, weights=w) / max(ok.sum() - 1, 1))
    return dep, err


def vet(t, f, P, t0, dur_h):
    # the search's duration grid is coarse; refine the box width (and so the shape test) on the light curve
    best = None
    for x in (0.4, 0.5, 0.6, 0.75, 0.9, 1.0, 1.2, 1.5):
        d_, e_ = box(t, f, P, t0, x * dur_h / 24)
        if d_ == d_ and e_ > 0 and (best is None or d_ / e_ > best[0]):
            best = (d_ / e_, x * dur_h)
    dur_h = best[1] if best else dur_h
    dur = dur_h / 24
    r = {'dur_fit_h': dur_h}
    dep, err = box(t, f, P, t0, dur)
    r['depth_ppm'] = dep * 1e6; r['snr'] = dep / err
    ep = np.round((t - t0) / P).astype(int)
    do, eo = box(t, f, P, t0, dur, sel=ep % 2 == 1)
    de, ee = box(t, f, P, t0, dur, sel=ep % 2 == 0)
    r['odd_even'] = abs(do - de) / np.hypot(eo, ee)
    ds, es = box(t, f, P, t0, dur, 0.5)
    r['secondary'] = ds / es; r['sec_ppm'] = ds * 1e6
    best = 0.0
    for ph in np.arange(0, 1, max(dur / P / 2, 0.002)):
        if min(ph, 1 - ph) * P < 1.5 * dur or abs(ph - 0.5) * P < 1.5 * dur:
            continue
        d1, e1 = box(t, f, P, t0, dur, ph)
        if d1 == d1:
            best = max(best, d1 / e1)
    r['max_offtransit'] = best
    # true period k x P: depth concentrated in one class of every k-th event
    r['sub_k'] = 0
    for k in range(2, 7):
        ds_k = [box(t, f, P, t0, dur, sel=ep % k == j) for j in range(k)]
        dd = np.array([x[0] for x in ds_k]); ee_k = np.array([x[1] for x in ds_k])
        if np.all(np.isfinite(dd)):
            j = int(np.argmax(dd)); rest = np.delete(dd, j); rerr = np.delete(ee_k, j)
            if dd[j] / ee_k[j] > 7 and np.all(np.abs(rest) < 3 * rerr) and dd[j] > 3 * np.abs(rest).max():
                r['sub_k'] = k; break
    mid = np.median(t)
    d1, e1 = box(t, f, P, t0, dur, sel=t < mid); d2, e2 = box(t, f, P, t0, dur, sel=t >= mid)
    r['halves'] = abs(d1 - d2) / np.hypot(e1, e2)
    dc, _ = box(t, f, P, t0, dur / 2)
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    edge = (np.abs(ph) >= dur / 4) & (np.abs(ph) < dur / 2)
    out = (np.abs(ph) > dur) & (np.abs(ph) < 3 * dur)
    de_ = np.median(f[out]) - f[edge].mean() if edge.sum() > 3 else np.nan
    r['shape'] = de_ / dc if dc > 0 else np.nan
    # single-event dominance
    inn = np.abs(ph) < dur / 2
    s = np.bincount(ep[inn] - ep.min(), weights=np.median(f[out]) - f[inn])
    r['top_event'] = s.max() / s[s > 0].sum() if (s > 0).any() else np.nan
    r['n_events'] = int((np.bincount(ep[inn] - ep.min()) > 0).sum())
    # out-of-transit phase curve: flat for a transit, a wave for a pulsating or spotted star or a contact binary
    nb = int(min(100, max(20, P / (dur / 3))))
    phb = (((t - t0) / P + 0.5) % 1)
    ib = np.minimum((phb * nb).astype(int), nb - 1)
    cen = (np.arange(nb) + 0.5) / nb - 0.5
    keep = np.abs(cen * P) > dur
    cnt = np.bincount(ib, None, nb); mu = np.bincount(ib, f, nb) / np.maximum(cnt, 1)
    sig = 1.4826 * np.median(np.abs(np.diff(f))) / np.sqrt(2)
    m = keep & (cnt > 10)
    if m.sum() > 5:
        z = (mu[m] - np.average(mu[m], weights=cnt[m])) * np.sqrt(cnt[m]) / sig
        r['oot_chi2'] = float(np.mean(z ** 2))
        r['oot_range_ppm'] = float((mu[m].max() - mu[m].min()) * 1e6)
    else:
        r['oot_chi2'] = np.nan; r['oot_range_ppm'] = np.nan
    fl = []
    if r['oot_chi2'] > 5 and r['oot_range_ppm'] > 0.3 * r['depth_ppm']: fl.append('wave_out_of_transit')
    if r['snr'] < 7: fl.append('weak')
    if r['depth_ppm'] > 5e4: fl.append('too_deep')
    if r['odd_even'] > 3: fl.append('odd_even')
    if r['secondary'] < -3 and -r['sec_ppm'] > 0.5 * r['depth_ppm']: fl.append('sinusoid')   # as bright at phase 0.5 as dim at transit
    if r['secondary'] > 3:   # a deep one is an EB; a shallow one can be a hot planet's occultation (Kepler-10 b: ~10 ppm)
        fl.append('secondary' if r['sec_ppm'] > 0.1 * r['depth_ppm'] else 'occultation?')
    if r['max_offtransit'] > 0.7 * r['snr'] and r['snr'] > 0: fl.append('other_dip')
    if r['sub_k']: fl.append(f'period_x{r["sub_k"]}')
    if r['halves'] > 4: fl.append('halves_differ')
    if r['shape'] == r['shape'] and r['shape'] < 0.6: fl.append('v_shape')
    if r['top_event'] > 0.3: fl.append('one_event')
    r['flags'] = fl
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fitsdir'); ap.add_argument('kic', type=int); ap.add_argument('P', type=float)
    ap.add_argument('epoch_bkjd', type=float); ap.add_argument('dur_h', type=float); ap.add_argument('--json', action='store_true')
    a = ap.parse_args()
    t, f = load(a.fitsdir, a.kic)
    r = vet(t, f, a.P, a.epoch_bkjd, a.dur_h)
    r.update(kic=a.kic, period=a.P, epoch_bkjd=a.epoch_bkjd, dur_h=a.dur_h, nbins=int(t.size))
    if a.json:
        print(json.dumps(r))
    else:
        print(' '.join(f'{k} {v:.3g}' if isinstance(v, float) else f'{k} {v}' for k, v in r.items() if k != 'flags'))
        print('flags ' + (','.join(r['flags']) or 'none'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
