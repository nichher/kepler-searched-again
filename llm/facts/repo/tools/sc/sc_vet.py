#!/usr/bin/env python3
"""Vet one short-cadence detection on the 1-minute light curve.

Usage: sc_vet.py FITSDIR KIC P_d EPOCH_BKJD DUR_H [--json]
FITSDIR holds the star's *_slc.fits. The light curve goes through tools/sc/sc_dump.py (same cleaning and
0.5-day trend removal as the search, one block, no span cap), and the checks run on the good bins only:

  snr_search depth / error at the search's own duration and epoch (no refit, so no trials); the weak cut
  snr        the same after refitting width (x0.4-1.5) and epoch (+-half a duration); the error is the
             white-noise error of the inverse-variance mean of the event depths (falls as 1/sqrt(N)), times
             the larger of the red-noise factor beta at this duration and, with >= 6 events, sqrt(reduced chi2)
  odd_even   odd and even transit depths differ by this many sigma (EB at twice the period: > 3)
  secondary  depth at phase 0.5 in sigma, its box and neighbourhood kept a duration away from the primary
             (not measured when the duration is a quarter of the period or more)
  max_offtransit  strongest dip anywhere else off transit, against offtransit_expect = sqrt(2 ln N_phases)
  sub_k      true period k x P: one of the k phase classes holds the depth and the others are flat
  halves     depth in the first and second half of the data differ by this many sigma (halves_frac: by this
             fraction of the depth; half_snr: SNR in each half)
  shape      depth in the central half of the transit over the depth in the outer half (V-shaped: < 0.6)
  top_event  share of the summed signal in the single strongest event (fair share 1/N)
  oot_chi2   out-of-transit phase curve against flat, each bin's error from its scatter between six
             stretches of the data (a wave locked to P: pulsation, spots, a contact binary)
  bic_box_minus_sine  BIC of a box fit to the whole phase curve minus BIC of a two-harmonic sine fit;
             above 0 (warning wave_fits_better): a smooth wave describes the dip at least as well as a transit

Hard flags (HARD below) drop a row from the look-by-eye list; the rest are warnings that ordinary planets
can raise (grazing, hot with an occultation or phase curve, on an active star) and go to the person looking.
No hard flag does not make a planet. It makes a signal of interest worth a closer look.
"""
import argparse, json, os, shutil, subprocess, sys, tempfile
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
    shutil.rmtree(d, ignore_errors=True)
    return t[~bad], f[~bad]


def white_sigma(f):
    """Per-cadence white noise from point-to-point differences (robust to slow trends and to transits)."""
    return 1.4826 * np.median(np.abs(np.diff(f))) / np.sqrt(2)


def red_beta(t, f, dur, sig):
    """Red-noise factor at the transit's time scale (time-averaging test): scatter of the light curve binned to the
    transit duration over what white noise of sig would give. At least 1."""
    if dur <= 0:
        return 1.0
    ib = np.floor((t - t[0]) / dur).astype(np.int64)
    n = np.bincount(ib); s = np.bincount(ib, f)
    full = n >= 0.8 * np.median(n[n > 0])
    if full.sum() < 20:
        return 1.0
    m = s[full] / n[full]
    m = m - np.median(m)
    rms = 1.4826 * np.median(np.abs(m))
    return float(max(1.0, rms / (sig / np.sqrt(n[full].mean()))))


class Noise:
    def __init__(self, t, f):
        self.t, self.f, self.sig = t, f, white_sigma(f)
        self._b = {}

    def beta(self, dur):
        k = round(dur * 1440)
        if k not in self._b:
            self._b[k] = red_beta(self.t, self.f, dur, self.sig)
        return self._b[k]


def box(t, f, P, t0, dur, ph0=0.0, sel=None, noise=None, excl=None, nev=None):
    """Depth at phase ph0 (fraction of P) from single-event depths, each event against its own neighbouring
    out-of-transit flux (|phase| between 1 and 3 durations, never closer than one duration to the primary when
    ph0 != 0, and never past half the period), combined with inverse-variance weights.
    Error: the white-noise error of that weighted mean (cadence noise propagated through every event, so it
    falls as 1/sqrt(N events)), times the larger of the red-noise factor at this duration and, with 6 or more
    events, the square root of the reduced chi-square of the event depths about their mean."""
    x = (t - t0 - ph0 * P) / P
    ep = np.round(x).astype(np.int64)
    ph = (x - ep) * P
    inn = np.abs(ph) < dur / 2
    out = (np.abs(ph) > dur) & (np.abs(ph) < min(3 * dur, 0.5 * P - dur / 2))
    if excl is not None:
        inn &= ~excl; out &= ~excl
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
    sig = noise.sig if noise is not None else white_sigma(f)
    var = sig ** 2 * (1 / ni[ok] + 1 / no[ok])
    w = 1 / var
    dep = float(np.sum(w * d) / np.sum(w))
    err = float(np.sqrt(1 / np.sum(w)))
    infl = noise.beta(dur) if noise is not None else 1.0
    if ok.sum() >= 6:
        chi2r = float(np.sum(w * (d - dep) ** 2) / (ok.sum() - 1))
        infl = max(infl, np.sqrt(chi2r))
    if nev is not None:
        nev.append(int(ok.sum()))
    return dep, err * max(1.0, infl)


# Hard flags remove a row from the look-by-eye list: the signal is not a transit-like dip on the target at
# this period, or too weak to say. Every other flag is a WARNING for the person looking: ordinary planets
# (grazing ones, hot ones with a phase curve or an occultation, ones on active stars) can raise them.
HARD = {'weak', 'too_deep', 'odd_even', 'secondary', 'one_event', 'too_few_events', 'half_only', 'fetch_failed', 'vet_failed'}


def vet(t, f, P, t0, dur_h):
    nz = Noise(t, f)
    r = {}
    # SNR at the search's own duration and epoch: the number the weak cut uses (no refit, so no trials)
    d0, e0_ = box(t, f, P, t0, dur_h / 24, noise=nz)
    r['snr_search'] = d0 / e0_ if e0_ and e0_ > 0 else np.nan
    # the search's grids are coarse; refit width and epoch on the light curve for the shape tests
    best = None
    for x in (0.4, 0.5, 0.6, 0.75, 0.9, 1.0, 1.2, 1.5):
        for sh in np.arange(-0.5, 0.51, 0.125):
            tt = t0 + sh * dur_h / 24
            d_, e_ = box(t, f, P, tt, x * dur_h / 24, noise=nz)
            if d_ == d_ and e_ > 0 and (best is None or d_ / e_ > best[0]):
                best = (d_ / e_, x * dur_h, tt)
    if best:
        dur_h, t0 = best[1], best[2]
    dur = dur_h / 24
    r['dur_fit_h'] = dur_h; r['epoch_fit_bkjd'] = t0; r['duty'] = dur / P
    nev = []
    dep, err = box(t, f, P, t0, dur, noise=nz, nev=nev)
    r['depth_ppm'] = dep * 1e6; r['depth_err_ppm'] = err * 1e6; r['snr'] = dep / err
    r['beta'] = nz.beta(dur); r['n_events'] = nev[0] if nev else 0
    ep = np.round((t - t0) / P).astype(np.int64)
    phs = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    prim = np.abs(phs) < dur          # primary transit and a half-duration pad, kept out of every off-transit box
    do, eo = box(t, f, P, t0, dur, sel=ep % 2 == 1, noise=nz)
    de, ee = box(t, f, P, t0, dur, sel=ep % 2 == 0, noise=nz)
    r['odd_even'] = abs(do - de) / np.hypot(eo, ee)
    # secondary at phase 0.5 needs room: its box and neighbourhood must stay a duration away from the primary
    if dur / P < 0.25:
        ds, es = box(t, f, P, t0, dur, 0.5, noise=nz, excl=prim)
    else:
        ds, es = np.nan, np.nan
    r['secondary'] = ds / es; r['sec_ppm'] = ds * 1e6
    best, nph = 0.0, 0
    for ph in np.arange(0, 1, max(dur / P / 2, 0.002)):
        if min(ph, 1 - ph) * P < 1.5 * dur or abs(ph - 0.5) * P < 1.5 * dur:
            continue
        d1, e1 = box(t, f, P, t0, dur, ph, noise=nz, excl=prim)
        if d1 == d1:
            nph += 1
            best = max(best, d1 / e1)
    r['max_offtransit'] = best if nph else np.nan
    # independent trial phases ~ half the scanned steps; the expected best of N noise boxes ~ sqrt(2 ln N)
    r['offtransit_expect'] = float(np.sqrt(2 * np.log(max(nph / 2, 2)))) if nph else np.nan
    r['sub_k'] = 0
    for k in range(2, 7):
        ds_k = [box(t, f, P, t0, dur, sel=ep % k == j, noise=nz) for j in range(k)]
        dd = np.array([x[0] for x in ds_k]); ee_k = np.array([x[1] for x in ds_k])
        if np.all(np.isfinite(dd)):
            j = int(np.argmax(dd)); rest = np.delete(dd, j); rerr = np.delete(ee_k, j)
            if dd[j] / ee_k[j] > 7 and np.all(np.abs(rest) < 3 * rerr) and dd[j] > 3 * np.abs(rest).max():
                r['sub_k'] = k; break
    mid = np.median(t)
    d1, e1 = box(t, f, P, t0, dur, sel=t < mid, noise=nz); d2, e2 = box(t, f, P, t0, dur, sel=t >= mid, noise=nz)
    r['halves'] = abs(d1 - d2) / np.hypot(e1, e2)
    r['halves_frac'] = abs(d1 - d2) / max(abs(dep), 1e-12)
    r['half_snr'] = f'{d1 / e1:.1f}/{d2 / e2:.1f}' if e1 == e1 and e2 == e2 else ''
    dc, _ = box(t, f, P, t0, dur / 2, noise=nz)
    edge = (np.abs(phs) >= dur / 4) & (np.abs(phs) < dur / 2)
    out = (np.abs(phs) > dur) & (np.abs(phs) < min(3 * dur, 0.5 * P - dur / 2))
    de_ = np.median(f[out]) - f[edge].mean() if edge.sum() > 3 and out.sum() > 3 else np.nan
    r['shape'] = de_ / dc if dc > 0 else np.nan
    inn = np.abs(phs) < dur / 2
    base = np.median(f[out]) if out.sum() > 3 else np.median(f)
    s = np.bincount(ep[inn] - ep.min(), weights=base - f[inn])
    r['top_event'] = s.max() / s[s > 0].sum() if (s > 0).any() else np.nan
    # out-of-transit phase curve: flat for a transit; a wave locked to P for a pulsating or spotted star or a
    # contact binary. The error of each phase bin comes from the data: the scatter of that bin's mean between six
    # stretches of the light curve. Noise and variability not locked to P scatter between stretches and so
    # raise the error; a wave locked to P repeats in every stretch and stands out against it.
    nb = int(min(60, max(20, P / (dur / 2))))
    phb = (((t - t0) / P + 0.5) % 1)
    ib = np.minimum((phb * nb).astype(int), nb - 1)
    cen = (np.arange(nb) + 0.5) / nb - 0.5
    keep = np.abs(cen * P) > dur
    chunk = np.minimum((np.arange(t.size) * 6) // t.size, 5)
    mus = []
    for c in range(6):
        sc = chunk == c
        cnt = np.bincount(ib[sc], None, nb)
        mu = np.bincount(ib[sc], f[sc], nb) / np.maximum(cnt, 1)
        mu[cnt < 5] = np.nan
        mus.append(mu)
    mus = np.array(mus)
    good = keep & (np.isfinite(mus).sum(0) >= 4)
    if good.sum() > 5:
        mu = np.nanmean(mus[:, good], 0)
        er = np.nanstd(mus[:, good], 0, ddof=1) / np.sqrt(np.isfinite(mus[:, good]).sum(0))
        er = np.maximum(er, 1e-12)
        z = (mu - np.average(mu, weights=1 / er ** 2)) / er
        r['oot_chi2'] = float(np.mean(z ** 2))
        r['oot_range_ppm'] = float((mu.max() - mu.min()) * 1e6)
    else:
        r['oot_chi2'] = np.nan; r['oot_range_ppm'] = np.nan
    # box or wave: fit the whole phase-binned curve with a box (2 parameters) and with two sine harmonics
    # (5 parameters); BIC_sine < BIC_box means a smooth wave describes the dip at least as well as a transit
    nb2 = 50
    ib2 = np.minimum(((((t - t0) / P + 0.5) % 1) * nb2).astype(int), nb2 - 1)
    c2 = np.bincount(ib2, None, nb2); m2 = c2 > 10
    if m2.sum() > 15:
        y = np.bincount(ib2, f, nb2)[m2] / c2[m2]
        e = nz.sig * nz.beta(P / nb2) / np.sqrt(c2[m2])
        ph2 = ((np.arange(nb2) + 0.5) / nb2 - 0.5)[m2]
        def chi(A):
            Aw = A / e[:, None]; cf, *_ = np.linalg.lstsq(Aw, y / e, rcond=None)
            return float(np.sum(((y - A @ cf) / e) ** 2))
        one = np.ones_like(ph2)
        cb = chi(np.c_[one, (np.abs(ph2 * P) < dur / 2).astype(float)])
        w = 2 * np.pi * ph2
        cs = chi(np.c_[one, np.cos(w), np.sin(w), np.cos(2 * w), np.sin(2 * w)])
        n2 = m2.sum()
        r['bic_box_minus_sine'] = (cb + 2 * np.log(n2)) - (cs + 5 * np.log(n2))
    else:
        r['bic_box_minus_sine'] = np.nan
    fl = []
    if r['snr_search'] < 7 or r['snr'] < 7: fl.append('weak')
    if r['n_events'] < 3: fl.append('too_few_events')
    if r['depth_ppm'] > 5e4: fl.append('too_deep')
    if r['odd_even'] > 3: fl.append('odd_even')
    if r['secondary'] > 3:
        # a hot planet's occultation is a few percent of its transit at most (KOI-13 b ~4%); a third or more is an EB
        fl.append('secondary' if r['sec_ppm'] > 0.3 * r['depth_ppm'] and r['secondary'] > 5 else 'occultation?')
    if r['secondary'] < -3 and -r['sec_ppm'] > 0.5 * r['depth_ppm']: fl.append('sinusoid')
    if dur / P >= 0.25: fl.append('no_room_for_secondary_test')
    if r['max_offtransit'] == r['max_offtransit'] and r['max_offtransit'] > max(0.7 * r['snr'], r['offtransit_expect'] + 2):
        fl.append('other_dip')
    if r['sub_k']: fl.append(f'period_x{r["sub_k"]}')
    if r['halves'] > 4 and r['halves_frac'] > 0.5:
        # all of it in one half: a hard flag; a changed depth with both halves clearly there: a warning
        fl.append('half_only' if (abs(d1 / e1) < 2 or abs(d2 / e2) < 2) else 'halves_differ')
    if r['shape'] == r['shape'] and r['shape'] < 0.6: fl.append('v_shape')
    # one event carries more than twice its fair share (1/N) and over 30 percent of the summed signal
    if r['top_event'] > max(0.3, 2 / max(r['n_events'], 1)): fl.append('one_event')
    # chi2 above 3: a wave that repeats in the six stretches at well over their scatter
    if r['bic_box_minus_sine'] > 0: fl.append('wave_fits_better')
    if r['oot_chi2'] > 3 and r['oot_range_ppm'] > 0.3 * r['depth_ppm']: fl.append('wave_out_of_transit')
    r['flags'] = [x for x in fl if x in HARD]
    r['warnings'] = [x for x in fl if x not in HARD]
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
        print(' '.join(f'{k} {v:.3g}' if isinstance(v, float) else f'{k} {v}' for k, v in r.items() if k not in ('flags', 'warnings')))
        print('flags ' + (','.join(r['flags']) or 'none') + ' | warnings ' + (','.join(r['warnings']) or 'none'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
