#!/usr/bin/env python3
# FROZEN COPY of vet_periodic.py v2.2 (commit 9380c69) for side-by-side re-vets (scripts/analysis/vet_v22_side.sh). Do not edit.
"""Vet periodic detections (pilot_report.py candidates.csv) on the Kepler light curves: a small
Robovetter-like set of tests, one plot and one metrics row per candidate.

Usage: vet_periodic.py CANDIDATES.csv --outdir DIR [--cache lc_cache] [--top N] [--min-events 3]
Input columns: kic, period_d, epoch_mjd, duration_h (others are carried through).

Per candidate (PDCSAP, quality == 0, each quarter detrended by a running median that skips the
transits; window max(1 d, 4 x duration)):
  depth_ppm, snr        box depth in the transit window; error from the scatter of out-of-transit
                        means over windows of the transit's length (white + red noise)
  odd_even_sig          |depth(odd) - depth(even)| / error (same floor): an EB at twice the period
  sec_depth_ppm, sec_sig, sec_phase   deepest box dip at phases 0.1-0.9 (secondary eclipse)
  n_tr, chi2_p          transits with >= 50 % coverage; consistency of their depths (chi2 p-value; per-transit error floor 15 % of the depth)
  max_frac              largest single transit's share of the total depth SNR^2 (1 event driving it),
                        over the transits kept after the 4.5-sigma clip
  sap_ratio             SAP depth / PDC depth (PDC artefacts give ~0 or >> 1)
  wing_frac, wing_sig   dip at 0.75-2.5 durations from the centre / in-transit dip, with +-3 durations
                        masked from the trend: a transit returns to the baseline after egress,
                        modulation and wide eclipses do not
  shape                 depth in the outer half of the window / depth in the central half
                        (box ~1, U-shaped transit ~0.6-0.9, V-shaped grazing EB lower)
  cen_sig, cen_dx_mpix, cen_dy_mpix   flux-weighted centroid shift in transit vs out (MOM_CENTR1/2,
                        each quarter detrended like the flux); a significant shift means the dip
                        is probably on another star
  null_chi2red, chi2_p_cal, chi2_p_clip, n_clip   the same per-transit depth test at 4 empty phases
                        (each detrended with its own window masked, like the transit): the median
                        reduced chi2 there calibrates the per-transit errors, which the out-of-transit
                        scatter underestimates (~1.3x in chi2 on confirmed planets). chi2_p_cal uses
                        the calibrated errors; chi2_p_clip also drops transits more than 4.5 sigma off,
                        at most max(1, 2 %) of them
  n_other, n_masked_other   --known CSV (kic, period_d, epoch_mjd, duration_h): other known transits on
                        the same star (another planet, an EB) are cut out before anything is measured
                        (+-1 duration around each; entries at the candidate's period or 2x, 1/2x skipped)
  crowdsap              median CROWDSAP of the quarters (target's share of the aperture flux)
Verdict `pass` = snr >= 7, n_tr >= min_events, odd_even_sig < 3, not (sec_sig / sqrt(max(1, null_chi2red))
>= 5 and sec_depth > 0.03 depth), chi2_p_clip > 1e-3, max_frac < 0.5, 0.5 < sap_ratio < 2, not (cen_sig >= 3
and cen_offset_pix > 3), 0 < depth < 50,000 ppm. Each failed test is named in `fails`; `warn` =
centroid-check when cen_sig >= 3 and 1 < cen_offset_pix <= 3 (look at a difference image); wide-dip when
|wing_frac| > 0.3 and |wing_sig| > 3; annual-period for 330-400 d (Kepler's orbit, ~372 d, brings systematics).
Tuned on s20k (Dec 15 2026): 185 of 195 confirmed DR25 planets pass (v1: 98), 197 of 245 DR25 false
positives fail, with --known = all DR25 KOIs. v2.1 (15 % floor, max_frac after the clip) on held-out
main01+main02 (207 confirmed, 312 false positives, no star shared with s20k): 193 confirmed pass (93.2 %;
v2 189), 53 false positives pass (17.0 %; v2 50). A pass is a candidate for a human look, not a planet.
v2.2 adds half_z (|depth first half - second half| / error), season_p and season_minfrac (chi2 p of the
four season depths; smallest season depth / overall), ph05_snr and ph05_frac (box of the same duration at
phase 0.5; its depth / the transit depth), and fails antiphase / half-period (|ph05_frac| > 0.4 and
|ph05_snr| > 4), half-mission (half_z > 4), seasonal (season_p < 1e-3 and season_minfrac < 0.3).
On v2.1 passes: held-out main01+02 confirmed 192 of 193 kept, false positives 42 of 53 kept; s20k
confirmed 189 of 190 kept, false positives 40 of 50 kept; the 94 passes of the 9,106-row re-vet: 46 kept.
"""
import argparse, csv, math, os, sys
import numpy as np
from astropy.io import fits
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vet_events import fetch, BKJD_TO_MJD, CAD  # noqa: E402
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402


def load_lc(files):
    cols = {k: [] for k in ('t', 'pdc', 'sap', 'q', 'qt', 'cx', 'cy', 'crowd')}
    for f in files:
        with fits.open(f) as h:
            d = h[1].data; qn = h[0].header.get('QUARTER', -1)
            cols['crowd'].append(np.full(len(d), float(h[1].header.get('CROWDSAP', np.nan) or np.nan)))
            t = np.asarray(d['TIME'], float) + BKJD_TO_MJD
            for k, c in (('pdc', 'PDCSAP_FLUX'), ('sap', 'SAP_FLUX')):
                x = np.asarray(d[c], float); m = np.nanmedian(x); cols[k].append(x / m if m else x)
            for k, c in (('cx', 'MOM_CENTR1'), ('cy', 'MOM_CENTR2')):
                cols[k].append(np.asarray(d[c], float) if c in d.columns.names else np.full(t.size, np.nan))
            cols['t'].append(t); cols['q'].append(np.asarray(d['SAP_QUALITY'], int)); cols['qt'].append(np.full(t.size, qn))
    return {k: np.concatenate(v) for k, v in cols.items()}


def detrend(t, x, qt, intr, win_d):
    """x / running median (or x - running median for centroids: caller decides), per quarter,
    with in-transit cadences excluded from the median."""
    import pandas as pd
    trend = np.full(x.size, np.nan)
    w = max(5, int(round(win_d / CAD)) | 1)
    for qn in np.unique(qt):
        s = qt == qn
        y = x[s].copy(); y[intr[s]] = np.nan
        trend[s] = pd.Series(y).rolling(w, center=True, min_periods=max(3, w // 4)).median().to_numpy()
    return trend


def box(res, m):
    v = res[m]; v = v[np.isfinite(v)]
    return (-np.mean(v), v.size) if v.size else (np.nan, 0)


def noise_per_window(res, oot, n):
    """error of the mean of n consecutive cadences: max(white/sqrt(n), scatter of n-cadence means)"""
    v = res[oot & np.isfinite(res)]
    if v.size < 10 * max(n, 1):
        return np.nan
    white = 1.4826 * np.median(np.abs(v - np.median(v))) / math.sqrt(max(n, 1))
    k = v.size // max(n, 1)
    means = v[:k * n].reshape(k, n).mean(1) if n > 1 else v
    red = 1.4826 * np.median(np.abs(means - np.median(means)))
    return max(white, red)


NULL_PHASES = (0.2, 0.35, 0.65, 0.8)


def other_mask(t, P, others):
    """Cadences within +-1 duration of another known transit on the star (other planets, an EB).
    Entries at the candidate's own period, or 2x / 1/2x / 3x / 1/3x of it, are the same signal: skipped."""
    m = np.zeros(t.size, bool); used = 0
    for (Po, epo, duro) in others:
        r = Po / P
        if any(abs(r / k - 1) < 0.005 for k in (1, 2, 0.5, 3, 1 / 3)):
            continue
        used += 1
        m |= np.abs((t - epo + 0.5 * Po) % Po - 0.5 * Po) < 1.0 * duro
    return m, used


def event_depths(res, ph, epn, dur, nin, sig1):
    intr = np.abs(ph) < 0.5 * dur
    tr = []
    for n in np.unique(epn[intr]):
        m = intr & (epn == n)
        if m.sum() >= 0.5 * nin:
            d, k = box(res, m)
            if k < 0.5 * nin:              # window present but its cadences are NaN after detrending
                continue
            tr.append((n, d, sig1 * math.sqrt(nin / k)))
    return tr


def chi2_wm(d, w):
    dm = np.sum(w * d) / np.sum(w)
    return float(np.sum(w * (d - dm) ** 2)), len(d) - 1


def vet(c, files, others=(), _lc=None, _sub=False):
    P = float(c['period_d']); ep = float(c['epoch_mjd']); dur = float(c['duration_h']) / 24
    raw = _lc if _lc is not None else load_lc(files)
    lc = dict(raw)
    t, q, qt = lc['t'], lc['q'], lc['qt']
    good = (q == 0) & np.isfinite(t) & np.isfinite(lc['pdc'])
    om, n_other = other_mask(t, P, others)
    n_masked = int((good & om).sum())
    good &= ~om
    for k in lc:
        lc[k] = lc[k][good]
    t, qt = lc['t'], lc['qt']
    ph = (t - ep + 0.5 * P) % P - 0.5 * P              # days from the nearest transit centre
    epn = np.round((t - ep) / P).astype(int)           # transit number
    intr = np.abs(ph) < 0.5 * dur
    mask = np.abs(ph) < 1.0 * dur                       # excluded from the trend
    win = max(1.0, 4 * dur)
    res = lc['pdc'] / detrend(t, lc['pdc'], qt, mask, win) - 1
    sres = lc['sap'] / detrend(t, lc['sap'], qt, mask, win) - 1
    oot = ~mask & np.isfinite(res)
    nin = max(1, int(round(dur / CAD)))
    sig1 = noise_per_window(res, oot, nin)              # error of one transit's mean depth
    out = dict(kic=c['kic'], period_d=P, epoch_mjd=ep, duration_h=round(dur * 24, 2),
               n_other=n_other, n_masked_other=n_masked)
    cr = lc.get('crowd')
    out['crowdsap'] = round(float(np.nanmedian(cr)), 3) if cr is not None and np.isfinite(cr).any() else np.nan
    # per-transit depths
    tr = event_depths(res, ph, epn, dur, nin, sig1) if np.isfinite(sig1) else []
    out['n_tr'] = len(tr)
    if not tr or not np.isfinite(sig1):
        out.update(fails='no-data', **{'pass': 0}); return out, None
    d = np.array([x[1] for x in tr]); e = np.array([x[2] for x in tr]); w = 1 / e ** 2
    depth = np.sum(w * d) / np.sum(w); derr = 1 / math.sqrt(np.sum(w))
    out['depth_ppm'] = round(depth * 1e6, 1); out['snr'] = round(depth / derr, 2)
    # consistency tests use an error floor of 15 % of the depth per transit: at high SNR the
    # detrending and spot crossings, not photon noise, set the transit-to-transit scatter
    floor = 0.15 * abs(depth)
    e = np.hypot(e, floor); w = 1 / e ** 2
    tr = [(n, dd, ee) for (n, dd, _), ee in zip(tr, e)]
    chi2 = float(np.sum(w * (d - depth) ** 2)); dof = len(tr) - 1
    out['chi2_p'] = float(stats.chi2.sf(chi2, dof)) if dof > 0 else 1.0
    # one bad transit (partial coverage, a flare, a detrending edge) is tolerated: p after dropping the worst
    if dof > 1:
        worst = int(np.argmax(w * (d - depth) ** 2)); k2 = np.ones(len(d), bool); k2[worst] = False
        dm = np.sum(w[k2] * d[k2]) / np.sum(w[k2])
        out['chi2_p_drop1'] = float(stats.chi2.sf(float(np.sum(w[k2] * (d[k2] - dm) ** 2)), dof - 1))
    else:
        out['chi2_p_drop1'] = out['chi2_p']
    # calibrate the per-transit errors on empty phases, each detrended with its own window masked
    # (the transit's trend is interpolated across a masked window, out-of-transit cadences are not,
    # so the out-of-transit scatter underestimates a masked window's error)
    reds = []
    for f in NULL_PHASES:
        if min(f, 1 - f) * P < 2 * dur:
            continue
        epk = ep + f * P
        phk = (t - epk + 0.5 * P) % P - 0.5 * P
        mk = mask | (np.abs(phk) < 1.0 * dur)
        resk = lc['pdc'] / detrend(t, lc['pdc'], qt, mk, win) - 1
        trk = event_depths(resk, phk, np.round((t - epk) / P).astype(int), dur, nin, sig1)
        if len(trk) >= 3:
            ek = np.hypot(np.array([x[2] for x in trk]), floor)
            c2, dk = chi2_wm(np.array([x[1] for x in trk]), 1 / ek ** 2)
            reds.append(c2 / dk)
    s2 = float(np.median(reds)) if reds else np.nan
    out['null_chi2red'] = round(s2, 3) if reds else np.nan
    scale = max(1.0, s2) if reds else 1.0
    out['chi2_p_cal'] = float(stats.chi2.sf(chi2 / scale, dof)) if dof > 0 else 1.0
    keep = np.ones(len(d), bool); nmax = max(1, int(math.ceil(0.02 * len(d))))
    while keep.sum() > 2 and (~keep).sum() < nmax:
        dm = np.sum(w[keep] * d[keep]) / np.sum(w[keep])
        z2 = np.where(keep, w * (d - dm) ** 2 / scale, -1)
        if z2.max() <= 4.5 ** 2:
            break
        keep[int(np.argmax(z2))] = False
    out['n_clip'] = int((~keep).sum())
    c2, dk = chi2_wm(d[keep], w[keep])
    out['chi2_p_clip'] = float(stats.chi2.sf(c2 / scale, dk)) if dk > 0 else 1.0
    s2 = (w * d * np.abs(d))[keep]; out['max_frac'] = round(float(np.max(s2) / np.sum(s2)) if np.sum(s2) > 0 else 1.0, 3)
    # odd / even
    odd = np.array([x[0] % 2 == 1 for x in tr])
    def wm(sel):
        if not sel.any(): return np.nan, np.nan
        ww = w[sel]; return np.sum(ww * d[sel]) / np.sum(ww), 1 / math.sqrt(np.sum(ww))
    (do, eo), (de, ee) = wm(odd), wm(~odd)
    # errors scaled by the empty-phase calibration, like the depth-consistency test
    out['odd_even_sig'] = round(abs(do - de) / math.hypot(eo, ee) / math.sqrt(scale), 2) if np.isfinite(do + de) else np.nan
    # secondary eclipse: deepest box dip at phases 0.1-0.9
    phase = ((t - ep) / P) % 1.0
    best = (0.0, np.nan, np.nan)
    for p0 in np.arange(0.1, 0.9, max(dur / P / 2, 0.002)):
        m = np.abs(((phase - p0 + 0.5) % 1) - 0.5) < 0.5 * dur / P
        dd, k = box(res, m)
        if k >= nin:
            es = sig1 * math.sqrt(nin / k) if k else np.nan
            if np.isfinite(dd) and dd / es > best[0]:
                best = (dd / es, dd, p0)
    out['sec_sig'] = round(best[0], 2); out['sec_depth_ppm'] = round(best[1] * 1e6, 1) if np.isfinite(best[1]) else np.nan
    out['sec_phase'] = round(best[2], 3) if np.isfinite(best[2]) else np.nan
    # SAP / PDC
    sd, _ = box(sres, intr); out['sap_ratio'] = round(sd / depth, 2) if depth > 0 else np.nan
    # wings: a transit returns to the baseline right after egress; starspot or ellipsoidal modulation
    # and wide eclipses leave the flux low over several durations. Detrend with +-3 durations masked
    # and compare the dip at 0.75-2.5 durations from the centre with the in-transit dip.
    mask3 = np.abs(ph) < 3.0 * dur
    res3 = lc['pdc'] / detrend(t, lc['pdc'], qt, mask3, max(1.5, 8 * dur)) - 1
    din, _ = box(res3, intr)
    wm3 = (np.abs(ph) >= 0.75 * dur) & (np.abs(ph) < 2.5 * dur)
    dw, kw = box(res3, wm3)
    ew = sig1 * math.sqrt(nin / max(kw, 1)) * math.sqrt(scale)
    out['wing_frac'] = round(dw / din, 3) if din and np.isfinite(din) and din > 0 else np.nan
    out['wing_sig'] = round(dw / ew, 2) if np.isfinite(dw) and ew > 0 else np.nan
    # shape: outer half vs central half of the window
    dc, _ = box(res, np.abs(ph) < 0.25 * dur); do2, _ = box(res, intr & (np.abs(ph) >= 0.25 * dur))
    out['shape'] = round(do2 / dc, 2) if dc and np.isfinite(dc) and dc > 0 else np.nan
    # centroid shift (milli-pixels), in transit vs out, per-quarter detrended
    sigs = []
    for key, name in (('cx', 'cen_dx_mpix'), ('cy', 'cen_dy_mpix')):
        x = lc[key]
        if np.isfinite(x).sum() < 100:
            out[name] = np.nan; continue
        r = x - detrend(t, x, qt, mask, win)
        dshift, k = box(-r, intr)          # box() returns minus the mean
        en = noise_per_window(r, oot & np.isfinite(r), nin)
        # en is the error of one transit-length mean; k in-transit cadences over all transits make
        # k / nin such means. (Dividing again by sqrt(n_tr) counted the transits twice.)
        ecen = en * math.sqrt(nin / max(k, 1)) if np.isfinite(en) else np.nan
        out[name] = round(dshift * 1e3, 3)
        if np.isfinite(ecen) and ecen > 0:
            sigs.append(dshift / ecen)
    out['cen_sig'] = round(float(math.hypot(*sigs)) if len(sigs) == 2 else (abs(sigs[0]) if sigs else np.nan), 2)
    # implied offset of the dimming source from the target, in pixels (shift / fractional depth);
    # 1 Kepler pixel = 3.98 arcsec. Only an offset that is both significant and large means another star.
    if depth > 0 and np.isfinite(out.get('cen_dx_mpix', np.nan)) and np.isfinite(out.get('cen_dy_mpix', np.nan)):
        out['cen_offset_pix'] = round(math.hypot(out['cen_dx_mpix'], out['cen_dy_mpix']) * 1e-3 / depth, 3)
    else:
        out['cen_offset_pix'] = np.nan
    # v2.2 consistency (stellar or neighbour variability passes the box tests): depth in the two halves of
    # the mission, in the four seasons (each season puts the star on another CCD, with another aperture),
    # and a box of the same duration at phase 0.5 (a sinusoid shows as a brightening there, a signal at
    # half the period as an equal dip). Per-transit errors scaled by sqrt(null_chi2red) as in the verdict.
    if not _sub and len(tr) >= 2:
        n_ = np.array([x[0] for x in tr]); d_ = np.array([x[1] for x in tr]); e_ = np.array([x[2] for x in tr])
        s2 = out.get('null_chi2red', np.nan); e_ = e_ * math.sqrt(max(1.0, s2) if np.isfinite(s2) else 1.0)
        tc = ep + n_ * P
        qtr = qt[np.searchsorted(t, tc).clip(0, len(t) - 1)]

        def wm(sel):
            if not sel.any():
                return np.nan, np.nan
            w = 1 / e_[sel] ** 2
            return np.sum(w * d_[sel]) / np.sum(w), 1 / math.sqrt(np.sum(w))
        h = np.median(tc); d1, e1 = wm(tc < h); d2, e2 = wm(tc >= h); dall, _ = wm(np.ones(len(d_), bool))
        out['half_z'] = round(abs(d1 - d2) / math.hypot(e1, e2), 2) if np.isfinite(d1 + d2) else np.nan
        chi, k, sd = 0.0, 0, []
        for sn in range(4):
            ds, es = wm(qtr % 4 == sn)
            if np.isfinite(ds):
                chi += ((ds - dall) / es) ** 2; k += 1; sd.append(ds)
        out['season_p'] = float('%.3g' % stats.chi2.sf(chi, k - 1)) if k >= 2 else np.nan
        out['season_minfrac'] = round(min(sd) / dall, 3) if k >= 2 and dall > 0 else np.nan
        c2 = dict(c); c2['epoch_mjd'] = ep + P / 2
        o2, _ = vet(c2, files, others, _lc=raw, _sub=True)
        out['ph05_snr'] = o2.get('snr', np.nan)
        dd = out.get('depth_ppm', np.nan)
        out['ph05_frac'] = round(o2.get('depth_ppm', np.nan) / dd, 3) if dd and dd > 0 else np.nan
    return out, dict(ph=ph, res=res, phase=phase, tr=tr, depth=depth, dur=dur, P=P, sec=best, odd=odd)


def verdict(o, min_events, min_snr=7.0):
    if o.get('fails') == 'no-data':
        return
    f, warn = [], []
    g = lambda k: o.get(k, np.nan)
    s2 = g('null_chi2red'); scale = max(1.0, s2) if np.isfinite(s2) else 1.0
    if not g('snr') >= min_snr: f.append('snr')
    if o['n_tr'] < min_events: f.append('few-transits')
    if g('odd_even_sig') >= 3: f.append('odd-even')
    # secondary significance on the same calibrated errors; hot-Jupiter occultations are ~1 % of the
    # transit depth, eclipsing-binary secondaries usually far more
    if g('sec_sig') / math.sqrt(scale) >= 5 and g('sec_depth_ppm') > 0.03 * g('depth_ppm'): f.append('secondary')
    if not g('chi2_p_clip') > 1e-3: f.append('inconsistent-depths')
    if not g('max_frac') < 0.5: f.append('one-event')
    if not 0.5 < g('sap_ratio') < 2: f.append('sap-pdc')
    # The flux-weighted centroid gives the source's offset from the out-of-transit photocentre, not
    # from the target; 1-3 px shifts are common on confirmed planets (19 of 195 on s20k), so only a
    # shift past 3 px (12") fails and a smaller significant one asks for a difference image.
    if g('cen_sig') >= 3 and g('cen_offset_pix') > 3.0: f.append('centroid-offset')
    elif g('cen_sig') >= 3 and g('cen_offset_pix') > 1.0: warn.append('centroid-check')
    if not 0 < g('depth_ppm') < 50000: f.append('depth')
    # dip not confined to the transit window (modulation, wide eclipse): see wing_frac in vet()
    # warning only: as a failure it cost 4 of 207 held-out confirmed planets (main01+02) for 1 false positive
    if abs(g('wing_frac')) > 0.3 and abs(g('wing_sig')) > 3: warn.append('wide-dip')
    # 330-400 d: Kepler's orbit puts the star on the same CCD module every ~372 d
    if 330 < g('period_d') < 400: warn.append('annual-period')
    # v2.2: set on held-out main01+02 (1 of 193 v2.1-passing confirmed planets lost, 11 of 53 false
    # positives removed) and checked on s20k (1 of 190 lost, 10 of 50 removed)
    if abs(g('ph05_frac')) > 0.4 and abs(g('ph05_snr')) > 4:
        f.append('antiphase' if g('ph05_frac') < 0 else 'half-period')
    if g('half_z') > 4: f.append('half-mission')
    if g('season_p') < 1e-3 and g('season_minfrac') < 0.3: f.append('seasonal')
    o['fails'] = ' '.join(f); o['warn'] = ' '.join(warn); o['pass'] = int(not f)


def plot(path, o, p):
    fig, ax = plt.subplots(1, 3, figsize=(15, 3.6))
    ph = p['ph'] * 24; s = np.abs(ph) < 3 * p['dur'] * 24
    ax[0].plot(ph[s], p['res'][s] * 1e6, '.', ms=1.5, color='0.6')
    edges = np.linspace(-3 * p['dur'] * 24, 3 * p['dur'] * 24, 61)
    idx = np.digitize(ph[s], edges); rr = p['res'][s]
    bm = [np.nanmedian(rr[idx == i]) * 1e6 if (idx == i).sum() > 3 else np.nan for i in range(1, len(edges))]
    ax[0].plot(0.5 * (edges[1:] + edges[:-1]), bm, 'o-', ms=3, color='C0')
    ax[0].axvspan(-12 * p['dur'], 12 * p['dur'], color='C1', alpha=0.15)
    ax[0].set_title(f"KIC {o['kic']} P={o['period_d']:.5f} d, depth {o.get('depth_ppm')} ppm, SNR {o.get('snr')}", fontsize=9)
    ax[0].set_xlabel('hours from transit'); ax[0].set_ylabel('ppm')
    n = [x[0] for x in p['tr']]; d = [x[1] * 1e6 for x in p['tr']]; e = [x[2] * 1e6 for x in p['tr']]
    ax[1].errorbar(n, d, e, fmt='o', ms=3); ax[1].axhline(p['depth'] * 1e6, color='C1')
    ax[1].set_title(f"per transit: chi2 p {o.get('chi2_p', float('nan')):.2g}, odd/even {o.get('odd_even_sig')} sig, max share {o.get('max_frac')}", fontsize=9)
    ax[1].set_xlabel('transit number')
    ph1 = p['phase']; bins = np.linspace(0, 1, 201); idx = np.digitize(ph1, bins)
    bm = [np.nanmedian(p['res'][idx == i]) * 1e6 if (idx == i).sum() > 3 else np.nan for i in range(1, len(bins))]
    ax[2].plot(0.5 * (bins[1:] + bins[:-1]), bm, '.-', ms=2)
    if np.isfinite(p['sec'][2]): ax[2].axvline(p['sec'][2], color='C3', alpha=0.4)
    ax[2].set_title(f"full phase: sec {o.get('sec_depth_ppm')} ppm ({o.get('sec_sig')} sig); centroid {o.get('cen_sig')} sig; {o.get('fails') or 'PASS'}", fontsize=9)
    ax[2].set_xlabel('phase'); fig.tight_layout(); fig.savefig(path, dpi=85); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv'); ap.add_argument('--outdir', default='vetp'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--top', type=int, default=100000); ap.add_argument('--min-events', type=int, default=3)
    ap.add_argument('--min-snr', type=float, default=7.0, help='snr floor (7; ~5.5 only for a calibrated sub-threshold stage)')
    ap.add_argument('--known', help='CSV kic,period_d,epoch_mjd,duration_h of known transits to cut out')
    a = ap.parse_args()
    known = {}
    if a.known:
        for r in csv.DictReader(open(a.known)):
            try:
                known.setdefault(str(int(r['kic'])), []).append((float(r['period_d']), float(r['epoch_mjd']), float(r['duration_h']) / 24))
            except (ValueError, KeyError):
                continue
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.csv)))[:a.top]
    outs = []
    for c in rows:
        try:
            o, p = vet(c, fetch(int(c['kic']), a.cache), known.get(str(int(c['kic'])), ()))
            verdict(o, a.min_events, a.min_snr)
            if p is not None:
                plot(os.path.join(a.outdir, f"{c['kic']}_{float(c['period_d']):.4f}.png"), o, p)
        except Exception as ex:
            o = dict(kic=c['kic'], period_d=c['period_d'], fails=f'error: {str(ex)[:80]}', **{'pass': 0})
        outs.append(o)
        print(o['kic'], o.get('period_d'), o.get('fails') or 'PASS', file=sys.stderr, flush=True)
    keys = []
    for o in outs:
        keys += [k for k in o if k not in keys]
    with open(os.path.join(a.outdir, 'metrics.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(outs)
    print(f"{sum(o.get('pass', 0) for o in outs)} of {len(outs)} pass", file=sys.stderr)


if __name__ == '__main__':
    main()
