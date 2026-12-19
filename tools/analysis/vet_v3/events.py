#!/usr/bin/env python3
"""Vetter v3 prototype: per-event and single-event-statistic (SES) features for one periodic detection.

Everything is measured on the PDCSAP light curve as vet_periodic.py prepares it (quality == 0, each quarter divided by a
running median that skips the transit). No verdict here: combine.py turns these features plus vet_periodic's metrics into one
calibrated score. Feature groups and the papers they follow:

  SES / MES proxies at the vetting stage (after Twicken et al. 2016, Thompson et al. 2018; NOT the search-stage veto loop,
  which is ported separately on branch tps-veto; these are not in the chosen v3 feature set)
    mes, n_ev             multiple-event statistic of the whitened box SES at the transit times, number of events
    ses_max, ses_max_frac largest single event and its ratio to the MES (DR25 Robovetter: SES/MES)
    mes_drop1, mes_drop2  MES with the largest one / two events left out (one-strong-event triggers)
    chi2t_red, mes_chi2t  TPS chi-square(2)-like: scatter of the per-event SES about their mean, reduced; MES / sqrt(chi2t_red)
    gof_red, mes_gof      chi-square(GOF)-like: in-transit residuals about the box, calibrated at null phases
    robust_snr, robust_ratio   median-based depth significance (the TPS robust statistic's role) and its ratio to the MES
  Non-Gaussian SES correction (Robnik & Seljak 2021; Ivashtenko & Zackay 2025 "CMES")
    ses_kurt, ses_tail3   excess kurtosis of the out-of-transit SES; dips beyond 3 sigma relative to the Gaussian count
    mix_w, mix_s2         weight and width of the wide component of a two-Gaussian zero-mean mixture fitted to the star's
                          own out-of-transit SES at this duration
    cmes, cmes_ratio      MES after mapping each event's SES to the Gaussian value with the same tail probability under
                          that mixture (a heavy-tailed star's events count for less); cmes / mes
    cmes_drop1            the same without the largest event
    mes_phase_z, mes_phase_rank, mes_nullmax_ratio, mes_absmin_ratio
                          the MES against the same fold at other phases of the same period (star- and period-specific
                          null, keeps rolling-band and outlier structure): (mes - median) / MAD, fraction of null phases
                          at or above it, mes / largest null MES, mes / |most negative null MES|
  Per-event transit versus artefact shapes (Mullally et al. 2016, "Marshall")
    ms_n                  events fitted (strongest MS_MAX)
    ms_dbic_med, ms_dbic_min, ms_dbic_w   BIC(best artefact) - BIC(transit) per event: median, minimum, SES^2-weighted
                          mean. Artefacts: step, sudden drop with exponential recovery (SPSD-like), one-cadence outlier
    ms_art_frac, ms_art_share   fraction of fitted events an artefact wins by > 6 in BIC; their share of the summed SES^2
    mes_clean             MES without those events
    ms_kind_step, ms_kind_spsd, ms_kind_spike   which artefact won, as fractions of the fitted events
    ms_null_art_frac, ms_null_dbic_med   the same fits half a period away: the star's own rate of artefact-like windows
  Instrument (Thompson et al. 2018; Kunimoto et al. 2023; Robnik & Seljak 2025)
    flag_frac, flag_share events with a flagged cadence (SAP_QUALITY != 0, cosmic-ray bits ignored) within one duration of the centre; SES^2 share
    spsd_frac             the same for the SPSD / argabrightening / desaturation / coarse-point bits
    gap_frac, gap_share   events within max(1 d, 2 durations) of a gap > 0.75 d or a quarter edge; SES^2 share
    p_year_frac           |P x n / 372.5 d - 1| minimised over n = 1..4 (Kepler year: rolling bands return to the same pixels)
    n_quarters_ev         quarters holding at least one event
"""
import math, os, sys
import numpy as np
from scipy import stats
from scipy.special import ndtri_exp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import vet_periodic as vp   # noqa: E402
from vet_events import CAD  # noqa: E402

KEPLER_YEAR = 372.5
MS_MAX = 40                 # events fitted per detection (strongest by SES)
MS_ART_DBIC = 6.0           # an artefact shape 'wins' when its BIC beats the transit's by more than this
BITS_INSTR = 4 | 32 | 64 | 1024 | 4096 | 16384   # coarse point, desat, argabrightening, SPSD, LDE argabrightening, detector anomaly
BITS_COSMIC = 128 | 8192                          # cosmic-ray flags: frequent and local, not counted as 'flagged'
NAN = float('nan')


def regular_grid(t, x):
    """values on a regular cadence grid (NaN where missing); returns grid values and each sample's grid index"""
    ci = np.round((t - t[0]) / CAD).astype(int)
    g = np.full(ci[-1] + 1, np.nan)
    g[ci] = x
    return g, ci


def box_ses(g, nin, min_cov=0.5):
    """box single-event statistic at every grid cadence: -sum(x) / sqrt(n) over nin cadences centred there, for unit-variance
    x; NaN where fewer than min_cov of the cadences exist. Positive = dip."""
    ok = np.isfinite(g)
    cs = np.concatenate([[0.0], np.cumsum(np.where(ok, g, 0.0))])
    cn = np.concatenate([[0], np.cumsum(ok)])
    n = g.size
    lo = np.clip(np.arange(n) - nin // 2, 0, n)
    hi = np.clip(lo + nin, 0, n)
    cnt = cn[hi] - cn[lo]
    with np.errstate(invalid='ignore', divide='ignore'):
        ses = -(cs[hi] - cs[lo]) / np.sqrt(cnt)
    ses[cnt < max(1, min_cov * nin)] = np.nan
    return ses


def fit_mixture(u, iters=60):
    """two zero-mean Gaussians fitted by EM to u (already scaled to unit robust width): (w2, s1, s2), s2 >= s1, w2 the
    weight of the wide component. Returns (0, 1, 1) for too few points."""
    u = u[np.isfinite(u)]
    if u.size < 50:
        return 0.0, 1.0, 1.0
    s1, s2, w = 0.9, 2.5, 0.05
    u2 = u * u
    for _ in range(iters):
        p1 = (1 - w) / s1 * np.exp(-0.5 * u2 / s1 ** 2)
        p2 = w / s2 * np.exp(-0.5 * u2 / s2 ** 2)
        r = p2 / np.maximum(p1 + p2, 1e-300)
        w = float(np.clip(r.mean(), 1e-4, 0.5))
        s1 = float(np.sqrt(max(1e-6, np.sum((1 - r) * u2) / max(1e-9, np.sum(1 - r)))))
        s2 = float(np.sqrt(max(1e-6, np.sum(r * u2) / max(1e-9, np.sum(r)))))
        s2 = max(s2, s1 * 1.05)
    return w, s1, s2


def gaussianise(z, w, s1, s2):
    """Gaussian value with the same upper-tail probability as z under the mixture (signed)."""
    z = np.asarray(z, float)
    a = np.abs(z)
    logp = np.logaddexp(np.log1p(-w) + stats.norm.logsf(a / s1), math.log(max(w, 1e-300)) + stats.norm.logsf(a / s2))
    return -np.sign(z) * ndtri_exp(np.minimum(logp, math.log(0.5)))


def _lin_bic(A, y):
    """BIC of the least-squares fit y ~ A (n ln(RSS / n) + k ln n) and the coefficients"""
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    rss = float(np.sum((y - A @ c) ** 2))
    n = y.size
    return n * math.log(max(rss, 1e-300) / n) + A.shape[1] * math.log(n), c


def marshall_event(tau, y, extra_free=1):
    """One event: tau = (t - centre) / duration, y = normalised flux in the window. Models = quadratic baseline plus
    transit (box of one duration, centre searched over +-0.25 duration) / step / sudden drop with exponential recovery /
    one-cadence spike. Returns dBIC = BIC(best artefact) - BIC(transit), the winning artefact's name and
    BIC(baseline) - BIC(transit). Non-linear parameters are searched on a grid and charged as free parameters."""
    n = y.size
    base = np.column_stack([np.ones(n), tau, tau * tau])
    ln = math.log(n)
    b0, _ = _lin_bic(base, y)
    bt = np.inf
    for sh in (-0.25, -0.125, 0.0, 0.125, 0.25):
        m = (np.abs(tau - sh) < 0.5).astype(float)
        if m.sum() < 1 or m.sum() > n - 4:
            continue
        b, c = _lin_bic(np.column_stack([base, m]), y)
        if c[-1] < 0:                                  # a dip
            bt = min(bt, b + extra_free * ln)
    art = {}
    bs = np.inf
    for ts in np.linspace(-0.6, 0.6, 13):
        m = (tau > ts).astype(float)
        if m.sum() < 2 or m.sum() > n - 2:
            continue
        b, c = _lin_bic(np.column_stack([base, m]), y)
        bs = min(bs, b + extra_free * ln)
    art['step'] = bs
    bp = np.inf
    for ts in np.linspace(-0.6, 0.3, 10):
        for tr in (0.3, 0.7, 1.5):
            m = np.where(tau > ts, np.exp(-(tau - ts) / tr), 0.0)
            if (m > 0).sum() < 2:
                continue
            b, c = _lin_bic(np.column_stack([base, m]), y)
            if c[-1] < 0:
                bp = min(bp, b + 2 * extra_free * ln)
    art['spsd'] = bp
    inw = np.flatnonzero(np.abs(tau) < 0.6)
    bk = np.inf
    if inw.size:
        j = inw[np.argmin(y[inw])]
        m = np.zeros(n); m[j] = 1.0
        b, c = _lin_bic(np.column_stack([base, m]), y)
        bk = b + extra_free * ln
    art['spike'] = bk
    kind = min(art, key=art.get)
    if not np.isfinite(bt):
        return NAN, kind, NAN
    return art[kind] - bt, kind, b0 - bt


def event_features(lc, P, ep, dur, others=()):
    """lc: vet_periodic.load_lc() dict (already transformed / injected); P, ep (MJD), dur in days. Returns a dict."""
    o = {}
    t0, q0, qt0 = lc['t'], lc['q'], lc['qt']
    fin = np.isfinite(t0)
    tflag_all = t0[fin & ((q0 & ~BITS_COSMIC) != 0)]
    tflag_ins = t0[fin & ((q0 & BITS_INSTR) != 0)]
    good = (q0 == 0) & fin & np.isfinite(lc['pdc'])
    om, _ = vp.other_mask(t0, P, others)
    good &= ~om
    t, qt, pdc = t0[good], qt0[good], lc['pdc'][good]
    if t.size < 500:
        return dict(ev_err='few-cadences')
    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    mask = np.abs(ph) < 1.0 * dur
    win = max(1.0, 4 * dur)
    res = pdc / vp.detrend(t, pdc, qt, mask, win) - 1
    nin = max(1, int(round(dur / CAD)))
    okr = np.isfinite(res)
    # whiten: each quarter's robust scatter of the out-of-transit residuals
    x = np.full(res.size, np.nan)
    for qn in np.unique(qt):
        s = (qt == qn) & okr
        so = s & ~mask
        if so.sum() < 30:
            continue
        sd = 1.4826 * np.median(np.abs(res[so] - np.median(res[so])))
        if sd > 0:
            x[s] = res[s] / sd
    g, ci = regular_grid(t, x)
    gq = np.full(g.size, -1); gq[ci] = qt
    ses = box_ses(g, nin)
    # no window across a quarter boundary
    tg = t[0] + np.arange(g.size) * CAD
    phg = (tg - ep + 0.5 * P) % P - 0.5 * P
    far = np.abs(phg) > 1.5 * dur + nin * CAD / 2
    # red-noise scale: robust width of the out-of-transit SES (independent-ish samples one duration apart)
    idx = np.arange(nin // 2, g.size, max(1, nin))
    u = ses[idx][far[idx] & np.isfinite(ses[idx])]
    if u.size < 30:
        return dict(ev_err='few-ses')
    s_ses = 1.4826 * np.median(np.abs(u - np.median(u)))
    if not (np.isfinite(s_ses) and s_ses > 0):
        return dict(ev_err='zero-noise')
    u = (u - np.median(u)) / s_ses
    z_all = ses / s_ses
    o['ses_scale'] = s_ses
    # events
    k0 = int(math.ceil((tg[0] - ep) / P)); k1 = int(math.floor((tg[-1] - ep) / P))
    ks = np.arange(k0, k1 + 1)
    cidx = np.round((ep + ks * P - tg[0]) / CAD).astype(int)
    inr = (cidx >= 0) & (cidx < g.size)
    ks, cidx = ks[inr], cidx[inr]
    zk = z_all[cidx]
    have = np.isfinite(zk)
    ks, cidx, zk = ks[have], cidx[have], zk[have]
    N = zk.size
    o['n_ev'] = N
    if N < 1:
        return dict(o, ev_err='no-events')
    tc = ep + ks * P
    mes = zk.sum() / math.sqrt(N)
    o['mes'] = mes
    srt = np.sort(zk)[::-1]
    o['ses_max'] = srt[0]
    o['ses_max_frac'] = srt[0] / mes if mes > 0 else NAN
    o['mes_drop1'] = (zk.sum() - srt[0]) / math.sqrt(N - 1) if N >= 2 else 0.0
    o['mes_drop2'] = (zk.sum() - srt[0] - srt[1]) / math.sqrt(N - 2) if N >= 3 else 0.0
    if N >= 2:
        c2 = float(np.sum((zk - zk.mean()) ** 2) / (N - 1))
        o['chi2t_red'] = c2
        o['mes_chi2t'] = mes / math.sqrt(max(c2, 1.0))
    else:
        o['chi2t_red'] = NAN; o['mes_chi2t'] = NAN
    # chi-square(GOF): in-transit whitened residuals about the mean box, against the same statistic at null phases
    def gof(shift):
        m = np.abs((t - ep - shift + 0.5 * P) % P - 0.5 * P) < 0.5 * dur
        v = x[m]; v = v[np.isfinite(v)]
        return float(np.sum((v - v.mean()) ** 2) / (v.size - 1)) if v.size >= 5 else NAN
    g1 = gof(0.0)
    nul = [gof(f * P) for f in (0.2, 0.3, 0.4, 0.6, 0.7, 0.8)] if P > 6 * dur else []
    nul = [v for v in nul if np.isfinite(v)]
    gn = float(np.median(nul)) if nul else 1.0
    o['gof_red'] = g1 / gn if gn > 0 and np.isfinite(g1) else NAN
    o['mes_gof'] = mes / math.sqrt(max(o['gof_red'], 1.0)) if np.isfinite(o['gof_red']) else NAN
    # robust statistic: median in-transit depth against its error (1.2533 = efficiency of the median)
    vin = x[np.abs(ph) < 0.5 * dur]; vin = vin[np.isfinite(vin)]
    if vin.size >= 3:
        rs = -np.median(vin) * math.sqrt(vin.size) / 1.2533
        rs /= s_ses                                     # same red-noise scale as the MES
        o['robust_snr'] = rs
        o['robust_ratio'] = rs / mes if mes > 0 else NAN
    else:
        o['robust_snr'] = NAN; o['robust_ratio'] = NAN
    # non-Gaussian SES
    o['ses_kurt'] = float(stats.kurtosis(u)) if u.size > 8 else NAN
    o['ses_tail3'] = float((u > 3).sum() / max(1e-9, u.size * stats.norm.sf(3)))
    w, s1, s2 = fit_mixture(u)
    o['mix_w'] = w; o['mix_s2'] = s2 / s1 if s1 > 0 else NAN
    zg = gaussianise(zk, w, s1, s2)
    cm = zg.sum() / math.sqrt(N)
    o['cmes'] = cm
    o['cmes_ratio'] = cm / mes if mes > 0 else NAN
    o['cmes_drop1'] = (zg.sum() - zg.max()) / math.sqrt(N - 1) if N >= 2 else 0.0
    # the same fold at other phases of this period
    step = max(1, nin // 2)
    nph = int(P / (step * CAD))
    offs = np.arange(1, nph) * step
    offs = offs[(offs * CAD > 2 * dur + nin * CAD) & (offs * CAD < P - 2 * dur - nin * CAD)]
    if offs.size > 1500:
        offs = offs[np.linspace(0, offs.size - 1, 1500).astype(int)]
    kk0 = int(math.ceil((tg[0] - ep) / P)) - 1; kk1 = int(math.floor((tg[-1] - ep) / P)) + 1
    kall = np.arange(kk0, kk1 + 1)
    base_i = np.round((ep + kall * P - tg[0]) / CAD).astype(int)
    if offs.size >= 10:
        ii = base_i[None, :] + offs[:, None]
        okk = (ii >= 0) & (ii < g.size)
        zz = np.where(okk, z_all[np.clip(ii, 0, g.size - 1)], np.nan)
        cnt = np.isfinite(zz).sum(1)
        with np.errstate(invalid='ignore', divide='ignore'):
            mnull = np.nansum(zz, 1) / np.sqrt(cnt)
        mnull = mnull[cnt >= max(2, 0.6 * N)]
    else:
        mnull = np.array([])
    if mnull.size >= 10:
        med = np.median(mnull); mad = 1.4826 * np.median(np.abs(mnull - med))
        o['mes_phase_z'] = (mes - med) / mad if mad > 0 else NAN
        o['mes_phase_rank'] = float((mnull >= mes).sum() + 1) / (mnull.size + 1)
        o['mes_nullmax_ratio'] = mes / max(mnull.max(), 1e-6)
        o['mes_absmin_ratio'] = mes / max(-mnull.min(), 1e-6)
        o['n_null_phase'] = int(mnull.size)
    else:
        o.update(mes_phase_z=NAN, mes_phase_rank=NAN, mes_nullmax_ratio=NAN, mes_absmin_ratio=NAN, n_null_phase=int(mnull.size))
    # per-event transit versus artefact shapes on the un-detrended flux
    order = np.argsort(-zk)[:MS_MAX]
    hw = max(3.0 * dur, 0.4)

    def shapes(centres):
        out = []
        for c in centres:
            m = np.abs(t - c) < hw
            if m.sum() < 12 or np.unique(qt[m]).size > 1:
                out.append((NAN, '')); continue
            tau = (t[m] - c) / dur
            if (np.abs(tau) < 0.5).sum() < 1 or (np.abs(tau) > 0.75).sum() < 8:
                out.append((NAN, '')); continue
            y = pdc[m]
            try:
                d, kind, _ = marshall_event(tau, y / np.median(y) - 1)
            except np.linalg.LinAlgError:
                d, kind = NAN, ''
            out.append((d, kind))
        return np.array([v[0] for v in out], float), np.array([v[1] for v in out])

    dall, kall_ = shapes(tc[order])
    okd = np.isfinite(dall)
    db, kinds, fit_j = dall[okd], kall_[okd], order[okd]
    w2 = np.maximum(zk[fit_j], 0.0) ** 2
    o['ms_n'] = int(db.size)
    if db.size:
        art = db < -MS_ART_DBIC
        o['ms_dbic_med'] = float(np.median(db)); o['ms_dbic_min'] = float(db.min())
        o['ms_dbic_w'] = float(np.sum(db * w2) / w2.sum()) if w2.sum() > 0 else float(db.mean())
        o['ms_art_frac'] = float(art.mean())
        tot2 = float(np.sum(np.maximum(zk, 0) ** 2))
        o['ms_art_share'] = float(w2[art].sum() / tot2) if tot2 > 0 else 0.0
        keep = np.ones(N, bool); keep[fit_j[art]] = False
        o['mes_clean'] = float(zk[keep].sum() / math.sqrt(keep.sum())) if keep.sum() else 0.0
        for nm in ('step', 'spsd', 'spike'):
            o[f'ms_kind_{nm}'] = float(np.mean(art & (kinds == nm)))
        # the same fits half a period away (where there is room): how often this star's variability alone looks like an artefact
        if P > 8 * hw:
            dn, _ = shapes(tc[order] + 0.5 * P)
            dn = dn[np.isfinite(dn)]
            o['ms_null_art_frac'] = float((dn < -MS_ART_DBIC).mean()) if dn.size else NAN
            o['ms_null_dbic_med'] = float(np.median(dn)) if dn.size else NAN
        else:
            o['ms_null_art_frac'] = NAN; o['ms_null_dbic_med'] = NAN
    else:
        o.update(ms_dbic_med=NAN, ms_dbic_min=NAN, ms_dbic_w=NAN, ms_art_frac=NAN, ms_art_share=NAN, mes_clean=NAN,
                 ms_kind_step=NAN, ms_kind_spsd=NAN, ms_kind_spike=NAN, ms_null_art_frac=NAN, ms_null_dbic_med=NAN)
    # instrument
    z2 = np.maximum(zk, 0) ** 2; tot2 = z2.sum() if z2.sum() > 0 else 1.0
    def near(tf, width):
        if tf.size == 0:
            return np.zeros(N, bool)
        i = np.searchsorted(tf, tc)
        d = np.minimum(np.abs(tf[np.clip(i, 0, tf.size - 1)] - tc), np.abs(tf[np.clip(i - 1, 0, tf.size - 1)] - tc))
        return d < width
    nf = near(np.sort(tflag_all), dur)
    o['flag_frac'] = float(nf.mean()); o['flag_share'] = float(z2[nf].sum() / tot2)
    o['spsd_frac'] = float(near(np.sort(tflag_ins), dur).mean())
    edges = np.flatnonzero((np.diff(t) > 0.75) | (np.diff(qt) != 0))
    te = np.sort(np.concatenate([[t[0], t[-1]], t[edges], t[edges + 1]]))
    ng = near(te, max(1.0, 2 * dur))
    o['gap_frac'] = float(ng.mean()); o['gap_share'] = float(z2[ng].sum() / tot2)
    o['p_year_frac'] = float(min(abs(P * n / KEPLER_YEAR - 1) for n in (1, 2, 3, 4)))
    o['n_quarters_ev'] = int(np.unique(gq[cidx][gq[cidx] >= 0]).size)
    return o


def transit_shape(t, P, ep, dur, b=0.0, u=0.6):
    """unit-depth, limb-darkened (linear law, small-planet limit) transit of total duration dur at impact parameter b:
    1 at mid-transit for b = 0, 0 outside. Used only to plant test signals."""
    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    half = 0.5 * dur
    xs = np.clip(np.abs(ph) / half, 0, 1) * math.sqrt(max(1e-6, 1 - b * b))
    r2 = np.clip(xs ** 2 + b * b, 0, 1)
    mu = np.sqrt(1 - r2)
    prof = (1 - u * (1 - mu)) / (1 - u / 3)
    prof[np.abs(ph) >= half] = 0.0
    edge = np.clip((half - np.abs(ph)) / max(0.08 * dur, 0.5 * CAD), 0, 1)   # finite ingress / cadence smoothing
    return prof * edge


def inject(lc, P, ep, dur, depth, b=0.0):
    """plant a transit of fractional depth `depth` in PDC and (CROWDSAP-diluted) SAP flux; returns a new lc dict"""
    out = dict(lc)
    s = transit_shape(np.where(np.isfinite(lc['t']), lc['t'], ep + 0.5 * P), P, ep, dur, b)
    out['pdc'] = lc['pdc'] * (1 - depth * s)
    cr = np.where(np.isfinite(lc['crowd']) & (lc['crowd'] > 0) & (lc['crowd'] <= 1), lc['crowd'], 1.0)
    out['sap'] = lc['sap'] * (1 - depth * cr * s)
    return out
