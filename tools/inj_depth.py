"""Injection depth for a target MES (KR_INJ_MES in export_tps.py): a placement estimate, not the label.

The depth is set so that a box matched filter of the nominal duration, with each quarter's own noise at
that duration, run on the cadences the search keeps, gets the target statistic from the signal actually
injected (export_tps.py's trapezoid sampled at the real cadence times):

    MES = depth * sum_e m_e / s_e^2 / sqrt(sum_e 1 / s_e^2)

over the events e whose centre cadence the search keeps (a gapped centre gets zero weight in TPS's
de-emphasis, so the whole event drops out); m_e = sum of the injected shape over the event's kept
cadences strictly inside the duration, divided by nd (the duration in cadences): a partial event keeps
its full noise term but only the signal it has, as in TPS's correlation; s_e = sigma_D of the event's
quarter, the robust scatter of nd-cadence bin means of flux / (1-day running median), bins inside
contiguous kept segments only, calibrated so that for white noise sigma_D * sqrt(nd) is the per-cadence
scatter.

TPS's statistic is not a box: it whitens the flux (wavelet bands, a moving noise estimate 7 pulse widths
long, per quarter) and correlates with its own pulse at 14 trial durations. That is not reproduced here
before the search runs; with KR_INJ_FILE, kr_search reports for every injection the noiseless MES of the
injected signal through the star's own whitening and de-emphasis ("injmes ... exp") and the MES measured
at the injected ephemeris ("meas"), and injection_recovery.py bins completeness by those. The target MES
written by export_tps.py only places the draws in the wanted range."""
import numpy as np

CADENCE_D = 29.4243814 / 1440          # Kepler long cadence, days
MEDIAN_WIN = 49                         # 1-day running median, cadences (odd)


def transit_shape(tmjd, P, t0, dur_h):
    """export_tps.py's injected shape: trapezoid of total duration dur_h with ingress/egress 10% each
    (1 inside, linear ramps, 0 outside), at times tmjd (MJD). Same arithmetic as the exporter used."""
    ph = ((tmjd - t0) / P + 0.5) % 1.0 - 0.5             # phase in (-0.5, 0.5]
    x = np.abs(ph * P) / (dur_h / 24.0)                  # |dt| in units of the duration
    return np.clip((0.5 - x) / 0.1, 0.0, 1.0)


# SAP_QUALITY bits that tests/octave/gate3b/make_tps_input.m maps to TPS data-anomaly flags (attitude tweak 1,
# safe mode 2, coarse point 4, earth point 8, argabrightening 16, manual exclude 128). NASA's
# validate_tps_input_structure.m makes every flagged cadence a target gap ("orphaned anomalies"), so the
# search never sees them as data.
ANOMALY_BITS = 1 | 2 | 4 | 8 | 16 | 128


def search_valid(present, flux, mid, sig, qual):
    """Cadences the search sees as data: a valid original TIME, finite flux, time and uncertainty,
    uncertainty >= 0 (export_tps.py's own target gaps) and no TPS data-anomaly bit in SAP_QUALITY
    (gapped downstream by NASA's input validation). export_tps.py also removes the cadences that
    KR_CLIP_SINGLE would clip from this mask before setting a depth."""
    qual = np.asarray(qual, np.int64)
    with np.errstate(invalid='ignore'):
        return (np.asarray(present, bool) & np.isfinite(flux) & np.isfinite(mid) & np.isfinite(sig)
                & (sig >= 0) & ((qual & ANOMALY_BITS) == 0))


def check_params(P, t0, dur_h):
    for name, v in (('period', P), ('epoch', t0), ('duration', dur_h)):
        if not np.isfinite(v):
            raise ValueError(f'injection {name} is not finite: {v!r}')
    if P <= 0:
        raise ValueError(f'injection period must be > 0 d, got {P!r}')
    if dur_h <= 0:
        raise ValueError(f'injection duration must be > 0 h, got {dur_h!r}')


def parse_range(text, name):
    """'lo,hi' -> (lo, hi) with finite 0 < lo <= hi, else ValueError naming the variable."""
    parts = text.split(',')
    try:
        if len(parts) != 2:
            raise ValueError
        lo, hi = (float(x) for x in parts)
    except ValueError:
        raise ValueError(f'{name} must be "lo,hi" (two numbers), got {text!r}') from None
    if not (np.isfinite(lo) and np.isfinite(hi) and 0 < lo <= hi):
        raise ValueError(f'{name} needs finite 0 < lo <= hi, got {text!r}')
    return lo, hi


def _segments(valid, qtr):
    """Runs of consecutive valid cadences within one quarter (index arrays)."""
    idx = np.flatnonzero(valid & (qtr >= 0))
    if idx.size == 0:
        return []
    brk = np.flatnonzero((np.diff(idx) != 1) | (np.diff(qtr[idx]) != 0)) + 1
    return np.split(idx, brk)


def duration_cadences(dur_h):
    return max(1, int(round(dur_h / 24 / CADENCE_D)))


def _bin_means(series, nd):
    """nd-cadence bin means of x / (1-day running median of x) - 1 for each contiguous series x."""
    from numpy.lib.stride_tricks import sliding_window_view as swv
    h = MEDIAN_WIN // 2
    means = [np.empty(0)]
    for x in series:
        med = np.median(swv(np.pad(x, h, mode='edge'), MEDIAN_WIN), axis=1)
        r = x / med - 1
        nb = r.size // nd
        means.append(r[:nb * nd].reshape(nb, nd).mean(axis=1))
    return np.concatenate(means)


def _robust_std(m):
    return 1.4826 * np.median(np.abs(m - np.median(m)))


MIN_BINS_QUARTER = 20     # fewer duration-long bins in a quarter: that quarter takes the all-quarter value


def _calibrated_scatter(segs, nd, calib_reps):
    m = _bin_means(segs, nd)
    if m.size < 5:
        return None, m.size
    sig = _robust_std(m)
    if calib_reps:
        rng = np.random.default_rng(20261215)
        w = _bin_means([1 + 1e-4 * rng.standard_normal(x.size) for _ in range(calib_reps) for x in segs], nd)
        sig *= (1e-4 / np.sqrt(nd)) / _robust_std(w)
    return sig, m.size


def binned_scatter(flux, valid, qtr, nd, calib_reps=8):
    """Robust scatter of nd-cadence bin means of flux / running median - 1, bins and medians inside
    contiguous valid segments only (segments shorter than the median window are skipped), over all
    quarters. The running median absorbs part of the noise at long durations (white noise: 0.96 of the
    true bin scatter at nd=8, 0.89 at nd=16), so the result is divided by the same estimator's response to
    unit white noise on the same segment lengths (fixed seed, calib_reps realisations): exact for white noise."""
    segs = [flux[seg] for seg in _segments(valid, qtr) if seg.size >= MEDIAN_WIN and seg.size >= nd]
    sig, nb = _calibrated_scatter(segs, nd, calib_reps)
    if sig is None:
        raise ValueError(f'too few duration-long bins ({nb}) to estimate the noise')
    if not (np.isfinite(sig) and sig > 0):
        raise ValueError(f'noise estimate is not positive: {sig!r}')
    return float(sig)


def quarter_scatter(flux, valid, qtr, nd, calib_reps=8):
    """{quarter: sigma_D} as binned_scatter, per quarter (TPS estimates its noise per quarter); a quarter
    with fewer than MIN_BINS_QUARTER bins, or a non-positive estimate, takes the all-quarter value."""
    glob = binned_scatter(flux, valid, qtr, nd, calib_reps)
    byq = {}
    for seg in _segments(valid, qtr):
        if seg.size >= MEDIAN_WIN and seg.size >= nd:
            byq.setdefault(int(qtr[seg[0]]), []).append(flux[seg])
    out = {}
    for q in np.unique(qtr[qtr >= 0]):
        s, nb = _calibrated_scatter(byq.get(int(q), []), nd, calib_reps)
        out[int(q)] = float(s) if s is not None and nb >= MIN_BINS_QUARTER and np.isfinite(s) and s > 0 else glob
    return out


def event_terms(valid, qtr, tmjd, P, t0, dur_h, nd):
    """Per event whose centre cadence the search keeps: (quarter, m_e) with m_e the injected shape summed
    over the event's kept cadences strictly inside the duration (|dt| < dur/2: the trapezoid is 0 at the
    edge), divided by nd. Returns two arrays (quarters, m)."""
    tmjd = np.asarray(tmjd, float); valid = np.asarray(valid, bool); qtr = np.asarray(qtr)
    ok = np.isfinite(tmjd)
    if not ok.any():
        return np.zeros(0, int), np.zeros(0)
    ii = np.flatnonzero(ok); tt = tmjd[ok]
    k0 = int(np.ceil((tt[0] - dur_h / 48.0 - t0) / P)); k1 = int(np.floor((tt[-1] + dur_h / 48.0 - t0) / P))
    if k1 < k0:
        return np.zeros(0, int), np.zeros(0)
    ev = np.arange(k0, k1 + 1); tc = t0 + ev * P
    j = np.clip(np.searchsorted(tt, tc), 1, tt.size - 1) if tt.size > 1 else np.zeros(ev.size, int)
    if tt.size > 1:
        j = np.where(np.abs(tt[j - 1] - tc) <= np.abs(tt[j] - tc), j - 1, j)
    c = ii[j]                                        # centre cadence of each event
    keep = valid[c] & (np.abs(tmjd[c] - tc) <= CADENCE_D) & (qtr[c] >= 0)   # gapped centre: TPS drops it
    shape = transit_shape(tmjd, P, t0, dur_h)
    kk = np.full(tmjd.size, k0 - 1, np.int64)
    kk[ok] = np.round((tmjd[ok] - t0) / P).astype(np.int64)
    inbox = valid & ok & (np.abs(tmjd - t0 - kk * P) < dur_h / 48.0) & (kk >= k0) & (kk <= k1)
    S = np.bincount(kk[inbox] - k0, weights=shape[inbox], minlength=ev.size)[:ev.size]
    return qtr[c][keep].astype(int), S[keep] / nd


def expected_mes(depth_ppm, flux, qtr, tmjd, P, t0, dur_h, valid=None, sigma_q=None):
    """Box matched-filter statistic of the injected signal of depth_ppm on this light curve, with each
    quarter's own noise (see the module docstring)."""
    check_params(P, t0, dur_h)
    if valid is None:
        valid = np.isfinite(flux) & np.isfinite(tmjd)
    nd = duration_cadences(dur_h)
    if sigma_q is None:
        sigma_q = quarter_scatter(flux, valid, qtr, nd)
    q, m = event_terms(valid, qtr, tmjd, P, t0, dur_h, nd)
    if q.size == 0:
        return 0.0
    v = np.array([sigma_q[int(x)] ** 2 for x in q])
    return float(depth_ppm * 1e-6 * np.sum(m / v) / np.sqrt(np.sum(1 / v)))


def target_depth_ppm(flux, qtr, tmjd, P, t0, dur_h, mes, valid=None):
    """Depth (ppm) for which expected_mes() equals mes. Raises ValueError (never returns NaN) when the
    inputs are invalid, the noise cannot be estimated, or no event keeps its centre and a signal."""
    check_params(P, t0, dur_h)
    if not (np.isfinite(mes) and mes > 0):
        raise ValueError(f'target MES must be finite and > 0, got {mes!r}')
    if valid is None:
        valid = np.isfinite(flux) & np.isfinite(tmjd)
    unit = expected_mes(1e6, flux, qtr, tmjd, P, t0, dur_h, valid=valid)
    if not (np.isfinite(unit) and unit > 0):
        raise ValueError(f'no event with a kept centre and in-transit cadences for P={P} t0={t0} dur={dur_h} h')
    dep = 1e6 * mes / unit
    if not (np.isfinite(dep) and 0 < dep < 1e6):
        raise ValueError(f'injection depth must be finite and between 0 and 1e6 ppm, got {dep!r}')
    return float(dep)
