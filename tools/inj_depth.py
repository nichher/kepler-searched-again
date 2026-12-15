"""Injection depth for a target MES (KR_INJ_MES in export_tps.py).

The depth is set so that a box search of the nominal duration, run on the cadences the search will see,
gets the target statistic from the signal actually injected (export_tps.py's trapezoid, sampled at the
real cadence times, over every valid in-box cadence of every event, partial events included):

    MES = depth * S / (sigma_D * sqrt(nd * n))

with S the sum of the sampled transit shape over valid in-box cadences, n the number of those cadences,
nd the duration in cadences, and sigma_D the robust scatter of nd-cadence bin means of the flux divided
by a 1-day running median (both taken inside contiguous valid segments only, so red noise at the transit
time scale counts and gaps or jumps between segments do not), calibrated so that for white noise
sigma_D * sqrt(nd) is the per-cadence scatter. An estimate: NASA's MES uses whitened noise and its own trial durations, so the
measured MES of a recovered injection is what the report compares, binned by this target."""
import numpy as np

CADENCE_D = 29.4243814 / 1440          # Kepler long cadence, days
MEDIAN_WIN = 49                         # 1-day running median, cadences (odd)


def transit_shape(tmjd, P, t0, dur_h):
    """export_tps.py's injected shape: trapezoid of total duration dur_h with ingress/egress 10% each
    (1 inside, linear ramps, 0 outside), at times tmjd (MJD). Same arithmetic as the exporter used."""
    ph = ((tmjd - t0) / P + 0.5) % 1.0 - 0.5             # phase in (-0.5, 0.5]
    x = np.abs(ph * P) / (dur_h / 24.0)                  # |dt| in units of the duration
    return np.clip((0.5 - x) / 0.1, 0.0, 1.0)


def search_valid(present, flux, mid, sig):
    """Cadences the search sees as data (the complement of export_tps.py's target gaps before any
    KR_CLIP_SINGLE clipping): a valid original TIME, finite flux, time and uncertainty, uncertainty >= 0."""
    with np.errstate(invalid='ignore'):
        return (np.asarray(present, bool) & np.isfinite(flux) & np.isfinite(mid) & np.isfinite(sig)
                & (sig >= 0))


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


def binned_scatter(flux, valid, qtr, nd, calib_reps=8):
    """Robust scatter of nd-cadence bin means of flux / running median - 1, bins and medians inside
    contiguous valid segments only (segments shorter than the median window are skipped).
    The running median absorbs part of the noise at long durations (white noise: 0.96 of the true bin
    scatter at nd=8, 0.89 at nd=16), so the result is divided by the same estimator's response to unit
    white noise on the same segment lengths (fixed seed, calib_reps realisations): exact for white noise."""
    segs = [flux[seg] for seg in _segments(valid, qtr) if seg.size >= MEDIAN_WIN and seg.size >= nd]
    m = _bin_means(segs, nd)
    if m.size < 5:
        raise ValueError(f'too few duration-long bins ({m.size}) to estimate the noise')
    sig = _robust_std(m)
    if calib_reps:
        rng = np.random.default_rng(20261215)
        w = _bin_means([1 + 1e-4 * rng.standard_normal(x.size) for _ in range(calib_reps) for x in segs], nd)
        sig *= (1e-4 / np.sqrt(nd)) / _robust_std(w)
    if not (np.isfinite(sig) and sig > 0):
        raise ValueError(f'noise estimate is not positive: {sig!r}')
    return float(sig)


def template_sums(valid, tmjd, P, t0, dur_h):
    """(S, n): sum of the injected shape and the count of valid cadences within the nominal duration
    (|dt| <= dur/2), over all events."""
    shape = transit_shape(tmjd, P, t0, dur_h)
    ph = ((tmjd - t0) / P + 0.5) % 1.0 - 0.5
    box = valid & np.isfinite(tmjd) & (np.abs(ph * P) <= dur_h / 48.0)
    return float(shape[box].sum()), int(box.sum())


def expected_mes(depth_ppm, flux, qtr, tmjd, P, t0, dur_h, valid=None, sigma_d=None):
    """Box-search statistic the injected signal of depth_ppm should give on this light curve."""
    check_params(P, t0, dur_h)
    if valid is None:
        valid = np.isfinite(flux) & np.isfinite(tmjd)
    nd = duration_cadences(dur_h)
    if sigma_d is None:
        sigma_d = binned_scatter(flux, valid, qtr, nd)
    S, n = template_sums(valid, tmjd, P, t0, dur_h)
    if n == 0:
        return 0.0
    return float(depth_ppm * 1e-6 * S / (sigma_d * np.sqrt(nd * n)))


def target_depth_ppm(flux, qtr, tmjd, P, t0, dur_h, mes, valid=None):
    """Depth (ppm) for which expected_mes() equals mes. Raises ValueError (never returns NaN) when the
    inputs are invalid, the noise cannot be estimated, or no valid cadence falls inside a transit."""
    check_params(P, t0, dur_h)
    if not (np.isfinite(mes) and mes > 0):
        raise ValueError(f'target MES must be finite and > 0, got {mes!r}')
    if valid is None:
        valid = np.isfinite(flux) & np.isfinite(tmjd)
    nd = duration_cadences(dur_h)
    sig = binned_scatter(flux, valid, qtr, nd)
    S, n = template_sums(valid, tmjd, P, t0, dur_h)
    if S <= 0:
        raise ValueError(f'no valid in-transit cadence for P={P} t0={t0} dur={dur_h} h')
    dep = 1e6 * mes * sig * np.sqrt(nd * n) / S
    if not (np.isfinite(dep) and dep > 0):
        raise ValueError(f'injection depth is not finite and positive: {dep!r}')
    return float(dep)
