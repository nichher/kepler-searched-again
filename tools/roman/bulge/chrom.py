"""Chromaticity test with empirical (correlated) noise (MAI-2 job 19 finding 1).

The pilot (ts/an43.py) compared per-filter transit depths with a chi-square built from white per-frame errors:
frames inside one visit are correlated (shared zero point, PSF, pointing), visits have offsets, and the
in-transit points of one transit are all from one visit, so the errors were too small and the p-values far too
small (shifted-ephemeris controls gave |z| > 3 in 32% of cases instead of 0.3%).

Here:
  depth_err   per-filter depth error from the residual scatter of `n_in`-point means taken from the same
              light curve outside transit (time-averaging), i.e. it includes the correlation between
              consecutive frames; plus the error of the out-of-transit reference level
  chrom_test  chi-square of the per-filter depths about their weighted mean with those errors, then
              calibrated on control depths measured the same way at shifted (non-transit) ephemerides of the
              same star: (a) each filter's error is raised to at least the robust scatter of its control
              depths, (b) the reported p-value is the empirical fraction of controls whose chi-square is at
              least as large (+1 smoothing, so p >= 1/(n_ctrl+1)). The analytic p-value with the inflated
              errors is kept for reference but the empirical one is what counts.
"""
import numpy as np
from scipy import stats


def rsd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if x.size else np.nan


def depth_err(y_oot, n_in, groups=None, min_blocks=5):
    """Error of the mean of n_in consecutive in-transit points relative to the out-of-transit level, from the
    scatter of n_in-point block means of the out-of-transit points (consecutive in time, within one group)."""
    y_oot = np.asarray(y_oot, float)
    if groups is None:
        groups = np.zeros(len(y_oot), int)
    means = []
    for g in np.unique(groups):
        v = y_oot[(groups == g) & np.isfinite(y_oot)]
        nb = len(v) // max(n_in, 1)
        if nb >= 1:
            means.append(v[:nb * n_in].reshape(nb, n_in).mean(1) - np.median(v))
    means = np.concatenate(means) if means else np.array([])
    white = rsd(y_oot) / np.sqrt(max(n_in, 1))
    if len(means) >= min_blocks:
        e = max(rsd(means), white)
    else:
        e = white * 2.0  # too few blocks to measure correlation: conservative factor, flagged by the caller
    return float(np.hypot(e, rsd(y_oot) / np.sqrt(max(np.isfinite(y_oot).sum(), 1)))), len(means) >= min_blocks


def chi2_about_mean(d, e):
    d, e = np.asarray(d, float), np.asarray(e, float)
    w = 1 / e ** 2
    mu = np.sum(w * d) / w.sum()
    return float(np.sum(w * (d - mu) ** 2)), float(mu), float(1 / np.sqrt(w.sum()))


def chrom_test(dep, err, ctrl=None, min_ctrl=10):
    """dep, err: per-filter depth and error (same filter order everywhere). ctrl: (n_ctrl, n_filt) control depths
    (nan where a control had no data in that filter). Returns dict(chi2, dof, p_analytic, p_empirical, ...)."""
    dep, err = np.asarray(dep, float), np.asarray(err, float)
    out = dict(n_filt=int(len(dep)))
    if len(dep) < 2:
        return out
    e = err.copy()
    calibrated = False
    if ctrl is not None and len(ctrl) >= min_ctrl:
        ctrl = np.asarray(ctrl, float)
        sc = np.array([rsd(ctrl[:, j]) for j in range(ctrl.shape[1])])
        e = np.where(np.isfinite(sc), np.maximum(e, sc), e)
        calibrated = True
    chi, mu, emu = chi2_about_mean(dep, e)
    out.update(chi2=chi, dof=len(dep) - 1, mean=mu, mean_err=emu, err_used=e.tolist(),
               p_analytic=float(stats.chi2.sf(chi, len(dep) - 1)), calibrated=calibrated)
    if calibrated:
        cc = []
        for row in ctrl:
            m = np.isfinite(row)
            if m.sum() == len(dep):
                cc.append(chi2_about_mean(row, e)[0])
        if len(cc) >= min_ctrl:
            cc = np.array(cc)
            out.update(p_empirical=float((1 + np.sum(cc >= chi)) / (1 + len(cc))), n_ctrl=int(len(cc)))
    return out
