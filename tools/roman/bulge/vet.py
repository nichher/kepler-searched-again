"""Vetting cuts for Roman bulge events. Every cut is applied identically to real events and to flipped-light-curve
events (the flipped event is vetted on the flipped light curves of the star and its neighbours), so the
flipped pass count is the false-alarm estimate for the real pass count. The numbers below are the cuts; the
docs (docs/roman_bulge.md) list the same values (MAI-2 job 19 finding 6: the pilot's prose and code differed).

Single events (one dip):
  snr          SES >= thr
  depth        0 < depth <= MAX_DEPTH (0.05; deeper dips in the bulge are almost all eclipsing binaries;
               a planet on an M dwarf can be deeper, so 'deep' events are kept in a separate EB list)
  npts         >= MIN_PTS (3) light-curve points inside the event window
  onepoint     the single most deficient point carries < ONEPOINT (0.6) of the in-event weighted deficit
  common       fraction of all stars in the cutout with SES > 3 within the event window
               <= max(3 x its median over the series, COMMON_FLOOR = 0.01)
  neighbour    no star within NB_RAD (3 px) shows a simultaneous dip (SES > 3) with a larger absolute flux loss
               (flux units, not fractions): the light loss would be the neighbour's
Periodic events (fold) add:
  ntr          >= 2 transits with data;   dominance: brightest single transit's SES <= DOMINANCE (0.8) x MES
  oddeven      |depth_odd - depth_even| / error <= 3;   secondary: SES at phase 0.5 <= 3
  dur/P        duration <= 0.1 x period
"""
import numpy as np

MAX_DEPTH = 0.05
MIN_PTS = 3
ONEPOINT = 0.6
COMMON_FLOOR = 0.01
NB_RAD = 3.0
DOMINANCE = 0.8


def window(t, tc, D):
    return np.abs(t - tc) <= D / 2


def ses_at(t, f, sig, beta, tc, D):
    m = window(t, tc, D) & np.isfinite(f) & np.isfinite(sig)
    if m.sum() == 0:
        return 0.0, 0.0, 0
    w = 1 / sig[m] ** 2
    dep = np.sum(w * (1 - f[m])) / w.sum()
    return float(dep * np.sqrt(w.sum()) / beta), float(dep), int(m.sum())


def common_fraction(t, F, S, betas, D, thr=3.0, flip=False):
    """Per time sample: fraction of stars whose box SES (duration D, centred there) exceeds thr.
    flip=True: computed on the flipped light curves 2 - F (for vetting flipped events)."""
    if flip:
        F = 2 - F
    frac = np.zeros(len(t))
    ok = np.isfinite(F).mean(1) > 0.5
    for j, tc in enumerate(t):
        m = window(t, tc, D)
        f, s = F[ok][:, m], S[ok][:, m]
        w = np.where(np.isfinite(f) & np.isfinite(s), 1 / np.where(np.isfinite(s), s, 1) ** 2, 0)
        dep = np.sum(w * np.nan_to_num(1 - f), 1) / np.maximum(w.sum(1), 1e-30)
        ses = dep * np.sqrt(w.sum(1)) / betas[ok]
        frac[j] = np.mean(ses > thr)
    return frac


def single_cuts(i, ev, t, F, S, betas, Fmed, xy, frac_by_D, thr, flip=False):
    """Failed cuts for star i's single event ev = dict(snr, t0, D, dep). F: (nstar, nframe) cleaned fluxes,
    S: sigmas. With flip=True all light curves are flipped (2 - f) before the neighbour test."""
    fails = []
    if ev['snr'] < thr:
        fails.append('snr')
    if not (0 < ev['dep'] <= MAX_DEPTH):
        fails.append('deep' if ev['dep'] > MAX_DEPTH else 'nodepth')
    f = 2 - F[i] if flip else F[i]
    m = window(t, ev['t0'], ev['D']) & np.isfinite(f) & np.isfinite(S[i])
    if m.sum() < MIN_PTS:
        fails.append('npts')
    else:
        w = 1 / S[i][m] ** 2
        c = w * (1 - f[m])
        if c.sum() > 0 and c.max() / c.sum() >= ONEPOINT:
            fails.append('onepoint')
    fr = frac_by_D[ev['D']]
    j = window(t, ev['t0'], ev['D'])
    if j.any() and fr[j].max() > max(3 * np.median(fr), COMMON_FLOOR):
        fails.append('common')
    d = np.hypot(xy[:, 0] - xy[i, 0], xy[:, 1] - xy[i, 1])
    loss_i = ev['dep'] * Fmed[i]
    for k in np.nonzero((d > 0) & (d < NB_RAD))[0]:
        fk = 2 - F[k] if flip else F[k]
        s, dep, n = ses_at(t, fk, S[k], betas[k], ev['t0'], ev['D'])
        if s > 3 and dep * Fmed[k] > loss_i:
            fails.append('neighbour')
            break
    return fails


def periodic_cuts(ev, t, f, sig, beta, thr):
    """ev: dict(mes, P, t0, D, dep, n_tr, ses_max_in). f/sig: this star's (possibly flipped) light curve."""
    fails = []
    if ev['mes'] < thr:
        fails.append('snr')
    if not (0 < ev.get('dep', 0) <= MAX_DEPTH):
        fails.append('deep' if ev.get('dep', 0) > MAX_DEPTH else 'nodepth')
    if ev.get('n_tr', 0) < 2:
        fails.append('ntr')
    if ev.get('ses_max_in', 0) > DOMINANCE * ev['mes']:
        fails.append('dominance')
    if ev['D'] / 24 > 0.1 * ev['P']:
        fails.append('dur/P')
    ph = ((t - ev['t0']) / ev['P'] + 0.5) % 1 - 0.5
    n = np.round((t - ev['t0']) / ev['P']).astype(int)
    intr = np.abs(ph * ev['P']) <= ev['D'] / 48
    ok = np.isfinite(f) & np.isfinite(sig)
    deps = []
    for par in (0, 1):
        m = intr & ok & (n % 2 == par)
        if m.sum():
            w = 1 / sig[m] ** 2
            deps.append((np.sum(w * (1 - f[m])) / w.sum(), beta / np.sqrt(w.sum())))
    if len(deps) == 2 and abs(deps[0][0] - deps[1][0]) / np.hypot(deps[0][1], deps[1][1]) > 3:
        fails.append('oddeven')
    sec = (np.abs(np.abs(ph) - 0.5) * ev['P'] <= ev['D'] / 48) & ok
    if sec.sum():
        w = 1 / sig[sec] ** 2
        if np.sum(w * (1 - f[sec])) / np.sqrt(w.sum()) / beta > 3:
            fails.append('secondary')
    return fails
