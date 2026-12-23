#!/usr/bin/env python3
"""Vet periodic detections (pilot_report.py candidates.csv) on the Kepler light curves: a small
Robovetter-like set of tests, one plot and one metrics row per candidate.

Usage: vet_periodic.py CANDIDATES.csv --outdir DIR [--cache lc_cache] [--top N] [--min-events 3]
Input columns: kic, period_d, epoch_mjd, duration_h (others are carried through).

Per candidate (PDCSAP, quality == 0, each quarter detrended by a running median that skips the
transits; window max(1 d, 4 x duration)):
  depth_ppm, snr        box depth in the transit window; error from the scatter of out-of-transit
                        means over windows of the transit's length (white + red noise)
  odd_even_sig          |depth(odd) - depth(even)| / error (same floor): an EB at twice the period
  odd_even_sig_emp, odd_even_dof_emp, odd_even_p_emp, odd_n, even_n   v2.5/v2.6: the same contrast with each class's
                        error from its own scatter; v2.6 judges it as a Welch t (Welch-Satterthwaite dof) by its
                        two-sided p-value against the 3-sigma normal tail (0.0027); a class with < 2 events -> NaN,
                        and the scaled odd_even_sig decides
  sec_depth_ppm, sec_sig, sec_phase   deepest box dip at phases 0.1-0.9 (secondary eclipse)
  occ_max_frac          v2.5: largest planetary occultation / transit depth for this P and duration (albedo 1 +
                        no-redistribution dayside thermal, capped at 0.1); a secondary at phase 0.5 no deeper than it
                        only warns (secondary-occultation)
  sec_sig_scan          v2.5: the secondary's significance against the other phases of the scan (median, MAD); a
                        secondary > 20 % of the depth at raw sec_sig >= 3, sec_sig_scan >= sec_scan_cut (>= 4, grows
                        with the number of scan windows) and >= 1.5 sigma in both mission halves (sec_half_min) fails
                        (secondary-local); a TTV rescue needs >= 9 consecutive covered transits; a slightly wrong period
                        (linear timing drift) can also earn inconsistent-depths-ttv (the transit is real either way)
  chi2_p_ttv, ttv_coh_p, ttv_rms_min   v2.5, only where chi2_p_clip fails: the depth test with each transit at its
                        own smoothed time (TTVs), the lag-1 correlation p of the timing shifts and their rms
                        (minutes); both passing turns inconsistent-depths into a warning (inconsistent-depths-ttv)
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
v2.4: the secondary scan skips windows touching the primary; snr_clip >= min_snr in every mode; cen_sig and
cen_offset_pix are combined on the sky per quarter (WCS of the aperture image), the detector-frame values kept as
cen_sig_det / cen_offset_pix_det.
v2.4 Code Router review (2026-12-17): sap_ratio is judged against crowd_intr, the mean CROWDSAP over the in-transit
cadences (as the SAP depth is), falling back to the median crowdsap; CROWDSAP <= 0 makes the SAP test indeterminate
(warn sap-pdc-indeterminate) and the quarter unusable for the centroid offset; a per-quarter offset fitted from one
quarter only warns (centroid-one-quarter); no WCS in any quarter is named (no-wcs); the cen_sig >= 5 centroid-check
warning applies in the pooled branch too; aperture WCS read from CDi_j or CDELT x PC; the verdict uses full-precision
values and rows are rounded only when written (round_row).
Centroid rule (2026-12-17, after the scorecard, held-out and inverted false-alarm checks): the pooled detector-frame
shift and offset (cen_sig_det, cen_offset_pix_det, now CROWDSAP-scaled) decide unless the star's pixel axes change
orientation between quarters (cen_mirrored, module 13), where the per-quarter sky fit decides; a fail-level sky offset
the pooled rule does not confirm warns (centroid-sky-offset); centroid-disagree only on mirrored stars.
Orientation is judged on the parity and rotation angle (spread > 10 degrees) of the quarters holding transits; a
transit quarter without WCS makes it unknown (centroid-orientation-unknown); a mirrored star's sky fit decides only with
>= 2 fit quarters, and a pooled veto its sky fit does not confirm warns (centroid-pooled-offset); the pooled offset is
CROWDSAP-scaled only for 0 < CROWDSAP < 1 (raw kept as cen_offset_pix_raw); the cen_sig >= 5 warning needs > 0.5 px.
Verdict `pass` = snr >= 7, snr_clip >= 7 (v2.4), n_tr >= min_events, odd_even_sig < 3, not (sec_sig >= 5 and sec_depth > 0.03 depth)
(v2.5: raw sec_sig; v2.4 divided it by sqrt(max(1, null_chi2red)); odd_even_sig_emp, the per-class scatter, v2.5), chi2_p_clip > 1e-3, max_frac < 0.5, 0.5 < sap_ratio / crowd_intr < 2, not (cen_sig >= 3
and cen_offset_pix > 3), 0 < depth < 50,000 ppm. v2.5: a secondary at phase 0.5 within occ_max_frac only warns
(secondary-occultation); a > 20 % secondary standing out of its own phase scan fails (secondary-local); inconsistent
depths that become consistent at TTV-shifted times with coherent shifts only warn (inconsistent-depths-ttv).
v2.6 (MAI-2 review of v2.5): secondary 'gated' (default): the raw sec_sig counts only when the secondary is confirmed
(sec_sig_scan >= sec_scan_cut, or sec_half_min >= 3 in both mission halves), else sec_sig / sqrt(scale) as v2.4;
odd/even by the Welch t p-value (odd_even_p_emp < 0.0027), falling back to odd_even_sig where the per-class value is
NaN; --kbonus kb-secondary uses the --sec-mode significance.
v2.6.1 (OpenRouter code-router + DeepSeek review of v2.6): sec_half_min is in empirical noise units (each half's box
significance at the secondary's phase against the other phases of that half's scan, (stat - median) / MAD), not the white-noise
error; where neither confirmation (sec_sig_scan, sec_half_min) can be computed a secondary > 20 % of the transit is judged
raw (the v2.5 rule) and the row warns 'secondary-unconfirmable'; the global SEC_SCAN_CUT replaces a missing sec_scan_cut; a
missing odd_even_p_emp is recomputed from odd_even_sig_emp and odd_even_dof_emp (v2.5 rows without dof: |t| >= 3); a parity
class with < 2 events warns 'odd-even-untested'; welch_dof / two_sided_p return NaN for NaN, zero or infinite inputs; round_row
keeps every verdict-relevant value on its side of its threshold.
v2.6.2 (autovet loop, patches #4 and #15; verdict-only, no new metric columns): a secondary with sec_sig >= 10 fails from 1 % of the
transit depth (was 3 %; the occultation exemption still applies); wing_frac > 0.4 and wing_sig > 10 fails 'wide-dip-strong' (the
looser wide-dip stays a warning). Held-out main01+02: 0 of 207 confirmed planets change verdict.
v2.6.3 (research idea #1, duration vs stellar density): with a DR25 stellar table (--stellar, default auto) the detected
duration is compared with the longest transit the star allows at the detected period: a central transit (b = 0, chord 1+k
from the depth) of a circular orbit around the star's ~2-sigma LOW density (M - 2 sigma, R + 2 sigma, independent; tabulated
density as the fallback), times an eccentricity allowance sqrt((1+e)/(1-e)) at e = 0.2 (stellar_density.t14_max). dur_ratio =
duration_h / that maximum; > 2.0 fails 'duration-density', > 1.5 warns; a star without usable parameters warns
'density-unknown'. New columns dens_status, dens_src, dens_rho, dens_rho_lo, dens_t14max_h, dur_ratio; the verdict reads only
dur_ratio / dens_status, so rows without them (older metrics, --stellar none, --kbonus background sources) are unchanged.
v2.6.4 (event-robust secondary; a KBonus background-source candidate): the secondary scan is repeated with the
sec_drop_k(n) = min(3, max(1, n // 15)) events of strongest dip dropped from each phase window (never fewer than 2 events left);
the robust significances are put on the raw scale by the shift of the two scans' medians. New columns sec_sig_rob,
sec_depth_rob_ppm, sec_phase_rob, sec_sig_scan_rob, sec_half_min_rob, sec_kdrop (robust scan's own best phase). A
secondary-family fail (secondary, secondary-local, kb-secondary) is released (warn 'secondary-event-driven') only if the
drop removes most of it (sec_sig_rob <= 0.6 x sec_sig), the row has >= 10 transits, and the same tests on the robust columns pass; otherwise it stands. The robust view never adds a fail; rows without the columns and
--sec-robust off are judged as v2.6.3.
Each failed test is named in `fails`; `warn` =
centroid-check when cen_sig >= 3 and 1 < cen_offset_pix <= 3, or cen_sig >= 5 at any offset (v2.4; look at a
difference image); wide-dip when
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
v2.3 (review fixes, same cutoffs): the half / season / phase-0.5 checks use the transits kept by the clip
(half_z_all, season_p_all: unclipped); each transit's season is the quarter of its own cadences (two-quarter
transits left out); the phase-0.5 box is clipped like the transit and fails only with >= max(3, min_events)
windows there and no single window holding half its signal (ph05_n, ph05_nclip, ph05_share; else warn
ph05-sparse); checks that could not be computed are named in warn (no-ph05, no-season, no-half); zero or
non-finite noise gives no-data. Cutoffs: --phase05-min-frac, --phase05-min-sigma, --half-min-z,
--season-max-p, --season-min-frac (defaults as v2.2); version and settings in metrics.csv column vet_cfg.
v2.6.5 (fast-varying stars): a row with search MES >= 20 and >= 8 dips that fails the S/N test gets a second S/N after sine
removal and AR whitening (snr_w; snr_w_drop1 without the strongest dip; snr_w_null = the rms it was calibrated with). Both
>= --min-snr lift 'snr' / 'snr-clipped' (warning snr-whitened); every other test still applies. Rows it does not reach are
unchanged. (Before this change the merge of #36 + #37 was sometimes called v2.6.5; its rows say v2.6.4.)
"""
import argparse, csv, math, os, sys
import numpy as np
from astropy.io import fits
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vet_events import fetch, BKJD_TO_MJD, CAD  # noqa: E402
import stellar_density as sd  # noqa: E402
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402


def load_lc(files):
    cols = {k: [] for k in ('t', 'pdc', 'sap', 'q', 'qt', 'cx', 'cy', 'crowd', 'cd11', 'cd12', 'cd21', 'cd22')}
    for f in files:
        with fits.open(f) as h:
            d = h[1].data; qn = h[0].header.get('QUARTER', -1)
            cw = h[1].header.get('CROWDSAP')         # 0 is a valid value; a missing keyword or empty string is NaN
            try:
                cwf = float(cw) if cw is not None and str(cw).strip() != '' else np.nan
            except (TypeError, ValueError):
                cwf = np.nan
            cols['crowd'].append(np.full(len(d), cwf))
            t = np.asarray(d['TIME'], float) + BKJD_TO_MJD
            for k, c in (('pdc', 'PDCSAP_FLUX'), ('sap', 'SAP_FLUX')):
                x = np.asarray(d[c], float); m = np.nanmedian(x); cols[k].append(x / m if m else x)
            for k, c in (('cx', 'MOM_CENTR1'), ('cy', 'MOM_CENTR2')):
                cols[k].append(np.asarray(d[c], float) if c in d.columns.names else np.full(t.size, np.nan))
            cols['t'].append(t); cols['q'].append(np.asarray(d['SAP_QUALITY'], int)); cols['qt'].append(np.full(t.size, qn))
            # v2.4: this quarter's pixel -> sky matrix (deg per pixel; CD_ij = CDELT_i PC_ij) from the aperture
            # image's WCS, so centroid shifts can be combined on the sky (each quarter's own CD matrix; module 13 mirrors between seasons)
            cd = [np.nan] * 4
            try:
                a = h[2].header
                if all(k in a for k in ('CD1_1', 'CD1_2', 'CD2_1', 'CD2_2')):        # CDi_j form (Code Router review, S3)
                    cd = [a['CD1_1'], a['CD1_2'], a['CD2_1'], a['CD2_2']]
                else:
                    cd = [a['CDELT1'] * a['PC1_1'], a['CDELT1'] * a['PC1_2'], a['CDELT2'] * a['PC2_1'], a['CDELT2'] * a['PC2_2']]
            except (IndexError, KeyError, TypeError):
                pass
            for k, v in zip(('cd11', 'cd12', 'cd21', 'cd22'), cd):
                cols[k].append(np.full(t.size, float(v)))
    return transform_lc({k: np.concatenate(v) for k, v in cols.items()}, os.environ.get('VET_TRANSFORM', ''))


def transform_lc(lc, how):
    """False-alarm stages vet the light curve the search saw (VET_TRANSFORM, set by vet_live.sh per stage):
    'invert': flux reflected about each quarter's median (export_tps.py KR_INVERT=1; flux is already divided by
    the quarter median, so x -> 2 - x); 'scramble': quarters Q1-Q16 moved by year into the slot of the
    same-season quarter (tools/season_scramble.py, as export_tps.py KR_SCRAMBLE=1): each slot keeps its own
    times, takes the source quarter's other columns in order, truncated or padded (padding flagged bad)."""
    if not how:
        return lc
    if how == 'invert':
        out = dict(lc)
        for k in ('pdc', 'sap'):
            out[k] = 2.0 - lc[k]
        return out
    if how != 'scramble':
        raise ValueError(f'VET_TRANSFORM must be invert or scramble, got {how!r}')
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from season_scramble import dest_quarter
    qt = lc['qt']
    parts = {k: [] for k in lc}
    for q in np.unique(qt):
        slot = np.flatnonzero(qt == q)
        if not 1 <= q <= 16:
            for k in lc:
                parts[k].append(lc[k][slot])
            continue
        src = np.flatnonzero(qt == dest_quarter(q))
        if src.size == 0:
            continue
        n = slot.size
        for k in lc:
            if k in ('t', 'qt'):
                parts[k].append(lc[k][slot])
                continue
            v = lc[k][src][:n]
            if v.size < n:
                pad = np.full(n - v.size, 1 if k == 'q' else np.nan, dtype=v.dtype if k == 'q' else float)
                v = np.concatenate([v.astype(pad.dtype) if k != 'q' else v, pad])
            parts[k].append(v)
    out = {k: np.concatenate(v) for k, v in parts.items()}
    o = np.argsort(out['t'], kind='stable')
    return {k: v[o] for k, v in out.items()}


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


NOISE_CONTIG = os.environ.get('VET_NOISE_CONTIG', '1') != '0'   # v2.5: windows only within contiguous runs


def noise_per_window(res, oot, n, seg=None):
    """error of the mean of n consecutive cadences: max(white/sqrt(n), scatter of n-cadence means). v2.5: with seg
    (a run id per cadence: a new run after a gap or a quarter edge) the n-cadence windows are formed inside runs of
    contiguous usable cadences only, never across a gap (MAI-2 review 6)"""
    sel = oot & np.isfinite(res)
    v = res[sel]
    if v.size < 10 * max(n, 1):
        return np.nan
    white = 1.4826 * np.median(np.abs(v - np.median(v))) / math.sqrt(max(n, 1))
    if seg is not None and NOISE_CONTIG and n > 1:
        idx = np.flatnonzero(sel); sg = seg[idx]
        # a run of usable cadences: same segment and consecutive indices (a masked cadence breaks the run)
        brk = np.r_[True, (np.diff(idx) != 1) | (np.diff(sg) != 0)]
        rid = np.cumsum(brk)
        pos = np.arange(idx.size) - np.flatnonzero(brk)[rid - 1]          # position inside its run
        full = (pos // n) * n + n <= np.bincount(rid)[rid]                # inside a complete window
        key = rid * 1000000 + pos // n
        _, inv = np.unique(key[full], return_inverse=True)
        if inv.size < 10 * n:
            return white
        means = np.bincount(inv, v[full]) / np.bincount(inv)
        red = 1.4826 * np.median(np.abs(means - np.median(means)))
        return max(white, red)
    k = v.size // max(n, 1)
    means = v[:k * n].reshape(k, n).mean(1) if n > 1 else v
    red = 1.4826 * np.median(np.abs(means - np.median(means)))
    return max(white, red)


WSNR_MIN_MES = 20.0     # whitened S/N fallback only for rows whose search MES is at least this ...
WSNR_MIN_EVENTS = 8     # ... and with this many dips (3-5 dips: glitches in upside-down light curves passed)


def remove_sines(t, y, use, nmax=60, amin=4.5):
    """y (one quarter) minus up to nmax sinusoids, found and fitted on the cadences `use` only (never on the dips)"""
    r = y.copy(); tt = t - t.mean(); span = np.ptp(t); L = 2 ** int(math.ceil(math.log2(8 * span / CAD)))
    i = np.round((t - t.min()) / CAD).astype(int); fr = np.fft.rfftfreq(L, CAD)
    ff = []; tu = tt[use]
    if use.sum() < 200: return r
    def fit(fs, target):
        A = np.column_stack([np.ones(tu.size)] + [g(2 * np.pi * f * tu) for f in fs for g in (np.cos, np.sin)])
        c = np.linalg.lstsq(A, target, rcond=None)[0]
        return A @ c, c
    for _ in range(nmax):
        z = np.zeros(L); z[i[use]] = r[use] - np.mean(r[use]); p = np.abs(np.fft.rfft(z)); p[fr < 1.5 / span] = 0
        j = int(np.argmax(p))
        if p[j] < amin * np.sqrt(np.median(p ** 2) / math.log(2)): break
        f = fr[j]; h = fr[1]                                # refine: 3 zooms on the Fourier power
        for _z in range(3):
            g = f + h * np.linspace(-1, 1, 5); g = g[g > 0]
            pw = [np.abs(np.sum((r[use] - np.mean(r[use])) * np.exp(-2j * np.pi * q * tu))) for q in g]
            f = g[int(np.argmax(pw))]; h /= 2.5
        ff.append(f); m, c = fit([f], r[use])
        r = r - (c[0] + c[1] * np.cos(2 * np.pi * f * tt) + c[2] * np.sin(2 * np.pi * f * tt))
    if ff:                                                  # joint amplitudes at the end
        m, c = fit(ff, y[use]); r = y - c[0]
        for k, f in enumerate(ff): r = r - c[1 + 2 * k] * np.cos(2 * np.pi * f * tt) - c[2 + 2 * k] * np.sin(2 * np.pi * f * tt)
    return r


def _whiten(t, res0, qt, i, n, out, nar):
    """sine-cleaned scaled series, noise per cadence, AR(nar) coefficients and good cadences; everything fitted on ~out"""
    from scipy.linalg import solve_toeplitz
    ok = np.isfinite(res0); res = res0.copy()
    for q in np.unique(qt):
        m = (qt == q) & ok
        if m.sum() > 200: res[m] = remove_sines(t[m], res[m], ~out[m])
    y = np.zeros(n); g = np.zeros(n, bool); oot = np.zeros(n, bool); s = np.full(n, 1.0)
    for q in np.unique(qt):
        m = (qt == q) & ok & ~out
        if m.sum() < 5 * nar: ok = ok & (qt != q); continue
        s[i[qt == q]] = max(1.4826 * np.median(np.abs(res[m] - np.median(res[m]))), 1e-12)
    y[i[ok]] = res[ok] / s[i[ok]]; g[i[ok]] = True; oot[i[ok & ~out]] = True
    if oot.sum() < 20 * nar: return None
    L = 2 ** int(math.ceil(math.log2(2 * n))); yo = np.where(oot, np.clip(y, -5, 5), 0.0)
    ac = lambda v: np.fft.irfft(np.abs(np.fft.rfft(v, L)) ** 2, L)[:nar + 1]
    r = ac(yo) / np.maximum(ac(oot.astype(float)), 1.0); r[0] *= 1.0001
    return y, s, solve_toeplitz(r[:-1], r[1:]), g


def whitened_snr(t, res, qt, ph, epn, mask, P, dur, nar=96, nnull=8):
    """(snr_w, snr_w_drop1, null_rms): S/N of the box after sine removal and AR whitening, for a star that varies within hours.
    snr_w_drop1: without the strongest event. The error is the rms of the same box at up to nnull empty phases, and each empty
    window is first cut out of the sine fit and the noise model exactly as the dip is: the sines are extrapolated across the
    dip, so windows left in the fit are too quiet (review 2026-12-23: rms 2.0 at dip-free phases instead of 1)."""
    from scipy.signal import lfilter
    i = np.r_[0, np.cumsum(np.maximum(1, np.round(np.diff(t) / CAD))).astype(int)]; n = int(i[-1]) + 1
    pp = np.zeros(n); pp[i] = ph; ev = np.full(n, -10 ** 9); ev[i] = epn
    def z(w, sel, use):
        y, s, a, _ = w; F = lambda v: lfilter(np.r_[1.0, -a], [1.0], v)
        fb = F(np.where(sel & use, -1.0 / s, 0.0)); fy = F(np.where(use, y, 0.0)); p = np.sum(fb ** 2)
        return float(np.sum(fb * fy) / math.sqrt(p)) if p > 0 else np.nan
    w = _whiten(t, res, qt, i, n, mask, nar)
    if w is None: return np.nan, np.nan, np.nan
    g = w[3]; full = g & (np.abs(pp) < 0.5 * dur); base = z(w, full, g)
    best, nb = -np.inf, None; y, s, a, _ = w; F = lambda v: lfilter(np.r_[1.0, -a], [1.0], v); fy = F(np.where(g, y, 0.0))
    for e in np.unique(ev[full]):
        m = np.flatnonzero(full & (ev == e)); lo, hi = m[0], min(n, m[-1] + nar + 1); b = np.zeros(hi - lo); b[m - lo] = -1.0 / s[m]; fb = F(b)
        v = float(np.sum(fb * fy[lo:hi]) / math.sqrt(np.sum(fb ** 2)))
        if v > best: best, nb = v, e
    if nb is None: return np.nan, np.nan, np.nan
    d1 = z(w, full & (ev != nb), g & ~(full & (ev == nb)))
    k = min(nnull, int((P - 4 * dur) / (0.75 * dur)) + 1) if P > 4 * dur else 0
    if k < 3: return np.nan, np.nan, np.nan
    fs = np.linspace(2 * dur, P - 2 * dur, k); per = max(1, int(0.05 * P / dur)); nz = []
    for b0 in range(int(math.ceil(k / per))):
        grp = fs[b0::int(math.ceil(k / per))]                       # windows far apart share one refit (<= 10 % of the orbit cut)
        d_ = [np.abs((ph - f + 0.5 * P) % P - 0.5 * P) for f in grp]
        out = mask | np.any([x < dur for x in d_], axis=0)
        wk = _whiten(t, res, qt, i, n, out, nar)
        if wk is None: continue
        tr = np.zeros(n, bool); tr[i] = mask
        for x in d_:
            xx = np.full(n, np.inf); xx[i] = x; v = z(wk, wk[3] & (xx < 0.5 * dur), wk[3] & ~tr)
            if np.isfinite(v): nz.append(v)
    c = max(1.0, math.sqrt(np.mean(np.square(nz)))) if len(nz) >= 3 else np.nan
    return base / c, d1 / c, c


NULL_PHASES = (0.2, 0.35, 0.65, 0.8)
CEN_NULL_PHASES = (0.17, 0.29, 0.41, 0.59, 0.71, 0.83)     # centroid null epochs (v2.4)


def load_siblings(path):
    """--siblings CSV -> {kic: [(pass, period_d, epoch_mjd, duration_d), ...]}. The search's detections of each star
    (kr_search tce lines as candidate rows: kic, pass, period_d, epoch_mjd, duration_h); rows without a usable
    pass or ephemeris are skipped. (2026-12-19: on a background source a pass-2 planet was vetted with the pass-1 planet's
    transits still in the light curve; the search had masked them, the vetter did not.)"""
    sib = {}
    for r in csv.DictReader(open(path)):
        try:
            e = (int(r['pass']), float(r['period_d']), float(r['epoch_mjd']), float(r['duration_h']) / 24)
            k = str(int(float(r['kic'])))
        except (ValueError, KeyError, TypeError):
            continue
        if all(np.isfinite(e[1:])) and e[1] > 0 and e[3] > 0:
            sib.setdefault(k, []).append(e)
    return sib


def sibling_others(sib, c):
    """The 'others' (period_d, epoch_mjd, duration_d) of candidate row c from load_siblings: its star's detections in
    passes before c's own pass (the search masked those before it found c), de-duplicated. A row without a pass
    column (or pass <= 1) gets none. other_mask still skips entries at c's period or 2x, 1/2x, 3x, 1/3x of it."""
    try:
        ps = int(c['pass']); k = str(int(float(c['kic'])))
    except (ValueError, KeyError, TypeError):
        return ()
    out = []
    for (p, P, ep, d) in sib.get(k, ()):
        if p < ps and (P, ep, d) not in out:
            out.append((P, ep, d))
    return tuple(out)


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


def event_depths(res, ph, epn, dur, nin, sig1, qt=None):
    """(transit number, depth, error, quarter) per transit with >= 50 % of its cadences; quarter = the quarter
    of the cadences that made the depth, -1 if they come from two quarters (or qt is not given)"""
    intr = np.abs(ph) < 0.5 * dur
    tr = []
    for n in np.unique(epn[intr]):
        m = intr & (epn == n)
        if m.sum() >= 0.5 * nin:
            d, k = box(res, m)
            if k < 0.5 * nin:              # window present but its cadences are NaN after detrending
                continue
            qs = np.unique(qt[m & np.isfinite(res)]) if qt is not None else ()
            tr.append((n, d, sig1 * math.sqrt(nin / k), int(qs[0]) if len(qs) == 1 else -1))
    return tr


def event_shifts(res, ph, epn, ns, dur, nin, smax):
    """per transit n in ns: the time shift (days, |s| <= smax, steps of one cadence) whose box of one duration is
    deepest; NaN where no shift leaves >= 50 % of the window's cadences (v2.5 TTV-aware depth test)"""
    m_ = int(math.floor(smax / CAD + 1e-9))
    grid = np.arange(-m_, m_ + 1) * CAD                    # symmetric, includes 0 (review: DeepSeek 6, Code Router 11)
    out = np.full(len(ns), np.nan)
    for i, n in enumerate(ns):
        sel = (epn == n) & (np.abs(ph) < 0.5 * dur + smax + 1e-9) & np.isfinite(res)
        pp, rr = ph[sel], res[sel]
        best = -np.inf
        for s in grid:
            m = np.abs(pp - s) < 0.5 * dur
            k = int(m.sum())
            if k >= 0.5 * nin:
                dd = -rr[m].mean() * math.sqrt(k)          # significance, so a half-covered window does not win on noise
                if dd > best:
                    best, out[i] = dd, s
    return out


def loo_median(ns, x, h=3):
    """for each transit, the median of the finite x of the OTHER transits within +-h transit numbers (leave-one-out:
    a transit is never measured at a time chosen from its own residuals); NaN where no neighbour has one"""
    y = np.full(len(x), np.nan)
    for i in range(len(x)):
        sel = (np.abs(ns - ns[i]) <= h) & (np.arange(len(x)) != i) & np.isfinite(x)
        if sel.any(): y[i] = np.median(x[sel])
    return y


SEC_DROP_MAX = 3          # v2.6.4: at most this many events dropped per secondary-scan window
SEC_DROP_PER = 15         # v2.6.4: one dropped event per this many events in the window (at least 1, at most SEC_DROP_MAX)


def sec_drop_k(n_ev):
    """v2.6.4: events dropped from a secondary-scan window holding n_ev events: min(3, max(1, n_ev // 15)), never
    leaving fewer than 2 events (0 for windows with < 3 events)"""
    k = min(SEC_DROP_MAX, max(1, n_ev // SEC_DROP_PER))
    return max(0, min(k, n_ev - 2))


def sec_scan_robust(res, t, ep, P, dur, nin, sig1, hlo, p0s):
    """v2.6.4 event-robust secondary scan. For each phase window p0 (the same windows as the raw scan), the per-event
    (orbit) sums of the residuals are formed and the sec_drop_k(n) events with the largest dip (sum of -res over the
    event's in-window cadences, i.e. their pull on the window mean) are dropped; the box depth and significance are then
    computed on the remaining cadences, also in each mission half. Returns rows (p0, sig, depth, sig_half1, sig_half2,
    kdrop). A secondary eclipse is in every event and loses ~k / n of its signal; a dip made by 1-3 bad events (a
    glitch, a detrending edge, single-event junk in KBonus PSF photometry) is gone."""
    phase = ((t - ep) / P) % 1.0
    cyc = np.floor((t - ep) / P).astype(np.int64)
    fin = np.isfinite(res)
    rows = []
    for p0 in p0s:
        m = (np.abs(((phase - p0 + 0.5) % 1) - 0.5) < 0.5 * dur / P) & fin
        if m.sum() < nin:
            continue
        ev = cyc[m]; v = res[m]
        u, inv = np.unique(ev, return_inverse=True)
        s = np.bincount(inv, v); kk = sec_drop_k(u.size)
        keep = np.ones(m.sum(), bool)
        if kk > 0:
            dip = -s
            top = np.argsort(dip)[::-1][:kk]
            top = top[dip[top] > 0]                  # only events that pull the window down
            keep = ~np.isin(inv, top)
        k = int(keep.sum())
        if k < nin:
            continue
        dd = -float(np.mean(v[keep])); es = sig1 * math.sqrt(nin / k)
        hrow = []
        for hm in (hlo[m], ~hlo[m]):
            kh = int((keep & hm).sum())
            hrow.append(-float(np.mean(v[keep & hm])) / (sig1 * math.sqrt(nin / kh)) if kh >= nin else np.nan)
        rows.append((p0, dd / es, dd, hrow[0], hrow[1], kk))
    return rows


def chi2_wm(d, w):
    dm = np.sum(w * d) / np.sum(w)
    return float(np.sum(w * (d - dm) ** 2)), len(d) - 1


def window_cov(cols, sel, nin, t, min_windows=30, max_cond=1e4, return_windows=False):
    """Covariance of n-cadence means of the columns (rows of `cols`), from windows formed only inside contiguous runs
    of `sel` cadences (a time gap > 1.5 cadences ends a run), so no window bridges a gap or a quarter edge
    (v2.4, review finding 2). None when fewer than min_windows windows exist (the caller treats that as indeterminate)."""
    idx = np.flatnonzero(sel)
    if idx.size < nin * min_windows:
        return None
    br = np.flatnonzero(np.diff(t[idx]) > 1.5 * CAD) + 1
    means, wins = [], []
    for r, run in enumerate(np.split(idx, br)):
        for j in range(run.size // nin):
            w = run[j * nin:(j + 1) * nin]
            means.append([c[w].mean() for c in cols]); wins.append((r, w))
    if return_windows:                         # test-only: returns before the min-window count and conditioning checks below
        return wins
    if len(means) < min_windows:
        return None
    C = np.cov(np.array(means).T, ddof=1)
    # a near-singular estimate (few windows for 3 parameters, a constant column) is unusable (review of cd6a7df)
    if not np.all(np.isfinite(C)) or np.any(np.diag(C) <= 0):
        return None
    dn = 1 / np.sqrt(np.diag(C))                    # judge the conditioning on the correlation matrix: the columns
    if np.linalg.cond(C * np.outer(dn, dn)) > max_cond:   # differ in scale by orders of magnitude
        return None
    return C


def _cd_ok(cd):
    """one validity rule for a quarter's pixel -> sky matrix, shared by the sky fit and the orientation test"""
    return bool(np.all(np.isfinite(cd)) and np.linalg.cond(cd) < 1e3)


def _orientation(cds):
    """1 when the pixel -> sky matrices of the quarters that hold transits do not share one orientation (parity differs,
    as module 13 mirrors its axes between seasons, or the rotation angles spread over more than 10 degrees): only then
    can a real sky offset cancel in the mission-average detector-frame shift; 0 otherwise (Code Router review of the
    rule: compare parity and the rotation factor, not a matrix norm)."""
    good = [c for c in cds if _cd_ok(c)]
    if len(good) < 2:
        return 0
    par = [np.sign(np.linalg.det(c)) for c in good]
    if len(set(par)) > 1:
        return 1
    ang = []
    for c in good:
        u, _, vt = np.linalg.svd(c)
        r = u @ vt                                            # the rotation (or reflection) factor
        ang.append(math.degrees(math.atan2(r[1, 0], r[0, 0])))
    rel = [(a - ang[0] + 180) % 360 - 180 for a in ang]
    spread = max(rel) - min(rel)
    return int(spread > 10.0)


def centroid_on_sky(lc, t, qt, mask, intr, oot, win, nin, res, depth_ref=None, fix_dq=None):
    """Per quarter: the in-transit centroid shift s_q (pixels, MOM_CENTR1/2) and transit depth d_q, with their joint
    covariance from out-of-transit n-cadence means inside contiguous runs. Then (v2.4, MAI-2 review):
    - s_q is rotated to the sky with the quarter's pixel -> sky matrix, covariance CD C CD^T (off-diagonal kept);
    - the source offset o (sky, deg) is fitted to s_q = d_q * o over the quarters (generalised least squares with the
      depth error propagated, iterated), so a quarter whose depth is diluted differently does not bias o;
    - the shift is also combined in detector coordinates without rotation: a shift that is coherent there but
      cancels on the sky is a detector-frame effect (detector-centroid warning).
    Returns a dict, or None when no quarter has the WCS (the old detector-frame values then stand)."""
    if not all(k in lc for k in ('cd11', 'cd12', 'cd21', 'cd22')):
        return None
    det_A = np.zeros((2, 2)); det_b = np.zeros(2)
    sky_A = np.zeros((2, 2)); sky_b = np.zeros(2)
    quarters, nq_wcs, nq_short = [], 0, 0
    cds_seen = []; orient_unknown = False
    rx = lc['cx'] - detrend(t, lc['cx'], qt, mask, win); ry = lc['cy'] - detrend(t, lc['cy'], qt, mask, win)
    for q in np.unique(qt):
        sel = qt == q
        cd = np.array([[lc['cd11'][sel][0], lc['cd12'][sel][0]], [lc['cd21'][sel][0], lc['cd22'][sel][0]]])
        # in-transit cadences that enter the pooled shift: either centroid axis finite (the pooled mean is per axis)
        pooled_in = (intr & sel & (np.isfinite(rx) | np.isfinite(ry))).any()
        if not _cd_ok(cd):
            if pooled_in:
                orient_unknown = True            # a quarter in the pooled shift whose orientation is unknown
            continue
        nq_wcs += 1
        fin = np.isfinite(rx) & np.isfinite(ry) & np.isfinite(res)
        it = intr & sel & fin
        k = int(it.sum())
        if pooled_in:
            cds_seen.append(cd)                  # a quarter whose in-transit cadences enter the pooled shift
        C3 = window_cov((rx, ry, res), oot & sel & fin, nin, t)
        if k == 0 or C3 is None:
            nq_short += int(k > 0)
            continue
        sd = np.array([rx[it].mean(), ry[it].mean()]); dq = float(-res[it].mean())
        Cs = C3[:2, :2] * nin / k; vd = float(C3[2, 2]) * nin / k
        cds_pix = C3[:2, 2] * nin / k * -1.0     # Cov(s, d): d is minus the residual mean
        # the flux-weighted centroid (MOM_CENTR, same aperture as SAP) moves by the fractional dip of the WHOLE aperture,
        # which is CROWDSAP x the PDC depth: scale the PDC depth so the fitted offset is the source's, not CROWDSAP x it
        # (DeepSeek audit 2026-12-17). Missing or non-positive CROWDSAP -> 1.
        cq = lc['crowd'][sel] if 'crowd' in lc else np.array([np.nan])
        cq = float(np.nanmedian(cq)) if np.isfinite(cq).any() else np.nan
        # missing CROWDSAP (NaN) -> 1 as before; CROWDSAP <= 0 (the target contributes nothing to the aperture) leaves
        # no target dip to scale, so the quarter cannot give an offset (Code Router review, M1)
        if np.isfinite(cq) and cq <= 0:
            continue
        cq = cq if np.isfinite(cq) and cq <= 1 else 1.0          # > 1 is not a valid share: never shrink the offset
        dq *= cq; vd *= cq * cq; cds_pix = cds_pix * cq
        vd_sel = vd                              # the depth error used to choose quarters
        if fix_dq is not None:
            # null epochs (review of 36954605, point 2): the depth is FIXED at the real epoch's quarterly depth, so the
            # depth-error and shift-depth cross-covariance terms are dropped from the null likelihood (they belong to
            # one epoch's noise; mixing two epochs' would be inconsistent). Quarters are still chosen on the real
            # epoch's depth error. A quarter with no real transit (long periods: the null epoch falls in other
            # quarters) gets the mission depth and this epoch's depth error for the choice. So a null fit can use
            # quarters the real fit did not (review of 38eb7838, point 3): accepted, because the null scale measures the
            # star's red-noise inflation of the centroid errors, which is set by the star and its pixels rather than by
            # which quarters hold a transit; restricting nulls to the real fit's quarters leaves long-period signals
            # (1-3 transit quarters) with too few null fits to calibrate at all.
            if int(q) in fix_dq:
                dq, vd_sel = fix_dq[int(q)]
            elif depth_ref is not None and np.isfinite(depth_ref):
                dq = float(depth_ref) * cq
            else:
                continue
            vd = 0.0; cds_pix = np.zeros(2)
        try:
            Wd = np.linalg.inv(Cs)
        except np.linalg.LinAlgError:
            continue
        det_A += Wd; det_b += Wd @ sd
        ss = cd @ sd; Cq = cd @ Cs @ cd.T
        Wq = np.linalg.inv(Cq)
        sky_A += Wq; sky_b += Wq @ ss
        quarters.append(dict(q=int(q), sd=sd, ss=ss, Cq=Cq, dq=dq, vd=vd, vd_sel=vd_sel, cq=cq, cds=cd @ cds_pix))
    if not quarters:
        return dict(indeterminate=True, nq=0, nq_wcs=nq_wcs, nq_short=nq_short, mirrored=_orientation(cds_seen),
                    orient_unknown=orient_unknown) if nq_wcs else None
    out = dict(indeterminate=False, nq=len(quarters), nq_wcs=nq_wcs, nq_short=nq_short, mirrored=_orientation(cds_seen),
               orient_unknown=orient_unknown)
    def sig(v, A):
        return float(math.sqrt(max(v @ A @ v, 0.0)))
    Sd = np.linalg.solve(det_A, det_b); out['det_shift'] = Sd; out['det_sig'] = sig(Sd, det_A)
    Ss = np.linalg.solve(sky_A, sky_b); out['sky_shift'] = Ss; out['shift_sig'] = sig(Ss, sky_A)
    out['quarters'] = ';'.join(f"{x['q']}:{x['sd'][0] * 1e3:.4g}:{x['sd'][1] * 1e3:.4g}:{x['ss'][0] * 3.6e6:.4g}:"
                               f"{x['ss'][1] * 3.6e6:.4g}:{x['dq'] * 1e6:.4g}" for x in quarters)
    # Source offset o (arcsec on the sky) from s_q = d_q o: maximum likelihood with each quarter's residual covariance
    #   Var(s_q - d_q o) = C_q + o o^T var(d_q) - o Cov(d_q, s_q)^T - Cov(s_q, d_q) o^T
    # (centroid-depth cross-covariance kept), over quarters chosen by EXPECTED depth snr (below); the covariance of o
    # is twice the inverse Hessian of -2 ln L at the optimum (its o-dependence included). Review of cd6a7df.
    out['qdq'] = {x['q']: (x['dq'], x['vd_sel']) for x in quarters}   # already CROWDSAP-scaled: null fits reuse them as they are
    # quarter selection on the EXPECTED depth snr (the mission depth over this quarter's depth error), not on the
    # measured quarterly depth, which correlates with the shift through Cov(s, d) (review of 9b012f1, item 0.1).
    # The mission-average depth is itself measured from this light curve: an accepted approximation (it averages all
    # quarters, so no single quarter's noise sets the cut), noted in the review of 36954605, point 5.
    dref = depth_ref if depth_ref is not None else np.nan
    # vd_sel is the error of the CROWDSAP-scaled depth, so the expected depth is scaled too (DeepSeek final check:
    # dref / sqrt(vd_sel) overstated a crowded quarter's snr by 1 / CROWDSAP)
    fitq = [x for x in quarters if np.isfinite(dref) and x['vd_sel'] > 0 and dref * x['cq'] / math.sqrt(x['vd_sel']) >= 2
            and np.all(np.isfinite(x['cds']))]
    out['nq_fit'] = len(fitq)
    if not fitq:
        out['offset_indeterminate'] = True
        return out
    k_as = 3600.0                                          # deg -> arcsec: the fit works in arcsec
    Q = [(x['dq'], x['ss'] * k_as, x['Cq'] * k_as ** 2, x['vd'], x['cds'] * k_as) for x in fitq]
    def m2lnl(o):
        tot = 0.0
        for dq, ss, Cq, vd, cds in Q:
            S = Cq + np.outer(o, o) * vd - np.outer(o, cds) - np.outer(cds, o)
            sgn, ld = np.linalg.slogdet(S)
            if sgn <= 0:
                return 1e300
            r = ss - dq * o
            tot += r @ np.linalg.solve(S, r) + ld
        return tot
    A0 = sum(dq ** 2 * np.linalg.inv(Cq) for dq, ss, Cq, vd, cds in Q)
    b0 = sum(dq * np.linalg.inv(Cq) @ ss for dq, ss, Cq, vd, cds in Q)
    o0 = np.linalg.solve(A0, b0)
    from scipy.optimize import minimize
    res_o = minimize(m2lnl, o0, method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-8, maxiter=20000))
    # a non-finite result is indeterminate, with no fallback (reviews of 9b012f1, item 0.4, and of 36954605, point 4);
    # an optimum that did not converge (res_o.success False) is reported but not trusted: vet() treats it as
    # indeterminate (review of 38eb7838, point 1)
    out['offset_converged'] = bool(res_o.success)
    if not np.all(np.isfinite(res_o.x)) or not np.isfinite(res_o.fun) or res_o.fun >= 1e299:
        out['offset_indeterminate'] = True
        return out
    o = res_o.x
    h = max(1e-4, 1e-3 * float(np.hypot(*o)), 1e-3 * float(np.sqrt(np.trace(np.linalg.inv(A0)))))

    def hessian(step):
        Hs = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):
                ei = np.eye(2)[i] * step; ej = np.eye(2)[j] * step
                Hs[i, j] = (m2lnl(o + ei + ej) - m2lnl(o + ei - ej) - m2lnl(o - ei + ej)
                            + m2lnl(o - ei - ej)) / (4 * step * step)
        return 0.5 * (Hs + Hs.T)
    H = hessian(h)
    try:
        # positive definite with a scaled tolerance (review of 38eb7838, point 2): a near-singular Hessian is not a result
        ev = np.linalg.eigvalsh(H) if np.all(np.isfinite(H)) else np.array([np.nan])
        if not np.all(np.isfinite(ev)) or ev.max() <= 0 or ev.min() <= 1e-8 * ev.max():
            raise np.linalg.LinAlgError
        # finite-difference stability (MAI-2 review of the scorecard branch, point 6): the eigenvalues must agree
        # within 25 % between steps h and 4h, or the covariance is not trusted (a likelihood with structure on the
        # scale of the step, or a step lost in round-off)
        ev4 = np.linalg.eigvalsh(hessian(4 * h))
        out['offset_hess_rel'] = float(np.max(np.abs(ev4 - ev) / ev))
        if not np.all(np.isfinite(ev4)) or out['offset_hess_rel'] > 0.25:
            raise np.linalg.LinAlgError
        cov = 2.0 * np.linalg.inv(H)
        if not np.all(np.isfinite(cov)):
            raise np.linalg.LinAlgError
    except np.linalg.LinAlgError:
        out['offset_indeterminate'] = True                 # a non-positive-definite Hessian is not a result
        return out
    out['offset'] = o; out['offset_cov'] = cov
    out['offset_sig'] = float(math.sqrt(max(o @ np.linalg.solve(cov, o), 0.0)))
    return out


def vet(c, files, others=(), _lc=None, _sub=False, min_snr=7.0):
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
    # contiguous runs: a gap of more than 1.5 cadences or a new quarter starts a new run (v2.5)
    seg = np.cumsum(np.r_[True, (np.diff(t) > 1.5 * CAD) | (np.diff(qt) != 0)])
    sig1 = noise_per_window(res, oot, nin, seg)         # error of one transit's mean depth
    out = dict(kic=c['kic'], period_d=P, epoch_mjd=ep, duration_h=round(dur * 24, 2),
               n_other=n_other, n_masked_other=n_masked)
    cr = lc.get('crowd')
    out['crowdsap'] = float(np.nanmedian(cr)) if cr is not None and np.isfinite(cr).any() else np.nan
    # per-transit depths
    ok_noise = bool(np.isfinite(sig1) and sig1 > 1e-12)  # 0 / subnormal / NaN / inf noise: weights undefined
    tr = event_depths(res, ph, epn, dur, nin, sig1, qt) if ok_noise else []
    out['n_tr'] = len(tr)
    if not tr:
        out.update(fails='no-data', **{'pass': 0}); return out, None
    d = np.array([x[1] for x in tr]); e = np.array([x[2] for x in tr]); w = 1 / e ** 2
    if not (np.all(np.isfinite(d)) and np.all(np.isfinite(w)) and np.all(w > 0)):
        out.update(fails='no-data', **{'pass': 0}); return out, None
    e_raw = e
    depth = np.sum(w * d) / np.sum(w); derr = 1 / math.sqrt(np.sum(w))
    out['depth_ppm'] = depth * 1e6; out['snr'] = depth / derr
    # consistency tests use an error floor of 15 % of the depth per transit: at high SNR the
    # detrending and spot crossings, not photon noise, set the transit-to-transit scatter
    floor = 0.15 * abs(depth)
    e = np.hypot(e, floor); w = 1 / e ** 2
    tr = [(n, dd, ee, qn) for (n, dd, _, qn), ee in zip(tr, e)]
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
    out['null_chi2red'] = s2 if reds else np.nan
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
    # v2.5 TTV-aware depth test (vetter queue V05 a): a linear-ephemeris fold of a planet with transit-timing
    # variations measures each transit off its centre, so the depths scatter (Kepler-50, Kepler-247 failed
    # inconsistent-depths). Only where the linear test fails: each transit's most significant box within +-half a
    # duration (the trend mask is +-1 duration); each transit re-measured at the leave-one-out median shift of its
    # neighbours within +-3 transit numbers (a TTV curve is smooth in transit number; leave-one-out keeps a transit's
    # own noise from choosing its window) and put through the same calibration and clip, with the error floor set from
    # the re-measured depth. ttv_coh_p: one-sided Spearman p of the shifts of consecutive transits (noise-picked shifts
    # are independent from transit to transit, real TTVs are not). The re-measured depth must exceed the linear one (a
    # real re-centring deepens the transit), >= 80 % of the transits (and >= 8) must be re-measured, and at most half of
    # the shifts may sit at the search edge (a sloped baseline pegs them there) (reviews: DeepSeek, Code Router 2026-12-17).
    out['chi2_p_ttv'] = np.nan; out['ttv_coh_p'] = np.nan; out['ttv_rms_min'] = np.nan
    if not _sub and not out['chi2_p_clip'] > 1e-3 and len(tr) >= 8:
        ns = np.array([x[0] for x in tr])
        smax = 0.5 * dur
        sh = event_shifts(res, ph, epn, ns, dur, nin, smax)
        ok = np.isfinite(sh)
        cons = ok[:-1] & ok[1:] & (np.diff(ns) == 1)
        if cons.sum() >= 8:
            a1, a2 = sh[:-1][cons], sh[1:][cons]
            pc = stats.spearmanr(a1, a2, alternative='greater')[1] if np.ptp(a1) > 0 and np.ptp(a2) > 0 else 1.0
            out['ttv_coh_p'] = float(pc) if np.isfinite(pc) else 1.0       # constant shifts: no TTV
        sm = loo_median(ns, sh)
        ue = ok & np.isfinite(sm)
        edge = np.abs(sh[ue]) >= np.floor(smax / CAD + 1e-9) * CAD - 1e-9 if ue.any() else np.array([True])
        if np.isfinite(sm).sum() >= 2:
            out['ttv_rms_min'] = float(np.nanstd(sm) * 1440)
        dt, et = [], []
        for n, s0 in zip(ns, sm):
            if not np.isfinite(s0):
                continue
            m = (epn == n) & (np.abs(ph - s0) < 0.5 * dur)
            dd, k = box(res, m)
            if k >= 0.5 * nin and np.isfinite(dd):
                dt.append(dd); et.append(sig1 * math.sqrt(nin / k))
        if len(dt) >= max(8, math.ceil(0.8 * len(tr))) and np.mean(edge) <= 0.5:
            dt = np.array(dt); et = np.array(et)
            dm0 = np.sum(dt / et ** 2) / np.sum(1 / et ** 2)
            if dm0 > depth > 0:
                wt = 1 / (et ** 2 + (0.15 * dm0) ** 2)
                kt = np.ones(len(dt), bool); nmt = max(1, int(math.ceil(0.02 * len(dt))))
                while kt.sum() > 2 and (~kt).sum() < nmt:
                    dmt = np.sum(wt[kt] * dt[kt]) / np.sum(wt[kt])
                    z2 = np.where(kt, wt * (dt - dmt) ** 2 / scale, -1)
                    if z2.max() <= 4.5 ** 2:
                        break
                    kt[int(np.argmax(z2))] = False
                c2t, dkt = chi2_wm(dt[kt], wt[kt])
                out['chi2_p_ttv'] = float(stats.chi2.sf(c2t / scale, dkt)) if dkt > 0 else 1.0
    s2 = (w * d * np.abs(d))[keep]; out['max_frac'] = float(np.max(s2) / np.sum(s2)) if np.sum(s2) > 0 else 1.0
    # snr on the same clipped events (unfloored errors, as 'snr'): 'snr' counts a clipped 17,000 ppm one-cadence
    # glitch, chi2_p_clip and max_frac do not, so a glitch could carry snr past the floor while the rest passed
    # (KBonus pilot: 900133920, 900119344). Used by --kbonus only, so main-run verdicts are unchanged.
    wr = 1 / e_raw[keep] ** 2
    # full precision here: the verdict applies its threshold to the raw value, the CSV writer rounds (review finding 6)
    out['snr_clip'] = float(np.sum(wr * d[keep]) / np.sum(wr) * math.sqrt(np.sum(wr)))
    # strong search signal, weak box S/N: a fast-variable star; repeat the S/N with the star's own variation removed
    try:
        mes = float(c.get('mes') or np.nan)
    except (TypeError, ValueError):
        mes = np.nan
    if not _sub and mes >= WSNR_MIN_MES and len(tr) >= WSNR_MIN_EVENTS and not (out['snr'] >= min_snr and out['snr_clip'] >= min_snr):
        try:
            out['snr_w'], out['snr_w_drop1'], out['snr_w_null'] = whitened_snr(t, res, qt, ph, epn, mask, P, dur)
        except np.linalg.LinAlgError:                      # singular noise model: no rescue, the other tests still count
            pass
    if _sub:
        # phase-0.5 box for the parent: the same clip as the transit, the snr on the unfloored errors (as
        # 'snr'), and the largest single event's share of the box's own sign (a brightening counts too)
        wk = 1 / e_raw[keep] ** 2; dk = float(np.sum(wk * d[keep]) / np.sum(wk)); ek = 1 / math.sqrt(np.sum(wk))
        sh = wk * d[keep] * np.abs(d[keep]) * (1 if dk >= 0 else -1)
        out.update(clip_depth=dk, clip_snr=dk / ek, clip_share=float(np.max(sh) / np.sum(sh)) if np.sum(sh) > 0 else 1.0)
        return out, None
    # odd / even
    odd = np.array([x[0] % 2 == 1 for x in tr])
    def wm(sel):
        if not sel.any(): return np.nan, np.nan
        ww = w[sel]; return np.sum(ww * d[sel]) / np.sum(ww), 1 / math.sqrt(np.sum(ww))
    (do, eo), (de, ee) = wm(odd), wm(~odd)
    # errors scaled by the empty-phase calibration, like the depth-consistency test
    out['odd_even_sig'] = abs(do - de) / math.hypot(eo, ee) / math.sqrt(scale) if np.isfinite(do + de) else np.nan
    # v2.5 (MAI-2 review 2): the same contrast with each class's error from its own depth scatter (error x sqrt of the
    # class's reduced chi2, never below the formal error), not the global empty-phase scale
    def wm_emp(sel):
        n_ = int(sel.sum())
        if n_ < 2: return np.nan, np.nan, np.inf
        ww = w[sel]; m_ = np.sum(ww * d[sel]) / np.sum(ww)
        r2 = np.sum(ww * (d[sel] - m_) ** 2) / (n_ - 1)
        # v2.6 (MAI-2 review 2): the class's error is estimated on its own n - 1 degrees of freedom. Also at the
        # formal-error floor: on a red-noise star a 2-event class can scatter below its formal error by chance, and
        # treating the floored error as known failed 2 % of null 2 + 2 cases (3x red noise) instead of 0.27 %
        return m_, math.sqrt(max(1.0, r2) / np.sum(ww)), n_ - 1.0
    (do2_, eo2, no2), (de2, ee2, ne2) = wm_emp(odd), wm_emp(~odd)
    out['odd_n'] = int(odd.sum()); out['even_n'] = int((~odd).sum())
    out['odd_even_sig_emp'] = abs(do2_ - de2) / math.hypot(eo2, ee2) if np.isfinite(do2_ + de2 + eo2 + ee2) else np.nan
    # v2.6 (MAI-2 review 2): with few events per class the contrast is a Welch t, not a normal z (2 + 2 events: ~2
    # degrees of freedom, where |t| >= 3 has a 9.6 % two-sided tail, not 0.27 %). Welch-Satterthwaite degrees of
    # freedom; odd_even_p_emp is the two-sided p-value, compared in verdict() with the 3-sigma normal tail.
    out['odd_even_dof_emp'], out['odd_even_p_emp'] = np.nan, np.nan
    if np.isfinite(out['odd_even_sig_emp']):
        dof = welch_dof(eo2, no2, ee2, ne2)
        out['odd_even_dof_emp'] = dof
        out['odd_even_p_emp'] = two_sided_p(out['odd_even_sig_emp'], dof)       # NaN for a degenerate class (v2.6.1)
    # secondary eclipse: deepest box dip at phases 0.1-0.9
    phase = ((t - ep) / P) % 1.0
    best = (0.0, np.nan, np.nan); scan = []
    # v2.6.1: the same scan in each mission half (white-noise box significance per window), for sec_half_min below
    hlo = t < np.median(t); hscan = []
    for p0 in np.arange(0.1, 0.9, max(dur / P / 2, 0.002)):
        # v2.4: a window whose edge touches the primary's measures the primary (short periods: dur / P > 0.1)
        if min(p0, 1 - p0) * P < dur:
            continue
        m = np.abs(((phase - p0 + 0.5) % 1) - 0.5) < 0.5 * dur / P
        dd, k = box(res, m)
        if k >= nin:
            es = sig1 * math.sqrt(nin / k) if k else np.nan
            if np.isfinite(dd):
                scan.append((p0, dd / es))
                hrow = [p0]
                for hm in (hlo, ~hlo):
                    dh_, kh_ = box(res, m & hm)
                    hrow.append(dh_ / (sig1 * math.sqrt(nin / kh_)) if kh_ >= nin and np.isfinite(dh_) else np.nan)
                hscan.append(hrow)
            if np.isfinite(dd) and dd / es > best[0]:
                best = (dd / es, dd, p0)
    out['sec_sig'] = best[0]; out['sec_depth_ppm'] = best[1] * 1e6 if np.isfinite(best[1]) else np.nan
    out['sec_phase'] = float(best[2]) if np.isfinite(best[2]) else np.nan     # rounded in round_row (v2.5)
    # v2.5 (vetter queue V05 d, Kepler-1541 b): the secondary's significance against the other phases of the same scan
    # (median and MAD of their box significances, windows within one duration of the secondary left out): an empirical
    # noise level for a fold of this light curve at this duration, in place of the per-transit chi2 scale, which on a
    # red-noise star (scale 13.8) took a 7.2-sigma, 38 %-deep eccentric secondary down to 1.9 sigma. NaN with < 20 windows.
    # The statistic is the maximum over the scan, so its cut grows with the number of independent windows (adjacent
    # windows overlap by half): sec_scan_cut = max(SEC_SCAN_CUT, sqrt(2 ln N_eff) + 1.5). sec_half_min: the smaller of
    # the secondary's significances in the two halves of the mission (a noise window or one glitch does not replicate)
    # (re-review, DeepSeek + Code Router 2026-12-17). A smooth phase curve gives (max - median) / MAD ~ 1.
    out['sec_sig_scan'] = np.nan; out['sec_scan_cut'] = np.nan; out['sec_half_min'] = np.nan
    if np.isfinite(best[2]) and len(scan) >= 2:
        sp = np.array(scan)
        dph = np.abs(((sp[:, 0] - best[2] + 0.5) % 1) - 0.5)
        oth = sp[dph > dur / P, 1]
        if oth.size >= 20:
            mad = 1.4826 * np.median(np.abs(oth - np.median(oth)))
            if mad > 0:
                out['sec_sig_scan'] = float((best[0] - np.median(oth)) / mad)
                neff = max(2.0, len(scan) * min(1.0, max(dur / P / 2, 0.002) / (dur / P)))
                out['sec_scan_cut'] = max(SEC_SCAN_CUT, math.sqrt(2 * math.log(neff)) + 1.5)
        # v2.6.1 (OpenRouter code-router + DeepSeek review of v2.6): the half significance in empirical noise units. Each
        # half's box significance at the secondary's phase is measured against the other phases of that half's own scan
        # ((stat - median) / MAD, as sec_sig_scan), not against the white-noise error: on a red-noise star the white-noise
        # half statistic was inflated like raw sec_sig, and red-noise excursions cleared the cut by chance. A coherent
        # secondary of full scan significance S gives about S / sqrt(2) in each half. NaN with < 20 finite other windows.
        hs_ = np.array(hscan); hp = np.abs(((hs_[:, 0] - best[2] + 0.5) % 1) - 0.5)
        ib = int(np.argmin(hp)); hs = []
        for j in (1, 2):
            col = hs_[:, j]; oth_h = col[(hp > dur / P) & np.isfinite(col)]
            if np.isfinite(col[ib]) and oth_h.size >= 20:
                mad_h = 1.4826 * np.median(np.abs(oth_h - np.median(oth_h)))
                hs.append((col[ib] - np.median(oth_h)) / mad_h if mad_h > 0 else np.nan)
            else:
                hs.append(np.nan)
        out['sec_half_min'] = float(min(hs)) if np.all(np.isfinite(hs)) else np.nan
    # v2.6.4 (a KBonus background-source candidate): the event-robust secondary. The same scan with the 1-3 strongest-dip
    # events of each window dropped (sec_scan_robust); its significances are put on the raw scan's scale by the shift
    # of the scan medians (dropping the deepest events lowers every window, noise ones too, by about the same amount),
    # so sec_sig_rob is directly comparable with sec_sig. sec_sig_scan_rob and sec_half_min_rob are computed as the raw
    # ones, at the robust scan's own best phase. verdict() fails a secondary only if the robust view fails too.
    for k_ in ('sec_sig_rob', 'sec_depth_rob_ppm', 'sec_phase_rob', 'sec_sig_scan_rob', 'sec_half_min_rob', 'sec_kdrop'):
        out[k_] = np.nan
    if len(scan) >= 2:
        sp = np.array(scan)
        rr = sec_scan_robust(res, t, ep, P, dur, nin, sig1, hlo, sp[:, 0])
        if len(rr) >= 2:
            ra = np.array(rr, float)
            corr = float(np.median(sp[:, 1]) - np.median(ra[:, 1]))
            sr = ra[:, 1] + corr
            ib = int(np.argmax(sr))
            out['sec_sig_rob'] = float(sr[ib]); out['sec_depth_rob_ppm'] = float(ra[ib, 2] * sr[ib] / ra[ib, 1] * 1e6) if ra[ib, 1] != 0 else float(ra[ib, 2] * 1e6)   # same shift
            out['sec_phase_rob'] = float(ra[ib, 0]); out['sec_kdrop'] = int(ra[ib, 5])
            dph = np.abs(((ra[:, 0] - ra[ib, 0] + 0.5) % 1) - 0.5)
            oth = sr[dph > dur / P]
            if oth.size >= 20:
                mad = 1.4826 * np.median(np.abs(oth - np.median(oth)))
                if mad > 0:
                    out['sec_sig_scan_rob'] = float((sr[ib] - np.median(oth)) / mad)
            hs = []
            for j in (3, 4):
                col = ra[:, j]; oth_h = col[(dph > dur / P) & np.isfinite(col)]
                if np.isfinite(col[ib]) and oth_h.size >= 20:
                    mad_h = 1.4826 * np.median(np.abs(oth_h - np.median(oth_h)))
                    hs.append((col[ib] - np.median(oth_h)) / mad_h if mad_h > 0 else np.nan)
                else:
                    hs.append(np.nan)
            out['sec_half_min_rob'] = float(min(hs)) if np.all(np.isfinite(hs)) else np.nan
    # v2.5 (vetter queue V05 b, Kepler-10 b): the largest occultation a planet can give, as a fraction of the transit
    # depth: reflected light with geometric albedo 1, (R*/a)^2, plus dayside thermal emission with no heat
    # redistribution, T_day = T* sqrt(R*/a) (2/3)^(1/4), Planck ratio at 650 nm for a 5,800 K star. R*/a = pi T / P
    # (central transit); capped at 0.1. Short periods only: at P / T > 18 the 3 % rule is already looser.
    ra = min(0.5, math.pi * dur / P) if P > 0 and dur > 0 else 0.0
    x = 6.626e-34 * 2.998e8 / (650e-9 * 1.381e-23)          # h c / (lambda k), K
    tday = 5800.0 * math.sqrt(ra) * (2 / 3) ** 0.25
    th = math.expm1(x / 5800.0) / math.expm1(x / tday) if tday > 0 and x / tday < 700 else 0.0   # no overflow
    out['occ_max_frac'] = min(0.1, ra ** 2 + th)
    # SAP / PDC
    sd, _ = box(sres, intr); out['sap_ratio'] = sd / depth if depth > 0 else np.nan
    # the SAP depth is the plain mean over the in-transit cadences of quarters whose crowding differs, so the ratio a
    # transit on the target gives is the mean CROWDSAP over those same cadences, not the mission median (Code Router
    # review of PR #13, B3): crowd_intr is what verdict() compares sap_ratio with
    cr = lc.get('crowd')
    if cr is not None:
        ci = intr & np.isfinite(sres) & np.isfinite(cr)
        out['crowd_intr'] = float(np.mean(cr[ci])) if ci.any() else np.nan
        # an unweighted mean over the same cadences as the SAP box: the transit profile is sampled alike in every quarter,
        # so this equals the dip-weighted mean up to partial transits at gaps, small next to the factor-2 cut (DeepSeek
        # re-review suggested dip weights; not taken: the PDC residuals as weights are noisy and can be negative)
    # wings: a transit returns to the baseline right after egress; starspot or ellipsoidal modulation
    # and wide eclipses leave the flux low over several durations. Detrend with +-3 durations masked
    # and compare the dip at 0.75-2.5 durations from the centre with the in-transit dip.
    mask3 = np.abs(ph) < 3.0 * dur
    res3 = lc['pdc'] / detrend(t, lc['pdc'], qt, mask3, max(1.5, 8 * dur)) - 1
    din, _ = box(res3, intr)
    wm3 = (np.abs(ph) >= 0.75 * dur) & (np.abs(ph) < 2.5 * dur)
    dw, kw = box(res3, wm3)
    ew = sig1 * math.sqrt(nin / max(kw, 1)) * math.sqrt(scale)
    out['wing_frac'] = dw / din if din and np.isfinite(din) and din > 0 else np.nan
    out['wing_sig'] = dw / ew if np.isfinite(dw) and ew > 0 else np.nan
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
        en = noise_per_window(r, oot & np.isfinite(r), nin, seg)
        # en is the error of one transit-length mean; k in-transit cadences over all transits make
        # k / nin such means. (Dividing again by sqrt(n_tr) counted the transits twice.)
        ecen = en * math.sqrt(nin / max(k, 1)) if np.isfinite(en) else np.nan
        out[name] = dshift * 1e3
        if np.isfinite(ecen) and ecen > 0:
            sigs.append(dshift / ecen)
    out['cen_sig'] = float(math.hypot(*sigs)) if len(sigs) == 2 else (abs(sigs[0]) if sigs else np.nan)
    # implied offset of the dimming source from the target, in pixels (shift / fractional depth);
    # 1 Kepler pixel = 3.98 arcsec. Only an offset that is both significant and large means another star.
    if depth > 0 and np.isfinite(out.get('cen_dx_mpix', np.nan)) and np.isfinite(out.get('cen_dy_mpix', np.nan)):
        out['cen_offset_pix'] = math.hypot(out['cen_dx_mpix'], out['cen_dy_mpix']) * 1e-3 / depth
    else:
        out['cen_offset_pix'] = np.nan
    # v2.4: the mission average above is in detector coordinates. Whether a star's pixel axes keep their sky
    # orientation between seasons is read from each quarter's APERTURE WCS, never assumed: most stars keep one
    # matrix, stars on module 13 swap (mirror) their axes in alternate seasons (CD survey, 2026-12-16), which
    # partly cancels a real sky offset in the mission average. Measure the shift per quarter, rotate it onto
    # the sky with that quarter's WCS and combine there (inverse covariance). The detector-frame values stay
    # as diagnostics (cen_sig_det, cen_offset_pix_det); cen_sig / cen_offset_pix become the on-sky ones.
    # the mission-average shift follows the whole aperture's dip, CROWDSAP x the PDC depth: scale the pooled offset as
    # the per-quarter fit does
    # (only 0 < CROWDSAP < 1 rescales; a missing, zero or > 1 value leaves the raw offset, so the v2.3 veto is never
    # weakened by a bad crowding value: Code Router review of the rule)
    cwi = out.get('crowd_intr', np.nan)
    out['cen_offset_pix_raw'] = out['cen_offset_pix']
    if np.isfinite(cwi) and 0 < cwi < 1 and np.isfinite(out['cen_offset_pix']):
        out['cen_offset_pix'] = out['cen_offset_pix'] / cwi
    out['cen_sig_det'] = out['cen_sig']; out['cen_offset_pix_det'] = out['cen_offset_pix']
    # v2.5 (MAI-2 review 7): the pooled detector-frame shift significance calibrated like the sky one, at the centroid
    # null epochs (same estimator, noise-only epochs; median chi2 with 2 dof -> variance scale, only scales >= 1)
    out['cen_sig_det_cal'] = np.nan; out['cen_det_null_scale'] = np.nan
    if np.isfinite(out['cen_sig_det']):
        dn = []
        for fz in CEN_NULL_PHASES:
            if min(fz, 1 - fz) * P < 2 * dur:
                continue
            phk = (t - (ep + fz * P) + 0.5 * P) % P - 0.5 * P
            intrk = np.abs(phk) < 0.5 * dur; mk = mask | (np.abs(phk) < 1.0 * dur)
            sk = []
            for key in ('cx', 'cy'):
                x = lc[key]
                if np.isfinite(x).sum() < 100:
                    break
                r = x - detrend(t, x, qt, mk, win)
                ds, k = box(-r, intrk)
                en = noise_per_window(r, ~mk & np.isfinite(r), nin, seg)
                ec = en * math.sqrt(nin / max(k, 1)) if np.isfinite(en) else np.nan
                if np.isfinite(ec) and ec > 0 and np.isfinite(ds):
                    sk.append(ds / ec)
            if len(sk) == 2:
                dn.append(sk[0] ** 2 + sk[1] ** 2)
        if len(dn) >= 3:
            sc_d = math.sqrt(max(1.0, float(np.median(dn)) / (2 * math.log(2))))
            out['cen_det_null_scale'] = sc_d; out['cen_sig_det_cal'] = out['cen_sig_det'] / sc_d
    sky = centroid_on_sky(lc, t, qt, mask, intr, oot, win, nin, res, depth_ref=depth)
    cen_scale = 1.0; cen_scale_shift = 1.0
    if sky is not None and not sky['indeterminate']:
        # null-epoch calibration (v2.4): the same estimator at epochs with no transit. Real centroids have red noise,
        # so the window covariance underestimates the error; the median null shift chi2 (2 dof) over its expected
        # median 2 ln 2 gives the variance scale, as null_chi2red does for the depths. Only scales >= 1 are applied.
        # Each estimator is calibrated from its own null values (review of 9b012f1, item 0.5): the shift significance
        # from null shifts, the offset significance from the offset fitted at the null epoch with the REAL epoch's
        # quarterly depths (same weights, same quarters, noise-only shifts).
        nulls, nulls_off = [], []
        for f in CEN_NULL_PHASES:
            if min(f, 1 - f) * P < 2 * dur:
                continue
            epk = ep + f * P
            phk = (t - epk + 0.5 * P) % P - 0.5 * P
            intrk = np.abs(phk) < 0.5 * dur
            mk = mask | (np.abs(phk) < 1.0 * dur)
            resk = lc['pdc'] / detrend(t, lc['pdc'], qt, mk, win) - 1
            sk = centroid_on_sky(lc, t, qt, mk, intrk, ~mk & np.isfinite(resk), win, nin, resk, depth_ref=depth,
                                 fix_dq=sky.get('qdq'))
            if sk is not None and not sk['indeterminate']:
                nulls.append(sk['shift_sig'] ** 2)
                if 'offset_sig' in sk and not sk.get('offset_indeterminate') and sk.get('offset_converged', True):
                    nulls_off.append(sk['offset_sig'] ** 2)
        m2 = 2 * math.log(2)                     # median of chi2 with 2 dof
        if len(nulls) >= 3:
            cen_scale_shift = math.sqrt(max(1.0, float(np.median(nulls)) / m2))
            out['cen_null_scale_shift'] = round(cen_scale_shift, 3); out['cen_null_n'] = len(nulls)
        if len(nulls_off) >= 3:
            cen_scale = math.sqrt(max(1.0, float(np.median(nulls_off)) / m2))
            out['cen_null_scale'] = round(cen_scale, 3); out['cen_null_n_offset'] = len(nulls_off)
            out['cen_null_max_sig'] = round(math.sqrt(max(nulls_off)), 2)
        else:
            # fewer than 3 usable offset nulls: the offset significance stays uncalibrated (scale 1), never borrowed
            # from the shift scale (review of 36954605, point 3); 'centroid-uncalibrated' is named in warn
            out['cen_offset_uncalibrated'] = 1
    if sky is None:
        # no quarter has the aperture WCS: the per-quarter sky test did not run and the detector-frame values decide
        # (Code Router review, S3: named in warn as no-wcs rather than silent)
        out['cen_no_wcs'] = 1
    if sky is not None:
        out['cen_mirrored'] = int(sky.get('mirrored', 0))
        if sky.get('orient_unknown'):
            out['cen_orient_unknown'] = 1
        out['cen_n_quarters'] = sky['nq']
        if sky['indeterminate']:
            out['cen_sig'] = np.nan; out['cen_offset_pix'] = np.nan; out['cen_indeterminate'] = 1
        else:
            out['cen_indeterminate'] = 0
            out['cen_ra_mas'] = round(float(sky['sky_shift'][0]) * 3.6e6, 4)
            out['cen_dec_mas'] = round(float(sky['sky_shift'][1]) * 3.6e6, 4)
            out['cen_shift_sig'] = sky['shift_sig'] / cen_scale_shift
            out['cen_shift_sig_raw'] = sky['shift_sig']
            out['cen_n_quarters_fit'] = sky.get('nq_fit', 0)
            if 'offset_converged' in sky:
                out['cen_offset_converged'] = int(sky['offset_converged'])
            # an optimiser that did not converge is not trusted (review of 38eb7838, point 1): indeterminate, so the
            # pooled detector-frame rule decides in verdict()
            if sky.get('offset_indeterminate') or 'offset' not in sky or not sky.get('offset_converged', True):
                out['cen_sig'] = np.nan; out['cen_offset_pix'] = np.nan; out['cen_offset_indeterminate'] = 1
            else:
                # offset = in-transit centroid shift per unit fractional depth, i.e. MINUS the direction of a
                # contaminating source relative to the target (the photocentre moves away from a dimming source)
                off = sky['offset']; cov = sky['offset_cov'] * cen_scale ** 2      # arcsec, null-calibrated
                out['cen_offset_ra_arcsec'] = round(float(off[0]), 3); out['cen_offset_dec_arcsec'] = round(float(off[1]), 3)
                out['cen_offset_ra_err_arcsec'] = round(float(math.sqrt(cov[0, 0])), 3)
                out['cen_offset_dec_err_arcsec'] = round(float(math.sqrt(cov[1, 1])), 3)
                out['cen_offset_corr'] = round(float(cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1])), 3)
                out['cen_offset_err_arcsec'] = round(float(math.sqrt(np.trace(cov))), 3)
                # the implied source offset from the photocentre, fitted per quarter (review findings 1, 4)
                out['cen_sig_raw'] = round(sky['offset_sig'], 2)          # before the null-epoch calibration
                out['cen_sig'] = sky['offset_sig'] / cen_scale
                out['cen_offset_pix'] = float(np.hypot(*off)) / 3.98
                out['cen_offset_indeterminate'] = 0
            out['cen_sig_det_coherent'] = round(sky['det_sig'], 2)
            out['cen_quarters'] = sky['quarters']   # q:dx_mpix:dy_mpix:dra_mas:ddec_mas:depth_ppm per quarter
    # v2.2 consistency (stellar or neighbour variability passes the box tests): depth in the two halves of
    # the mission, in the four seasons (each season puts the star on another CCD, with another aperture),
    # and a box of the same duration at phase 0.5 (a sinusoid shows as a brightening there, a signal at
    # half the period as an equal dip). Per-transit errors scaled by sqrt(null_chi2red) as in the verdict.
    # v2.3: on the transits kept by the clip above (one bad transit is tolerated here too; half_z_all and
    # season_p_all keep the unclipped values), seasons from the quarter of each transit's own cadences
    # (a transit made of two quarters' cadences is left out of the season test).
    if not _sub and len(tr) >= 2:
        n_ = np.array([x[0] for x in tr]); d_ = np.array([x[1] for x in tr]); e_ = np.array([x[2] for x in tr])
        q_ = np.array([x[3] for x in tr])
        s2 = out.get('null_chi2red', np.nan); e_ = e_ * math.sqrt(max(1.0, s2) if np.isfinite(s2) else 1.0)
        tc = ep + n_ * P
        usable = np.isfinite(d_) & np.isfinite(e_) & (e_ > 0)

        def wm(sel):
            sel = sel & usable
            if not sel.any():
                return np.nan, np.nan
            w = 1 / e_[sel] ** 2
            return np.sum(w * d_[sel]) / np.sum(w), 1 / math.sqrt(np.sum(w))

        def groups(sub):
            # halves: split at the median time of the transits used (equal counts: the split with the most
            # power against a depth that changes with time; a fixed calendar midpoint would leave one side
            # nearly empty for stars observed in part of the mission)
            sub = sub & usable
            if sub.sum() < 2:
                return np.nan, np.nan, np.nan
            h = np.median(tc[sub]); d1, e1 = wm(sub & (tc < h)); d2, e2 = wm(sub & (tc >= h)); dall, _ = wm(sub)
            hz = abs(d1 - d2) / math.hypot(e1, e2) if np.isfinite(d1 + d2) else np.nan
            # season chi-square about the weighted mean of the transits the season groups use: transits spanning two
            # quarters (q_ < 0) are in no season, so they stay out of the mean too (DeepSeek audit 2026-12-17)
            dsea, _ = wm(sub & (q_ >= 0))
            chi, k, sd = 0.0, 0, []
            for sn in range(4):
                ds, es = wm(sub & (q_ >= 0) & (q_ % 4 == sn))
                if np.isfinite(ds):
                    chi += ((ds - dsea) / es) ** 2; k += 1; sd.append(ds)
            sp = float(stats.chi2.sf(chi, k - 1)) if k >= 2 else np.nan
            smf = min(sd) / dsea if k >= 2 and dsea > 0 else np.nan
            return hz, sp, smf
        hz, sp, smf = groups(keep.copy())
        hza, spa, _ = groups(np.ones(len(d_), bool))
        r = lambda x, n: float(x) if np.isfinite(x) else np.nan   # rounded when written
        out['half_z'] = r(hz, 2); out['half_z_all'] = r(hza, 2)
        out['season_p'] = float(sp) if np.isfinite(sp) else np.nan
        out['season_p_all'] = float('%.3g' % spa) if np.isfinite(spa) else np.nan
        out['season_minfrac'] = r(smf, 3)
        c2 = dict(c); c2['epoch_mjd'] = ep + P / 2
        o2, _ = vet(c2, files, others, _lc=raw, _sub=True)
        # phase 0.5: the same transit selection and clip as the transit itself; ph05_n windows found there
        out['ph05_n'] = int(o2.get('n_tr', 0)); out['ph05_nclip'] = int(o2.get('n_clip', 0))
        if 'clip_snr' in o2 and depth > 0:
            out['ph05_snr'] = o2['clip_snr']; out['ph05_frac'] = o2['clip_depth'] / depth
            out['ph05_share'] = o2['clip_share']
        else:
            out['ph05_snr'] = out['ph05_frac'] = out['ph05_share'] = np.nan
    return out, dict(ph=ph, res=res, phase=phase, tr=tr, depth=depth, dur=dur, P=P, sec=best, odd=odd)


VERSION = '2.6.5'


def welch_dof(e1, n1, e2, n2):
    """Welch-Satterthwaite degrees of freedom of a two-class contrast with errors e1, e2 estimated on n1, n2 degrees of
    freedom (np.inf: a known error). inf when both errors are known. NaN (not a number to compare with) for a NaN, zero,
    negative or infinite error or a NaN / non-positive degrees of freedom (v2.6.1)"""
    try:
        e1, n1, e2, n2 = float(e1), float(n1), float(e2), float(n2)
    except (TypeError, ValueError):
        return float('nan')
    if not (np.isfinite(e1) and np.isfinite(e2) and e1 > 0 and e2 > 0) or np.isnan(n1) or np.isnan(n2) or n1 <= 0 or n2 <= 0:
        return float('nan')
    t1 = e1 ** 4 / n1 if np.isfinite(n1) else 0.0
    t2 = e2 ** 4 / n2 if np.isfinite(n2) else 0.0
    return float((e1 * e1 + e2 * e2) ** 2 / (t1 + t2)) if t1 + t2 > 0 else np.inf


def two_sided_p(t, dof):
    """two-sided tail of |t| for a Student t with dof degrees of freedom (normal for dof = inf). NaN for a NaN or infinite
    t, or a NaN / non-positive dof: a NaN p means 'use odd_even_sig' in verdict() (v2.6.1)"""
    try:
        t, dof = float(t), float(dof)
    except (TypeError, ValueError):
        return float('nan')
    if not np.isfinite(t) or np.isnan(dof) or dof <= 0:
        return float('nan')
    return float(2 * (stats.norm.sf(abs(t)) if not np.isfinite(dof) else stats.t.sf(abs(t), dof)))


# v2.6.3 duration vs stellar density (see the module docstring); the check is gated on a stellar table
DENS_FAIL, DENS_WARN = 2.0, 1.5      # dur_ratio above these fails / warns (ratio to the 2-sigma-low-density, e = 0.2 maximum)
DENS_NSIG, DENS_ECC = 2.0, 0.2


def load_stellar(spec, cache='.'):
    """DR25 stellar rows {kepid: row} from --stellar: a CSV path, 'auto' ($VET_STELLAR, else <cache>/dr25_stellar.csv, fetched from the
    NASA Exoplanet Archive when absent) or 'none'. None (check off, stderr says so) when unavailable: never an error"""
    if spec in (None, '', 'none'):
        return None
    try:
        path = spec
        if spec == 'auto':
            path = os.environ.get('VET_STELLAR') or os.path.join(cache, 'dr25_stellar.csv')
            if not os.path.exists(path):
                os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
                print(f'vet_periodic: fetching the DR25 stellar table to {path}', file=sys.stderr)
                sd.fetch_dr25_stellar(path)
        return sd._load_csv(path)
    except Exception as ex:
        print(f'vet_periodic: DENSITY CHECK OFF (stellar table unavailable: {str(ex)[:120]})', file=sys.stderr)
        return None


def density_columns(row, P, dur_h, depth_ppm, nsig=DENS_NSIG, ecc=DENS_ECC):
    """duration-vs-density columns for one candidate: row = DR25 stellar row (None: star not in the table)"""
    out = dict(dens_status='unknown', dens_src='', dur_ratio=np.nan)
    try:
        d = float(depth_ppm) / 1e6
        res = sd.t14_max(float(P), row, d if np.isfinite(d) and d > 0 else None, nsig, ecc) if row is not None else None
        if res is None or not (np.isfinite(dur_h) and dur_h > 0):
            return out
        t, rlo, rho, src = res
        if not (np.isfinite(t) and t > 0):
            return out
        out.update(dens_status='ok', dens_src=src, dens_rho=rho, dens_rho_lo=rlo, dens_t14max_h=t, dur_ratio=float(dur_h) / t)
    except (ValueError, TypeError, ZeroDivisionError, OverflowError):
        pass
    return out


OE_P_CUT = 2 * stats.norm.sf(3.0)   # v2.6: odd/even fails below the two-sided 3-sigma normal tail (0.0027)
# vet() keeps full precision; values are rounded only when written (Code Router review, S4: thresholds on rounded
# values moved boundary cases, e.g. cen_sig 2.996 -> 3.00)
OUT_ROUND = dict(crowdsap=3, depth_ppm=1, snr=2, snr_clip=2, null_chi2red=3, max_frac=3, odd_even_sig=2, sec_sig=2, sec_depth_ppm=1,
                 sap_ratio=2, crowd_intr=3, wing_frac=3, wing_sig=2, cen_dx_mpix=3, cen_dy_mpix=3, cen_sig=2,
                 cen_offset_pix=3, cen_sig_det=2, cen_offset_pix_det=3, cen_shift_sig=2, cen_shift_sig_raw=2, half_z=2,
                 half_z_all=2, season_minfrac=3, ph05_snr=2, ph05_frac=3, ph05_share=3,
                 ttv_rms_min=2, occ_max_frac=4, odd_even_sig_emp=2, cen_sig_det_cal=2, cen_det_null_scale=3, sec_phase=3, sec_sig_scan=2, sec_scan_cut=2,
                 sec_half_min=3, odd_even_dof_emp=2, dur_ratio=3, dens_rho=4, dens_rho_lo=4, dens_t14max_h=3,
                 # v2.6.4 robust secondary: 6 decimals, so a row re-scored from the CSV keeps its verdict
                 sec_sig_rob=6, sec_depth_rob_ppm=4, sec_phase_rob=4, sec_sig_scan_rob=6, sec_half_min_rob=6)


# verdict thresholds the rounded value must not cross (v2.6.1): a rounded value on the other side of one of them keeps 6
# decimals, so a row re-scored from the CSV gets the verdict vet() gave
ROUND_GUARD = dict(sec_sig=(3.0, 5.0), sec_half_min=(1.5, 3.0), odd_even_sig=(3.0,), odd_even_sig_emp=(3.0,), snr=(7.0,),
                   snr_clip=(7.0,), half_z=(4.0,), cen_sig=(3.0,), sec_sig_scan=(4.0,), dur_ratio=(DENS_WARN, DENS_FAIL))


def round_row(o):
    """Round a vetted row for output, in place (after verdict()). Verdict-relevant values keep the side of their
    thresholds (v2.6.1): sec_sig_scan against sec_scan_cut as well, and the p-values against the 3-sigma tail"""
    fin = lambda v: isinstance(v, (float, np.floating)) and np.isfinite(v)
    raw = {k: float(o[k]) for k in OUT_ROUND if fin(o.get(k))}
    for k, n in OUT_ROUND.items():
        if k not in raw: continue
        v, r = raw[k], round(raw[k], n)
        th = list(ROUND_GUARD.get(k, ()))
        if k == 'sec_half_min': th.append(SEC_HALF_CUT)
        if k == 'sec_sig_scan': th += [SEC_SCAN_CUT]
        if any((v >= T) != (r >= T) for T in th):
            r = round(v, 6)
        o[k] = r
    if 'sec_sig_scan' in raw and 'sec_scan_cut' in raw:       # the pair is compared with each other
        a_, c_ = raw['sec_sig_scan'], raw['sec_scan_cut']
        if (a_ >= c_) != (o['sec_sig_scan'] >= o['sec_scan_cut']):
            o['sec_sig_scan'], o['sec_scan_cut'] = round(a_, 6), round(c_, 6)
    for k in ('season_p', 'season_p_all'):
        v = o.get(k)
        if fin(v): o[k] = float('%.3g' % v)
    v = o.get('odd_even_p_emp')                                # compared with OE_P_CUT: 8 digits, exact across the cut
    if fin(v):
        r = float('%.8g' % v)
        o['odd_even_p_emp'] = float(v) if (v < OE_P_CUT) != (r < OE_P_CUT) else r
    return o
# v2.2 consistency cutoffs (set on held-out main01+02, checked on s20k; see verdict); CLI options override
V22_CUTS = dict(ph05_frac=0.4, ph05_sigma=4.0, half_z=4.0, season_p=1e-3, season_frac=0.3)


# --kbonus only: flipped-control false alarms on KBonus PSF light curves have weak seasons, secondaries and clipped snr
KBONUS_CUTS = dict(snr_clip=10.0, season_minfrac=0.5, sec_sig=4.0)


CEN_MODE = 'raw'         # v2.5 pooled detector centroid significance: raw (v2.4) | cal (cen_sig_det_cal)
OE_MODE = 'emp'          # v2.5 odd/even: emp (default, per-class scatter, odd_even_sig_emp) | scaled (v2.4, / sqrt(scale))
SNR_MODE = 'raw'         # v2.5 snr_clip floor: raw (v2.4) | cal (also snr_clip / sqrt(scale) >= min_snr)
PH05_MODE = 'raw'        # v2.5 phase-0.5 snr: raw (v2.4) | scaled (/ sqrt(scale))
SEC_MODE = 'gated'       # secondary significance mode (verdict cuts['sec_mode'] / --sec-mode): gated (v2.6 default) | raw (v2.5) | scaled (v2.4) | tier
SEC_HALF_CUT = 3.0       # v2.6 gated: raw sec_sig counts when the secondary is >= this in both mission halves (sec_half_min)
# v2.5 defaults (vq6 Oracle evaluation, 2026-12-18): sec raw + odd/even emp is the one variant set that fails Kepler-1541 b
# (Gaia DR4 SB1) without the snr-calibrated floor, which costs injected planets at snr 7-10; ph05 scaled and cen cal
# let more false positives through and stay switches
SEC_SCAN_CUT = 4.0       # v2.5 secondary-local: significance of the secondary against its own phase scan


def occultation_ok(o):
    """v2.5: the secondary is at phase 0.5 (within half a duration) and no deeper than occ_max_frac x depth"""
    g = lambda k: o.get(k, np.nan)
    P_, dh, sp = g('period_d'), g('duration_h') / 24, g('sec_phase')
    if not (np.isfinite(P_ + dh + sp) and P_ > 0):
        return False
    near05 = abs(sp - 0.5) <= max(0.5 * dh / P_, 0.005)
    return bool(near05 and g('occ_max_frac') > 0.03 and g('sec_depth_ppm') <= g('occ_max_frac') * g('depth_ppm'))


def _secondary_checks(o, cu, scale):
    """the secondary-eclipse tests of verdict() on one view of the row (v2.6.4: the raw columns, or the event-robust
    ones substituted): returns (fails, warns, ss); ss is the --sec-mode significance (kb-secondary uses it)"""
    sf, sw = [], []
    g = lambda k: o.get(k, np.nan)
    mode = cu.get('sec_mode', SEC_MODE)
    ss_scaled = g('sec_sig') / math.sqrt(scale)
    if mode in ('raw', 'tier'):
        ss = g('sec_sig')
    elif mode == 'gated':
        scn, cut_, hm_ = g('sec_sig_scan'), g('sec_scan_cut'), g('sec_half_min')
        if not np.isfinite(cut_): cut_ = SEC_SCAN_CUT        # v2.6.1: the global floor where the row has no per-star cut
        has_cols = 'sec_sig_scan' in o or 'sec_half_min' in o
        if not has_cols:
            ss = ss_scaled                                   # rows before v2.5: v2.4
        elif not (np.isfinite(scn) or np.isfinite(hm_)):
            # v2.6.1: neither confirmation can be computed (too few phase windows, zero MAD, no half coverage): a deep
            # secondary falls back to the v2.5 raw rule so a red-noise star cannot hide a 40 %-deep 20-sigma dip
            ss = g('sec_sig') if g('sec_depth_ppm') > 0.2 * g('depth_ppm') else ss_scaled
            if g('sec_sig') >= 3: sw.append('secondary-unconfirmable')
        else:
            sec_conf = (scn >= cut_) or (hm_ >= float(cu.get('sec_half_cut', SEC_HALF_CUT)))
            ss = g('sec_sig') if sec_conf else ss_scaled
    else:
        ss = ss_scaled
    sfrac = cu.get('sec_frac', 0.03) if ss < 10 else 0.01      # v2.6.2: a >= 10 sigma secondary fails from 1 % of the depth
    sec_hit = ss >= 5 and g('sec_depth_ppm') > sfrac * g('depth_ppm')
    if mode == 'tier' and not sec_hit:
        sec_hit = g('sec_sig') >= 3 and g('sec_depth_ppm') >= 0.10 * g('depth_ppm')
    if sec_hit:
        # v2.5: a secondary at phase 0.5 (within half a duration, the scan's resolution) no deeper than a planet's
        # occultation can be (occ_max_frac, an upper bound from the period and duration: albedo 1 + no-redistribution
        # dayside, so no further error margin) is the planet's own occultation: a warning (Kepler-10 b). Only short
        # periods reach occ_max_frac > 0.03. An EB whose secondary is within that bound cannot be told apart by depth
        # alone (DeepSeek review): the warning names it. Rows without occ_max_frac (older versions) keep the 3 % rule.
        if occultation_ok(o):
            sw.append('secondary-occultation')
        else:
            sf.append('secondary')
    # v2.5 (Kepler-1541 b): a deep secondary (> 20 % of the transit, any phase, so eccentric orbits too) that stands out
    # of its own phase scan (sec_sig_scan >= SEC_SCAN_CUT) at raw sec_sig >= 3 fails even where the red-noise scale hides
    # it. No planetary occultation reaches 20 % (occ_max_frac <= 0.1). Rows without sec_sig_scan: not applied.
    # Needs --known (as the production runs use): an unmasked sibling at a commensurate period folds to one phase too.
    elif (g('depth_ppm') > 0 and g('sec_depth_ppm') > 0.2 * g('depth_ppm') and g('sec_sig') >= 3
          and g('sec_sig_scan') >= (g('sec_scan_cut') if np.isfinite(g('sec_scan_cut')) else SEC_SCAN_CUT) and g('sec_half_min') >= 1.5
          and not occultation_ok(o)):                     # (occultation_ok cannot hold above 20 %: defensive)
        sf.append('secondary-local')
    if cu.get('kbonus') and (ss >= KBONUS_CUTS['sec_sig'] and g('sec_depth_ppm') > 0.03 * g('depth_ppm')
                             and 'secondary' not in sf and not occultation_ok(o)):
        sf.append('kb-secondary')                    # v2.5 allowance too; appended by verdict() at its old place
    return sf, sw, ss


ROB_KEYS = dict(sec_sig='sec_sig_rob', sec_depth_ppm='sec_depth_rob_ppm', sec_phase='sec_phase_rob',
                sec_sig_scan='sec_sig_scan_rob', sec_half_min='sec_half_min_rob')
SEC_ROB_FRAC = 0.6       # v2.6.4: event-driven only if the robust significance is <= this fraction of the raw one
SEC_ROB_MIN_TR = 10      # v2.6.4: ... and only on rows with at least this many transits (n_tr)
SEC_ROBUST = True        # v2.6.4: a secondary fails only if the event-robust view fails too (cuts['sec_robust'] / --sec-robust)


def verdict(o, min_events, min_snr=7.0, cuts=None):
    cu = dict(V22_CUTS, **(cuts or {}))
    if o.get('fails') == 'no-data':
        return
    f, warn = [], []
    g = lambda k: o.get(k, np.nan)
    s2 = g('null_chi2red'); scale = max(1.0, s2) if np.isfinite(s2) else 1.0
    if not np.isfinite(g('null_chi2red')): warn.append('no-null-calibration')   # scale fell back to 1 (MAI-2 review 5)
    w_ok = g('snr_w') >= min_snr and g('snr_w_drop1') >= min_snr      # NaN (not computed) = no rescue
    if w_ok: warn.append('snr-whitened')
    if not g('snr') >= min_snr and not w_ok: f.append('snr')
    if o['n_tr'] < min_events: f.append('few-transits')
    # odd/even (v2.6, MAI-2 review 2): 'emp' judges the Welch t of the per-class scatter by its p-value (odd_even_p_emp
    # < the 3-sigma two-sided tail); v2.5 rows without it keep odd_even_sig_emp >= 3; where the per-class value is not
    # finite (a class with < 2 events) the scaled odd_even_sig decides, so a NaN never switches the veto off
    pe, se = g('odd_even_p_emp'), g('odd_even_sig_emp')
    if not np.isfinite(pe) and np.isfinite(se) and np.isfinite(g('odd_even_dof_emp')):
        pe = two_sided_p(se, g('odd_even_dof_emp'))       # v2.6.1: p missing, dof present: recompute (v2.5 rows without dof keep t >= 3)
    if cu.get('oe_mode', OE_MODE) == 'emp' and np.isfinite(pe):
        oe_hit = pe < OE_P_CUT
    elif cu.get('oe_mode', OE_MODE) == 'emp' and np.isfinite(se):
        oe_hit = se >= 3
    else:
        oe_hit = g('odd_even_sig') >= 3
    # v2.6.1: an odd or even class with < 2 events (an empty parity class, one transit per class) gives no per-class
    # contrast: a warning, not a fail
    on_, en_ = g('odd_n'), g('even_n')
    if (np.isfinite(on_) and on_ < 2) or (np.isfinite(en_) and en_ < 2) or not (np.isfinite(se) or np.isfinite(g('odd_even_sig'))):
        warn.append('odd-even-untested')
    if oe_hit: f.append('odd-even')
    # secondary significance on the same calibrated errors; hot-Jupiter occultations are ~1 % of the
    # transit depth, eclipsing-binary secondaries usually far more
    # secondary significance (v2.5 sec_mode, coordinator / Gemini review): 'scaled' (v2.4, sec_sig / sqrt(scale)),
    # 'raw' (sec_sig as measured: noise_per_window already takes the larger of white and red noise, so dividing by the
    # per-transit chi2 scale may count the red noise twice), 'tier' (raw, plus raw >= 3 when sec / depth >= 0.10).
    # Default raw since the vq6 evaluation (MAI-2 review 1, Gemini review): null_chi2red is the transit-to-transit depth
    # scatter, not the noise of a phase-coherent stacked secondary; dividing by it let Kepler-1541 b (an SB1) pass.
    # v2.6 'gated' (default, MAI-2 review of v2.5): the raw significance counts only where the secondary is confirmed
    # as a phase-coherent eclipse, i.e. it stands out of its own phase scan (sec_sig_scan >= sec_scan_cut) or holds in
    # both mission halves (sec_half_min >= sec_half_cut); otherwise the v2.4 scaled value. Red-noise / phase-coherent
    # variability whose deepest scan window reaches raw 5 sigma no longer fails a planet; Kepler-1541 b (raw 7.2,
    # 3.2 sigma in each half) still does. Rows without the v2.5 columns: scaled (v2.4).
    # v2.6.4 (a KBonus background-source candidate): the secondary tests run on the raw columns and, where the row has them, on
    # the event-robust columns (the scan with the 1-3 strongest-dip events of each window dropped, ROB_KEYS). A raw
    # secondary-family fail stands only if the robust view fails as well; otherwise it was made by a few events (a glitch,
    # single-event junk) and only warns 'secondary-event-driven'. The robust view never adds a fail. Rows without the
    # robust columns (before v2.6.4) and --sec-robust off: v2.6.3.
    sf, sw, ss = _secondary_checks(o, cu, scale)
    rob_on = cu.get('sec_robust', SEC_ROBUST)
    if isinstance(rob_on, str): rob_on = rob_on.strip().lower() not in ('0', 'off', 'false', 'no', '')   # name@key:value cuts
    # only a secondary the drop really removes counts as event-driven (robust <= SEC_ROB_FRAC x raw): a secondary that
    # merely slides under a threshold (the 20 % depth line, the 4-sigma kb cut) after losing k / n of its events is not
    # and only with >= SEC_ROB_MIN_TR transits: with fewer, one orbit is > 10 % of the data (gate: 2 inverted false alarms
    # at 181 / 237 d with 6 / 4 transits were released, against 1 confirmed planet with 5 transits)
    if (sf and rob_on and np.isfinite(g('sec_sig_rob')) and g('sec_sig_rob') <= SEC_ROB_FRAC * g('sec_sig')
            and g('n_tr') >= SEC_ROB_MIN_TR):
        rv = dict(o); rv.update({k: o.get(r_, np.nan) for k, r_ in ROB_KEYS.items()})
        rf, _, _ = _secondary_checks(rv, cu, scale)
        if not rf:
            sf = []; sw.append('secondary-event-driven')
    warn += sw
    f += [x for x in sf if x != 'kb-secondary']
    if not g('chi2_p_clip') > 1e-3:
        # v2.5: depths consistent once each transit is measured at its own (smoothed) time, with the timing shifts
        # correlated from transit to transit (TTVs, not noise): a warning
        if g('chi2_p_ttv') > 1e-3 and g('ttv_coh_p') < 1e-3:
            warn.append('inconsistent-depths-ttv')
        else:
            f.append('inconsistent-depths')
    if not g('max_frac') < 0.5: f.append('one-event')
    # v2.4: the snr must hold without the clipped events in every mode (a single glitch could carry 'snr' over the
    # floor: 99 events at 0.65 sigma + one at 8 sigma give snr 7.2, snr_clip 6.5). A missing or non-finite snr_clip
    # fails ('no-snr-clip'), except for rows from older versions re-scored with --legacy-rows (cuts['legacy']), where
    # it is only named in warn (review finding 5).
    sc = g('snr_clip')
    if not np.isfinite(sc):
        (warn if cu.get('legacy') else f).append('no-snr-clip')
    elif not sc >= min_snr:
        if not w_ok: f.append('snr-clipped')
    elif cu.get('snr_mode', SNR_MODE) == 'cal' and not sc / math.sqrt(scale) >= min_snr: f.append('snr-calibrated')
    if cu.get('kbonus'):
        # KBonus background sources: the SAP aperture is mostly the bright neighbour, so the SAP/PSF depth ratio
        # tests the neighbour, not this source. The clipped-snr floor is applied above for every mode (v2.4).
        # KBonus v1 cuts (2026-12-16, docs/background_stars.md 5d): set on the 23 stage-1 flipped passes as
        # negatives and 193 confirmed planets as positives; held-out pilot flipped passes 3 -> 0. All three only
        # with --kbonus, so main-run verdicts are unaffected (tests/py/test_vet_kbonus_cuts.py).
        if np.isfinite(sc) and min_snr <= sc < KBONUS_CUTS['snr_clip']: f.append('kb-snr-clipped')
        if g('season_minfrac') < KBONUS_CUTS['season_minfrac']: f.append('kb-seasonal')
        # v2.6 (MAI-2 review 3): ss, the --sec-mode significance (_secondary_checks); v2.6.4: robust view as above
        if 'kb-secondary' in sf: f.append('kb-secondary')
    else:
        # PDC removes the contaminating flux that SAP keeps, so a transit on the target is shallower in SAP by
        # CROWDSAP: compare the ratio with CROWDSAP, not 1 (DeepSeek review 2026-12-17; a true planet on a star with
        # CROWDSAP 0.4 gave sap_ratio ~0.4 and failed). Missing or non-positive CROWDSAP -> 1 as before.
        # v2.4 review (B3): against the in-transit mean CROWDSAP (crowd_intr; the cadence median for rows without it).
        # Missing -> 1 as before; CROWDSAP <= 0 leaves no expected SAP dip: the test cannot be made (M1)
        cw = g('crowd_intr')
        if not np.isfinite(cw):
            cw = g('crowdsap')
        if np.isfinite(cw) and cw <= 0:
            warn.append('sap-pdc-indeterminate')
        elif not 0.5 < g('sap_ratio') / (cw if np.isfinite(cw) else 1.0) < 2:
            f.append('sap-pdc')
        if not np.isfinite(cw):
            warn.append('no-crowdsap')       # v2.5 (MAI-2): compared with 1, as before (the stricter choice), but named
    # The flux-weighted centroid gives the source's offset from the out-of-transit photocentre, not
    # from the target; 1-3 px shifts are common on confirmed planets (19 of 195 on s20k), so only a
    # shift past 3 px (12") fails and a smaller significant one asks for a difference image.
    # v2.4 pooled fallback (2026-12-17, agreed with Duet): where the per-quarter offset is indeterminate (no quarter
    # passes the expected-snr cut, optimiser not converged, Hessian not positive definite), uncalibrated (< 3 null
    # offsets) or the shift itself is indeterminate, v2.3's pooled detector-frame rule decides (cen_sig_det,
    # cen_offset_pix_det), named centroid-offset-pooled. Without it, weak near-threshold signals could no longer fail
    # the centroid test (568 of 2,246 snr >= 7 rows in the full main06-09 re-vet at 38eb7838).
    if 'cen_sig_det' not in o and 'cen_mirrored' not in o:
        # rows from versions before 2.4 (re-scored with --legacy-rows) carry only the detector-frame values, under the
        # old names: use them, or the centroid test would silently not run (DeepSeek final check)
        # (written into the row, which verdict() annotates in place anyway)
        o['cen_sig_det'] = o.get('cen_sig', np.nan); o['cen_offset_pix_det'] = o.get('cen_offset_pix', np.nan)
    pooled = (o.get('cen_indeterminate') == 1 or o.get('cen_offset_indeterminate') == 1
              or o.get('cen_offset_uncalibrated') == 1)
    # Which estimator decides (2026-12-17, scorecard + held-out + inverted false alarms): the per-quarter sky fit is
    # needed only where a star's pixel axes change orientation between seasons (module 13 mirrors them), because there
    # a real sky offset cancels in the mission-average detector-frame shift. Elsewhere the two estimators measure the
    # same vector, and the per-quarter one proved unstable both ways: it failed planted ON-target planets with sky
    # offsets of 3.8-22 px at cen_sig 3.8-8 where the pooled offset was 0.3-2.3 px (and KIC 3858164: 3.83 px at 3.93 vs
    # 1.49 px), and it passed an inverted false alarm (KIC 10724621: pooled 4.2 px at 45 sigma, sky 1.8 sigma). So the
    # pooled detector-frame rule (crowding-scaled offset) decides unless the axes are mirrored; a fail-level sky offset
    # the pooled rule does not confirm only warns (centroid-sky-offset).
    use_sky = (not pooled and o.get('cen_mirrored') == 1 and o.get('cen_n_quarters_fit', 0) >= 2
               and o.get('cen_orient_unknown') != 1)          # sky decides only with known orientation and >= 2 quarters
    if not pooled and o.get('cen_mirrored') == 1 and o.get('cen_n_quarters_fit', 0) < 2:
        # a per-quarter offset fitted from ONE quarter is that quarter's shift over its depth (a quarter-local centroid
        # systematic): it never decides; the pooled rule does (Code Router reviews, S3 and the rule review)
        warn.append('centroid-one-quarter')
    csd = (g('cen_sig_det_cal') if cu.get('cen_mode', CEN_MODE) == 'cal' and np.isfinite(g('cen_sig_det_cal'))
           else g('cen_sig_det'))
    if not use_sky:
        if csd >= 3 and g('cen_offset_pix_det') > 3.0:
            f.append('centroid-offset-pooled' if pooled else 'centroid-offset')
        elif csd >= 3 and g('cen_offset_pix_det') > 1.0: warn.append('centroid-check')
        # also when only uncalibrated (< 3 null offsets): on a mirrored star the pooled shift can cancel a real sky
        # offset, so a fail-level sky offset must at least ask for a difference image (DeepSeek final check)
        sky_ok = o.get('cen_indeterminate') == 0 and o.get('cen_offset_indeterminate') != 1
        if (sky_ok and (not pooled or o.get('cen_mirrored') == 1) and g('cen_sig') >= 3 and g('cen_offset_pix') > 3.0
                and not any(x.startswith('centroid-offset') for x in f)):
            warn.append('centroid-sky-offset')
            if 'centroid-check' not in warn:
                warn.append('centroid-check')
    elif g('cen_sig') >= 3 and g('cen_offset_pix') > 3.0:
        f.append('centroid-offset')              # sky rule: mirrored star, known orientation, >= 2 fit quarters
    elif g('cen_sig') >= 3 and g('cen_offset_pix') > 1.0: warn.append('centroid-check')
    if use_sky and g('cen_sig_det') >= 3 and g('cen_offset_pix_det') > 3.0 and not any(x.startswith('centroid-offset') for x in f):
        # a mirrored star whose pooled shift would have failed (v2.3 veto) but whose sky fit does not confirm it: a
        # difference image decides (Code Router review of the rule)
        warn.append('centroid-pooled-offset')
        if 'centroid-check' not in warn:
            warn.append('centroid-check')
    if o.get('cen_orient_unknown') == 1:
        warn.append('centroid-orientation-unknown')
    # v2.4: a strong shift with a small implied offset still asks for a difference image (KIC 9412623 cen_sig 7.8 at
    # 0.80 px, KIC 10121344 5.1 at 0.93 px in main06-09), whichever estimator decides (Code Router review, S5); not
    # below 0.5 px, where a high-SNR planet's tiny photocentre motion in a crowded aperture is expected (scorecard:
    # 1,611 on-target warnings without the floor)
    cs5, co5 = (g('cen_sig'), g('cen_offset_pix')) if use_sky else (g('cen_sig_det'), g('cen_offset_pix_det'))
    if cs5 >= 5 and (not np.isfinite(co5) or co5 > 0.5) and 'centroid-check' not in warn and not any(x.startswith('centroid-offset') for x in f):
        warn.append('centroid-check')
    if o.get('cen_no_wcs') == 1:
        warn.append('no-wcs')
    # v2.4: on a mirrored star the v2.3 pooled shift significance (cen_sig_det) is strong but the per-quarter combined
    # shift significance is not: an estimator disagreement (review of 9b012f1, item 0.3). Only there does it mean
    # anything: on other stars the pooled rule decides and the warning fired on 81 genuine planets (re-vet scorecard).
    if (use_sky and np.isfinite(g('cen_shift_sig_raw')) and np.isfinite(g('cen_sig_det'))
            and g('cen_sig_det') >= 5 and g('cen_shift_sig_raw') < 3):
        warn.append('centroid-disagree')
    if o.get('cen_indeterminate') == 1 or o.get('cen_offset_indeterminate') == 1:
        warn.append('centroid-indeterminate')
    elif o.get('cen_offset_uncalibrated') == 1:
        warn.append('centroid-uncalibrated')
    if not 0 < g('depth_ppm') < 50000: f.append('depth')
    # dip not confined to the transit window (modulation, wide eclipse): see wing_frac in vet()
    # warning only: as a failure it cost 4 of 207 held-out confirmed planets (main01+02) for 1 false positive
    if abs(g('wing_frac')) > 0.3 and abs(g('wing_sig')) > 3:
        warn.append('wide-dip')
        # v2.6.2: a very strong positive wing excess is not a confined transit (inverted/variable light curves)
        if g('wing_frac') > 0.4 and g('wing_sig') > 10: f.append('wide-dip-strong')
    # v2.6.3: duration vs the star's density at this period (columns only exist when --stellar is on, never for --kbonus)
    if o.get('dens_status') == 'unknown': warn.append('density-unknown')
    elif np.isfinite(g('dur_ratio')):
        if g('dur_ratio') > DENS_FAIL: f.append('duration-density')
        elif g('dur_ratio') > DENS_WARN: warn.append('duration-density')
    # 330-400 d: Kepler's orbit puts the star on the same CCD module every ~372 d
    if 330 < g('period_d') < 400: warn.append('annual-period')
    if g('shape') < 0.3: warn.append('v-shape')     # v2.5 (MAI-2): computed but unused before; a warning only
    # v2.2: set on held-out main01+02 (1 of 193 v2.1-passing confirmed planets lost, 11 of 53 false
    # positives removed) and checked on s20k (1 of 190 lost, 10 of 50 removed)
    # v2.3: phase 0.5 fails only on >= min_events windows there, not driven by one of them (largest share
    # < 0.5, as max_frac for the transit); otherwise the same signal is only a warning (ph05-sparse).
    # A test that could not be computed is named in warn (no-ph05, no-season, no-half): not a pass of it.
    p05 = g('ph05_snr') / (math.sqrt(scale) if cu.get('ph05_mode', PH05_MODE) == 'scaled' else 1.0)
    if abs(g('ph05_frac')) > cu['ph05_frac'] and abs(p05) > cu['ph05_sigma']:
        if g('ph05_n') >= max(3, min_events) and g('ph05_share') < 0.5:
            f.append('antiphase' if g('ph05_frac') < 0 else 'half-period')
        else:
            warn.append('ph05-sparse')
    if g('half_z') > cu['half_z']: f.append('half-mission')
    if g('season_p') < cu['season_p'] and g('season_minfrac') < cu['season_frac']: f.append('seasonal')
    if 'ph05_n' in o or 'half_z' in o:
        for k, name in (('ph05_snr', 'no-ph05'), ('season_p', 'no-season'), ('half_z', 'no-half')):
            if not np.isfinite(g(k)): warn.append(name)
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


def pos_float(x):
    """argparse type: a finite number > 0 (rejects nan, inf, negatives, 0 and text)"""
    try:
        v = float(x)
    except ValueError:
        raise argparse.ArgumentTypeError(f'not a number: {x!r}')
    if not (math.isfinite(v) and v > 0):
        raise argparse.ArgumentTypeError(f'must be finite and > 0: {x!r}')
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv'); ap.add_argument('--outdir', default='vetp'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--top', type=int, default=100000); ap.add_argument('--min-events', type=int, default=3)
    ap.add_argument('--min-snr', type=pos_float, default=7.0, help='snr floor (7; ~5.5 only for a calibrated sub-threshold stage)')
    ap.add_argument('--phase05-min-frac', type=pos_float, default=V22_CUTS['ph05_frac'], help='phase-0.5 |depth| / transit depth (0.4)')
    ap.add_argument('--phase05-min-sigma', type=pos_float, default=V22_CUTS['ph05_sigma'], help='phase-0.5 |snr| (4)')
    ap.add_argument('--half-min-z', type=pos_float, default=V22_CUTS['half_z'], help='half-mission z (4)')
    ap.add_argument('--season-max-p', type=pos_float, default=V22_CUTS['season_p'], help='season chi2 p below this ... (1e-3)')
    ap.add_argument('--season-min-frac', type=pos_float, default=V22_CUTS['season_frac'], help='... and shallowest season / mean below this (0.3)')
    ap.add_argument('--kbonus', action='store_true', help='KBonus background sources: no SAP/PDC test, snr on clipped events')
    ap.add_argument('--sec-mode', default=SEC_MODE, choices=('gated', 'scaled', 'raw', 'tier'),
                    help='secondary significance: gated (default, v2.6: raw only when scan- or half-mission-confirmed, else scaled), '
                         'raw (v2.5), scaled (v2.4, / sqrt(null_chi2red)), tier (raw + >= 3 sigma at >= 10 %% depth)')
    ap.add_argument('--oe-mode', default=OE_MODE, choices=('emp', 'scaled'),
                    help='odd/even significance: emp (default, per-class scatter), scaled (v2.4, / sqrt(null_chi2red))')
    ap.add_argument('--sec-robust', default='on', choices=('on', 'off'),
                    help='v2.6.4: a secondary fails only if it also fails with the 1-3 strongest-dip events of each scan window '
                         'dropped (on, default); off = v2.6.3')
    ap.add_argument('--legacy-rows', action='store_true', help='rows from versions before 2.4: a missing snr_clip only warns (no-snr-clip)')
    ap.add_argument('--stellar', default='auto', help="v2.6.3 duration-vs-density check: DR25 stellar CSV (stellar_density.fetch_dr25_stellar), "
                    "'auto' (default: $VET_STELLAR or CACHE/dr25_stellar.csv, fetched when absent; off with a message if unavailable) or 'none'. "
                    "Ignored with --kbonus (background sources are not the target star)")
    ap.add_argument('--known', help='CSV kic,period_d,epoch_mjd,duration_h of known transits to cut out')
    ap.add_argument('--siblings', help='CSV kic,pass,period_d,epoch_mjd,duration_h of the search\'s detections (e.g. the '
                    'candidate CSV itself): a candidate row with a pass column is vetted with the transits of its own '
                    'star\'s EARLIER passes cut out, as the search masked them (load_siblings). Off: unchanged')
    a = ap.parse_args()
    if a.min_events < 1:
        ap.error('--min-events must be >= 1')
    cuts = dict(ph05_frac=a.phase05_min_frac, ph05_sigma=a.phase05_min_sigma, half_z=a.half_min_z,
                season_p=a.season_max_p, season_frac=a.season_min_frac)
    if a.kbonus:
        cuts['kbonus'] = 1
        cuts.update({f'kb_{k}': v for k, v in KBONUS_CUTS.items()})
    if a.legacy_rows:
        cuts['legacy'] = 1
    if a.sec_mode != SEC_MODE:
        cuts['sec_mode'] = a.sec_mode
    if a.oe_mode != OE_MODE:
        cuts['oe_mode'] = a.oe_mode
    if a.sec_robust == 'off':
        cuts['sec_robust'] = 0
    cfg = f'v{VERSION} min_snr={a.min_snr} min_events={a.min_events} ' + ' '.join((f'{k}={v:g}' if isinstance(v, (int, float)) else f'{k}={v}') for k, v in cuts.items())
    stellar = None if a.kbonus else load_stellar(a.stellar, a.cache)
    if stellar is not None:
        cfg += f' dens_check=on(fail>{DENS_FAIL:g},warn>{DENS_WARN:g},nsig={DENS_NSIG:g},e={DENS_ECC:g})'
    print('vet_periodic', cfg, file=sys.stderr)
    known = {}
    if a.known:
        for r in csv.DictReader(open(a.known)):
            try:
                known.setdefault(str(int(r['kic'])), []).append((float(r['period_d']), float(r['epoch_mjd']), float(r['duration_h']) / 24))
            except (ValueError, KeyError):
                continue
    sibs = load_siblings(a.siblings) if a.siblings else {}
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.csv)))[:a.top]
    outs = []
    for c in rows:
        try:
            others = known.get(str(int(c['kic'])), ())
            if sibs:
                others = tuple(others) + sibling_others(sibs, c)
            o, p = vet(c, fetch(int(c['kic']), a.cache), others, min_snr=a.min_snr)
            if stellar is not None:
                o.update(density_columns(stellar.get(int(float(c['kic']))), o.get('period_d', np.nan), o.get('duration_h', np.nan), o.get('depth_ppm', np.nan)))
            verdict(o, a.min_events, a.min_snr, cuts)
            if p is not None:
                plot(os.path.join(a.outdir, f"{c['kic']}_{float(c['period_d']):.4f}.png"), o, p)
        except Exception as ex:
            o = dict(kic=c['kic'], period_d=c['period_d'], fails=f'error: {str(ex)[:80]}', **{'pass': 0})
        o['vet_cfg'] = cfg
        outs.append(o)
        print(o['kic'], o.get('period_d'), o.get('fails') or 'PASS', file=sys.stderr, flush=True)
    keys = []
    for o in outs:
        keys += [k for k in o if k not in keys]
    with open(os.path.join(a.outdir, 'metrics.csv'), 'w', newline='') as f:
        for o in outs:                     # rounded for output only (the verdict used the raw values)
            round_row(o)
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(outs)
    print(f"{sum(o.get('pass', 0) for o in outs)} of {len(outs)} pass", file=sys.stderr)


if __name__ == '__main__':
    main()
