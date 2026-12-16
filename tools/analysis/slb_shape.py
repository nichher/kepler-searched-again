#!/usr/bin/env python3
"""Shape test for self-lensing-binary (SLB) candidates from the flipped-light-curve search.
A white dwarf lensing its companion gives a symmetric, roughly flat-topped brightening of
~0.05-0.2% lasting a few hours, repeating identically every orbit, with no eclipse in between.
The flipped search's top candidates were instead repeated stellar flares (fast rise, slow
exponential decay), eclipsing-binary ringing next to deep eclipses, and pulsating stars.
This tool separates them with five checks, per event and stacked over all events:
  1. Asymmetry: mean flux in the decay wing [dur/2, 3dur/2] minus the rise wing
     [-3dur/2, -dur/2], normalised by the pulse amplitude (outer wings, so the result does
     not depend on where the peak sits inside the central window), plus the mean in the
     tail window [dur, 2*dur]. Flares are strongly positive on both; a lensing pulse is ~0.
  2. Shape: chi2 of a symmetric trapezoid vs a flare template (fast exponential rise,
     slower exponential decay), fit to the stacked, per-event-detrended points near phase 0.
  3. Consistency: per-event amplitudes (and trapezoid widths where the SNR allows) against
     a constant. Lensing repeats identically; flares do not.
  4. Variability and half-orbit dip: out-of-event variability amplitude (6 h bins high-passed
     against a 2.25 d rolling median, events excluded) versus the pulse amplitude, and the
     mean depth in a duration-wide window half an orbit from the pulse. A dip much deeper
     than the pulse is a stellar eclipse, which rules out a white dwarf; a dip only
     comparable to the pulse is the white dwarf's own occultation (KOI-3278 shows one) and
     does not. A narrow deep dip within 2 d of the pulse (ringing next to an eclipse) is
     also flagged. Peak amplitude is gated too: SLB pulses are 0.05-0.2%, so a stacked peak
     above 0.3% is a flare or variable whatever its shape.
  5. Verdict: slb-like / flare / eb / variable / unclear, one line per candidate. slb-like
     additionally requires a repeating pulse: at least 2 events with data, a pulse above
     3 sigma in at least 2 events, and those significant events must be a majority of the
     events with data (covered events showing nothing count against it; events in gaps are
     already excluded). Per-event SNR is box amplitude over its white+red-noise error,
     inflated in quadrature by var_amp/3.29 (out-of-event variability on pulse timescales;
     var_amp is a p95-p5 range, and 2*1.645 = 3.29 is the Gaussian range-to-sigma
     conversion), so bumps riding on stellar wiggles do not count as significant pulses. Raw and gate SNRs are both reported. A second,
     many-event path covers the opposite regime (a real pulse too faint per event for
     the majority rule, e.g. KOI-3278: ~1-2 sigma per event over 16 events): with at
     least 6 events with data, slb-like is also reachable when the inverse-variance
     stacked amplitude (per-event gate errors, i.e. white+red noise with var_amp/3.29
     added in quadrature) is at least 5 sigma, the per-event amplitudes are consistent
     with one constant pulse (chi2 against the weighted mean, p > 0.01, so a few big
     events plus empty covered events fail), at least 2/3 of the events have positive
     amplitude, and the stacked SNR excluding the single highest-SNR event is still at
     least 3 sigma (no one event drives the stack). The many-event path only rescues a
     candidate that fails the majority rule; the eclipse, peak-amplitude, variability,
     flare-shape and symmetry checks above/below apply unchanged, so it cannot override
     an eb/flare/variable verdict. Stacked amplitude, SNR, chi2/p, positive fraction,
     binomial sign p-value and leave-best-out SNR are reported for every candidate.
     The amp_snr >= 3 detection gate uses one conservative noise error (the largest of
     the median per-event error / sqrt(nev), the stacked red noise and the stacked
     white noise), not the most optimistic of several; event-to-event amplitude
     scatter is deliberately excluded from it, since the consistency checks above are
     what judge scatter. If var_amp cannot be measured (too few variability bins),
     the gate error falls back to the median per-event error instead of silently
     dropping the variability term, and var_fallback is set in the metrics.
Input: CSV with columns kic, P (days), ep (epoch of one pulse, MJD), dur (hours), nev
(nev optional; common aliases P_d/period, ep_mjd/epoch, dur_h are accepted). Rows with
non-finite P/ep/dur, P <= 0 or dur <= 0 (or unparseable/missing values) are reported
unclear with the reason and skipped; they do not stop the run. Light curves
come from vet_events.fetch()/load() (long-cadence PDCSAP, per-quarter median normalised,
times in MJD), downloaded into --cache. The epoch is refined by up to one duration on the
stacked pulse (TPS epochs can be off by a cadence or two); the shift is reported.
Output: --outdir/metrics.csv, one verdict line per candidate on stdout, and with --plot a
stacked-fold plot per candidate. Only numpy, scipy, astropy, matplotlib.
Usage: slb_shape.py candidates.csv --cache lc_cache --outdir slb --plot
"""
import argparse, csv, math, os, sys
import numpy as np
from scipy.optimize import least_squares
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
# vet_events lives next to this file in tools/analysis; also allow running from the repo root
for _p in (os.path.dirname(os.path.abspath(__file__)),
           os.path.join(os.getcwd(), 'tools', 'analysis')):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from vet_events import fetch, load, CAD  # noqa: E402
def _col(row, *names):
    for n in names:
        if n in row and row[n] not in (None, ''):
            return row[n]
    raise KeyError(f'none of {names} in CSV row {row}')
def event_times(t, P, ep):
    """All pulse times ep + k*P inside the data span."""
    lo, hi = np.nanmin(t), np.nanmax(t)
    k = np.arange(math.ceil((lo - ep) / P), math.floor((hi - ep) / P) + 1)
    return ep + k * P
def detrend_event(t, f, q, tc, dur):
    """Points within +-win of tc with a linear baseline (fit outside +-1.5 dur) subtracted.
    Returns dt, detrended flux, per-cadence sigma (MAD of baseline residuals), red-noise
    sigma of a dur-long mean (scatter of dur-long bin means, as in vet_events.metrics)."""
    win = max(2.0, 6 * dur)
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0) & (np.abs(t - tc) <= win)
    dt, x = t[ok] - tc, f[ok]
    base = np.abs(dt) >= 1.5 * dur
    if base.sum() < 20 or (np.abs(dt) <= dur / 2).sum() < 2:
        return dt, x - np.median(x) if x.size else x, np.nan, np.nan
    keep = base.copy()
    for _ in range(3):
        c = np.polyfit(dt[keep], x[keep], 1)
        rb = x[base] - np.polyval(c, dt[base])
        s0 = 1.4826 * np.median(np.abs(rb - np.median(rb)))
        if not np.isfinite(s0) or s0 == 0:
            break
        resid = x - np.polyval(c, dt)
        # asymmetric clip: a flare decay tail in the baseline is positive and must go;
        # eclipses are negative and clipped looser so the deep-dip check still sees them
        keep = base & (resid < 2 * s0) & (resid > -4 * s0)
        if keep.sum() < 20:
            keep = base
            break
    c = np.polyfit(dt[keep], x[keep], 1)
    r = x - np.polyval(c, dt)
    sig = 1.4826 * np.median(np.abs(r[base] - np.median(r[base])))
    nb = max(2, int(round(dur / CAD)))
    rb = r[base]
    k = rb.size // nb
    red = 1.4826 * np.median(np.abs(rb[:k * nb].reshape(k, nb).mean(1))) if k >= 5 else np.nan
    return dt, r, sig, red
def box_amp(dt, r, sig, red, lo, hi):
    """Mean detrended flux in [lo, hi] and its error (white + red noise, whichever larger)."""
    m = (dt >= lo) & (dt <= hi)
    if m.sum() < 1 or not np.isfinite(sig):
        return np.nan, np.nan, int(m.sum())
    err = sig / math.sqrt(m.sum())
    if np.isfinite(red):
        # red is the measured scatter of dur-long baseline bin means, so it already
        # contains the white-noise contribution sig/sqrt(nb) in quadrature; combining
        # white and red in quadrature would double-count the white part. max() keeps
        # red when it dominates and guards against a chance-underestimated red.
        err = max(err, red)
    return float(np.mean(r[m])), float(err), int(m.sum())
def trapezoid(dt, amp, cen, width, flat):
    """Symmetric trapezoid: total width `width`, flat top `flat` (0..1 of width)."""
    a = np.abs(dt - cen)
    half, fh = width / 2, flat * width / 2
    out = np.zeros_like(dt, dtype=float)
    out[a <= fh] = 1.0
    ramp = (a > fh) & (a < half)
    out[ramp] = (half - a[ramp]) / max(half - fh, 1e-9)
    return amp * out
def flare(dt, amp, cen, tau_rise, tau_decay):
    """Fast-rise exponential-decay template, peak amp at cen."""
    x = dt - cen
    return amp * np.exp(-np.where(x < 0, -x / max(tau_rise, 1e-4),
                                  x / max(tau_decay, 1e-4)))
def fit_shape(dt, r, sig, dur):
    """Fit trapezoid and flare templates to stacked points within +-3 dur. Returns dict."""
    m = np.abs(dt) <= 3 * dur
    x, y = dt[m], r[m]
    if x.size < 12 or not np.isfinite(sig) or sig <= 0:
        return dict(chi2_trap=np.nan, chi2_flare=np.nan, dchi2=np.nan,
                    trap_width_h=np.nan, flare_tau_decay_h=np.nan)
    amp0 = max(np.percentile(y, 95), sig)
    ft = least_squares(lambda p: (trapezoid(x, p[0], p[1], abs(p[2]), np.clip(p[3], 0, 0.95)) - y) / sig,
                       [amp0, 0.0, dur, 0.5],
                       bounds=([0, -dur, CAD, 0], [np.inf, dur, 6 * dur, 0.95]))
    ff = least_squares(lambda p: (flare(x, p[0], p[1], abs(p[2]), abs(p[3])) - y) / sig,
                       [amp0, -dur / 4, CAD, dur],
                       bounds=([0, -2 * dur, CAD / 4, CAD / 2], [np.inf, dur, 2 * dur, 12 * dur]))
    ct, cf = float(np.sum(ft.fun ** 2)), float(np.sum(ff.fun ** 2))
    return dict(chi2_trap=ct, chi2_flare=cf, dchi2=ct - cf,   # dchi2 > 0: flare fits better
                trap_amp=float(ft.x[0]), trap_cen_h=float(ft.x[1] * 24),
                trap_width_h=float(abs(ft.x[2]) * 24), trap_flat=float(np.clip(ft.x[3], 0, 0.95)),
                flare_amp=float(ff.x[0]), flare_tau_rise_h=float(abs(ff.x[2]) * 24),
                flare_tau_decay_h=float(abs(ff.x[3]) * 24), n_stack=int(x.size))
def _bad_input(P, ep, dur_h):
    """Reason string if P/ep/dur_h cannot be analysed, else None."""
    if not (np.isfinite(P) and np.isfinite(ep) and np.isfinite(dur_h)):
        return f'non-finite P/ep/dur (P={P}, ep={ep}, dur_h={dur_h})'
    if P <= 0:
        return f'P <= 0 (P={P})'
    if dur_h <= 0:
        return f'dur <= 0 (dur_h={dur_h})'
    return None
def analyse(t, f, q, P, ep, dur_h):
    bad = _bad_input(P, ep, dur_h)
    if bad:
        return dict(verdict='unclear', reason=f'invalid input: {bad}', nev=0)
    if t is None or np.size(t) == 0 or not np.isfinite(t).any():
        return dict(verdict='unclear', reason='no usable data', nev=0)
    dur = dur_h / 24
    tcs = event_times(t, P, ep)
    ev = [detrend_event(t, f, q, tc, dur) for tc in tcs]
    ev = [(tc, d, r, s, red) for tc, (d, r, s, red) in zip(tcs, ev)
          if np.isfinite(s) and (np.abs(d) <= dur / 2).sum() >= 2]
    if not ev:
        return dict(verdict='unclear', reason='no usable events', nev=0)
    sig = float(np.median([s for _, _, _, s, _ in ev]))
    # epoch refinement: common shift maximising the stacked box amplitude within +-dur
    best = (0.0, -np.inf)
    for sh in np.linspace(-dur, dur, 41):
        amps = [box_amp(d - sh, r, s, red, -dur / 2, dur / 2)[0] for _, d, r, s, red in ev]
        a = np.nanmean(amps)
        if np.isfinite(a) and a > best[1]:
            best = (float(sh), float(a))
    shift = best[0]
    ev = [(tc, d - shift, r, s, red) for tc, d, r, s, red in ev]
    # per-event amplitude, asymmetry, tail
    rows = []
    for tc, d, r, s, red in ev:
        amp, aerr, n = box_amp(d, r, s, red, -dur / 2, dur / 2)
        rise, rerr, _ = box_amp(d, r, s, red, -1.5 * dur, -0.5 * dur)
        dec, derr, _ = box_amp(d, r, s, red, 0.5 * dur, 1.5 * dur)
        tail, terr, _ = box_amp(d, r, s, red, dur, 2 * dur)
        asym = (dec - rise) / amp if amp > 0 else np.nan
        asym_err = math.hypot(rerr, derr) / amp if amp > 0 else np.nan
        rows.append(dict(tc=tc, amp=amp, amp_err=aerr, n=n, snr=amp / aerr if aerr > 0 else np.nan,
                         asym=asym, asym_err=asym_err,
                         tail_frac=tail / amp if amp > 0 else np.nan))
    amps = np.array([r['amp'] for r in rows]); aerrs = np.array([r['amp_err'] for r in rows])
    good = np.isfinite(amps) & np.isfinite(aerrs) & (aerrs > 0)
    amp = float(np.median(amps[good])) if good.any() else np.nan
    if good.sum() > 1:
        scat = 1.4826 * np.median(np.abs(amps[good] - amp)) / math.sqrt(good.sum())
        amp_err = float(max(scat, np.median(aerrs[good]) / math.sqrt(good.sum())))
    elif good.any():
        amp_err = float(aerrs[good][0])
    else:
        amp_err = np.nan
    chi2_cons = float(np.sum(((amps[good] - amp) / aerrs[good]) ** 2)) if good.sum() > 1 else np.nan
    dof_cons = int(good.sum() - 1)
    # stacked asymmetry / tail (all events' points pooled)
    DT = np.concatenate([d for _, d, _, _, _ in ev]); R = np.concatenate([r for _, _, r, _, _ in ev])
    # named red_stack, not red: the half-orbit loop below reuses `red` per window,
    # and amp_snr further down needs this stacked value, not the last dip window's
    red_stack = float(np.nanmedian([x[4] for x in ev])) / math.sqrt(len(ev))
    rise, rerr, _ = box_amp(DT, R, sig, red_stack, -1.5 * dur, -0.5 * dur)
    dec, derr, _ = box_amp(DT, R, sig, red_stack, 0.5 * dur, 1.5 * dur)
    tail, terr, _ = box_amp(DT, R, sig, red_stack, dur, 2 * dur)
    asym = (dec - rise) / amp if amp > 0 else np.nan
    asym_err = math.hypot(rerr, derr) / amp if amp > 0 else np.nan
    tail_frac = tail / amp if amp > 0 else np.nan
    tail_err = terr / amp if amp > 0 else np.nan
    shape = fit_shape(DT, R, sig, dur)
    # variability: 6 h bin means over the whole light curve, events and half-phase excluded,
    # per-quarter median already removed by load(); robust p95-p5 of bin means
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    ph = ((t[ok] - ep - shift) / P) % 1.0
    ph = np.minimum(ph, 1 - ph)                       # distance to pulse phase, in cycles
    keep = (ph * P > 3 * dur) & (np.abs(ph - 0.5) * P > 3 * dur)
    tt, ff = t[ok][keep], f[ok][keep]
    bins = np.floor(tt / 0.25).astype(int)
    ub, inv = np.unique(bins, return_inverse=True)
    means = np.array([np.median(ff[inv == i]) for i in range(ub.size)])
    cnt = np.bincount(inv)
    means, ub = means[cnt >= 6], ub[cnt >= 6]
    if means.size > 40:
        k = 9                                     # 9 bins x 6 h ~ 2.25 d: pulse-timescale variability,
        # slow rotation/trends removed
        pad = np.pad(means, k // 2, mode='edge')
        roll = np.array([np.median(pad[i:i + k]) for i in range(means.size)])
        hp = means - roll
        var_amp = float(np.percentile(hp, 95) - np.percentile(hp, 5))
    else:
        var_amp = np.nan
    var_ratio = var_amp / amp if amp > 0 else np.nan
    # half-orbit dip: stacked detrended windows at ep + (k+1/2) P, same duration window
    dips = []
    for tc in tcs:
        d, r, s, red = detrend_event(t, f, q, tc + P / 2, dur)
        if np.isfinite(s):
            dips.append(box_amp(d, r, s, red, -dur / 2, dur / 2)[:2])
    if dips:
        dv = np.array([x[0] for x in dips]); de = np.array([x[1] for x in dips])
        g = np.isfinite(dv) & np.isfinite(de) & (de > 0)
        dip = float(np.median(dv[g])) if g.any() else np.nan
        dip_err = float(np.median(de[g]) / math.sqrt(g.sum())) if g.any() else np.nan
    else:
        dip = dip_err = np.nan
    dip_sig = -dip / dip_err if np.isfinite(dip) and dip_err > 0 else np.nan
    # deepest dip anywhere in the stacked fold near the pulse (EB ringing sits next to an eclipse):
    # binned folded curve, 1-cadence-wide phase bins within +-2 d of the pulse
    deep = np.nan; deep_frac = np.nan
    near = (np.abs(DT) <= 2.0) & (np.abs(DT) > dur)
    if near.sum() > 50:
        edges = np.arange(-2.0, 2.0, 3 * CAD)
        ib = np.digitize(DT[near], edges)
        bm = [np.median(R[near][ib == i]) for i in range(1, len(edges))
              if (ib == i).sum() >= 3]
        if bm:
            deep = float(np.min(bm))
            deep_frac = float(np.mean(np.array(bm) < -0.003))
    pk = np.abs(DT) <= dur
    peak = np.nan
    if pk.sum() > 10:
        edges = np.arange(-dur, dur, 3 * CAD)
        ib = np.digitize(DT[pk], edges)
        bm = [np.median(R[pk][ib == i]) for i in range(1, len(edges)) if (ib == i).sum() >= 2]
        peak = float(np.max(bm)) if bm else np.nan
    # var_amp is a p95-p5 range; /3.29 (= 2*1.645) is the Gaussian sigma conversion
    # (/4 underestimated sigma by ~18%). If var_amp is NaN (too few variability bins)
    # do not silently drop the term: fall back to the median per-event error, so the
    # gate error still inflates by ~sqrt(2), and flag it in the metrics.
    var_fallback = not np.isfinite(var_amp)
    if var_fallback:
        var_sig = float(np.median(aerrs[good])) if good.any() else 0.0
    else:
        var_sig = var_amp / 3.29
    for r in rows:
        r['snr_gate'] = (r['amp'] / math.hypot(r['amp_err'], var_sig)
                         if np.isfinite(r['amp_err']) and r['amp_err'] > 0 else np.nan)
    nev_sig = int(np.sum(np.array([r['snr_gate'] for r in rows], dtype=float) >= 3))
    # many-event stack: inverse-variance weighted mean of the per-event amplitudes with
    # gate errors (white+red noise, var_amp/3.29 added in quadrature, as for snr_gate).
    # Computed for every candidate so the numbers are always reported; verdict() only
    # uses it as a second path to slb-like when nev >= 6 and the majority rule fails.
    many_stack = dict(nev_stack=int(good.sum()), stack_amp_ppm=np.nan, stack_err_ppm=np.nan, stack_snr=np.nan,
                 stack_chi2=np.nan, stack_dof=0, stack_chi2_p=np.nan,
                 n_positive=0, frac_positive=np.nan, sign_binom_p=np.nan,
                 stack_snr_excl_best=np.nan, many_event_pass=False)
    if good.sum() == 1:
        many_stack.update(stack_amp_ppm=float(amps[good][0] * 1e6),
                     stack_err_ppm=float(math.hypot(aerrs[good][0], var_sig) * 1e6),
                     n_positive=int(amps[good][0] > 0),
                     frac_positive=float(amps[good][0] > 0))
        many_stack['stack_snr'] = many_stack['stack_amp_ppm'] / many_stack['stack_err_ppm']
    if good.sum() >= 2:
        a_g = amps[good]
        e_g = np.hypot(aerrs[good], var_sig)
        w = 1.0 / e_g ** 2
        mu = float(np.sum(w * a_g) / np.sum(w))
        mu_err = float(1.0 / math.sqrt(np.sum(w)))
        chi2_stack = float(np.sum(((a_g - mu) / e_g) ** 2))
        dof_stack = int(good.sum() - 1)
        n_pos = int(np.sum(a_g > 0))
        # leave-best-out: drop the event with the highest gate SNR and restack
        keep = np.ones(a_g.size, dtype=bool)
        keep[int(np.argmax(a_g / e_g))] = False
        w_loo = 1.0 / e_g[keep] ** 2
        mu_loo = float(np.sum(w_loo * a_g[keep]) / np.sum(w_loo))
        snr_loo = mu_loo * math.sqrt(np.sum(w_loo))
        many_stack = dict(nev_stack=int(good.sum()), stack_amp_ppm=mu * 1e6, stack_err_ppm=mu_err * 1e6,
                     stack_snr=mu / mu_err, stack_chi2=chi2_stack, stack_dof=dof_stack,
                     stack_chi2_p=float(stats.chi2.sf(chi2_stack, dof_stack)),
                     n_positive=n_pos, frac_positive=n_pos / a_g.size,
                     sign_binom_p=float(stats.binomtest(
                         n_pos, a_g.size, 0.5, alternative='greater').pvalue),
                     stack_snr_excl_best=float(snr_loo),
                     many_event_pass=bool(good.sum() >= 6 and mu / mu_err >= 5
                                          and stats.chi2.sf(chi2_stack, dof_stack) > 0.01
                                          and n_pos / a_g.size >= 2 / 3
                                          and snr_loo >= 3))
    out = dict(peak_ppm=peak * 1e6, nev=len(ev), nev_sig=nev_sig, **many_stack,
               event_snr=';'.join(f"{r['snr']:.1f}" for r in rows),
               event_snr_gate=';'.join(f"{r['snr_gate']:.1f}" for r in rows), shift_h=round(shift * 24, 2), amp_ppm=amp * 1e6,
               amp_err_ppm=amp_err * 1e6,
               # one conservative noise error for the detection gate: the largest of
               # median per-event error/sqrt(nev), stacked red, stacked white. Not
               # amp_err, whose scatter term would make inconsistent flares fail the
               # gate as 'unclear' instead of reaching the flare/consistency checks.
               amp_snr=float(amp / max(
                   float(np.median(aerrs[good]) / math.sqrt(good.sum())) if good.any() else 0.0,
                   red_stack if np.isfinite(red_stack) else 0.0,
                   sig / math.sqrt(max((np.abs(DT) <= dur / 2).sum(), 1))))
               if good.any() else np.nan,
               var_amp_ppm=var_amp * 1e6, var_sig_ppm=var_sig * 1e6,
               var_fallback=bool(var_fallback),
               asym=asym, asym_err=asym_err, tail_frac=tail_frac, tail_err=tail_err,
               chi2_cons=chi2_cons, dof_cons=dof_cons, var_ratio=var_ratio,
               dip_ppm=dip * 1e6, dip_sig=dip_sig, deep_ppm=deep * 1e6, deep_frac=deep_frac,
               per_event=rows, stack=(DT, R, sig), **shape)
    out['verdict'], out['reason'] = verdict(out)
    return out
def verdict(m):
    amp = m['amp_ppm']; peak = m.get('peak_ppm', np.nan)
    # eclipse half an orbit away, or a narrow deep dip next to the pulse: EB, not a white
    # dwarf. A dip only comparable to the pulse is the WD occultation (KOI-3278), not an EB.
    if np.isfinite(m['dip_sig']) and m['dip_sig'] > 5 and -m['dip_ppm'] > max(2 * amp, 3000):
        return 'eb', f"half-orbit dip {-m['dip_ppm']:.0f} ppm at {m['dip_sig']:.1f} sigma"
    if (np.isfinite(m['deep_ppm']) and m['deep_ppm'] < -max(5 * amp, 3000)
            and np.isfinite(m.get('deep_frac', np.nan)) and m['deep_frac'] < 0.15
            and (not np.isfinite(peak) or peak < 10000)):
        return 'eb', f"deep dip {m['deep_ppm']:.0f} ppm within 2 d of pulse (ringing?)"
    # amplitude gate: SLB pulses are 0.05-0.2%; a much larger brightening is flare/variable
    inconsistent = (np.isfinite(m['chi2_cons']) and m['dof_cons'] > 0
                    and m['chi2_cons'] / m['dof_cons'] > 10)
    if np.isfinite(peak) and peak > 3000:
        if np.isfinite(m['var_ratio']) and m['var_ratio'] > 3 and not (
                np.isfinite(m['dchi2']) and m['dchi2'] > 25):
            return 'variable', f"peak {peak:.0f} ppm, variability {m['var_ratio']:.1f}x pulse amplitude"
        if (np.isfinite(m['dchi2']) and m['dchi2'] > 10) or m['asym'] > 0.1 or inconsistent:
            return 'flare', (f"peak {peak:.0f} ppm >> SLB range, dchi2 {m['dchi2']:.0f}, "
                             f"asym {m['asym']:.2f}, consistency chi2 {m['chi2_cons']:.0f}/{m['dof_cons']}")
        return 'variable', f"peak {peak:.0f} ppm >> SLB range (0.05-0.2%), var {m['var_ratio']:.1f}x"
    if np.isfinite(m['var_ratio']) and m['var_ratio'] > 3:
        return 'variable', f"out-of-event variability {m['var_ratio']:.1f}x pulse amplitude"
    if not np.isfinite(amp) or amp <= 0 or m['amp_snr'] < 3:
        return 'unclear', f"pulse not significant (amp {amp:.0f} ppm, SNR {m['amp_snr']:.1f})"
    flare_shape = np.isfinite(m['dchi2']) and m['dchi2'] > 25
    asym_sig = m['asym'] / m['asym_err'] if m['asym_err'] > 0 else np.nan
    if flare_shape and (m['asym'] > 0.1 or m['tail_frac'] > 0.05 or inconsistent):
        return 'flare', (f"flare template better by dchi2={m['dchi2']:.0f}, "
                         f"asym {m['asym']:.2f}+-{m['asym_err']:.2f}, tail {m['tail_frac']:.2f}")
    many = bool(m.get('many_event_pass'))
    many_str = (f"many-event stack {m.get('stack_amp_ppm', np.nan):.0f}"
                f"+-{m.get('stack_err_ppm', np.nan):.0f} ppm, SNR {m.get('stack_snr', np.nan):.1f}, "
                f"consistency chi2 {m.get('stack_chi2', np.nan):.0f}/{m.get('stack_dof', 0)} "
                f"(p={m.get('stack_chi2_p', np.nan):.3g}), "
                f"{m.get('n_positive', 0)}/{m.get('nev_stack', m.get('nev', 0))} events positive, "
                f"stack SNR excl. best event {m.get('stack_snr_excl_best', np.nan):.1f}")
    if (m.get('nev_sig', 0) < 2 or 2 * m.get('nev_sig', 0) <= m.get('nev', 0)) and not many:
        extra = f"; many-event path failed ({many_str})" if m.get('nev', 0) >= 6 else ''
        return 'unclear', (f"pulse not repeating: {m.get('nev_sig', 0)} of {m.get('nev', 0)} events "
                           f"above 3 sigma (gate SNR {m.get('event_snr_gate', '?')}); "
                           f"need >= 2 and a majority{extra}")
    if (abs(m['asym']) < 0.35 and (abs(asym_sig) < 4 or m['dchi2'] < -50)
            and m["tail_frac"] < 0.5
            and (not np.isfinite(m['dchi2']) or m['dchi2'] < 25)
            and (not np.isfinite(m['var_ratio']) or m['var_ratio'] < 3)):
        via = f"{many_str}; " if many and 2 * m.get('nev_sig', 0) <= m.get('nev', 0) else ''
        vnote = '; var_amp fallback (too few variability bins)' if m.get('var_fallback') else ''
        return 'slb-like', (f"{via}symmetric (asym {m['asym']:.2f}+-{m['asym_err']:.2f}), "
                            f"tail {m['tail_frac']:.2f}, dchi2 {m['dchi2']:.0f}, "
                            f"var {m['var_ratio']:.1f}x, no half-orbit eclipse{vnote}")
    return 'unclear', (f"asym {m['asym']:.2f}+-{m['asym_err']:.2f}, tail {m['tail_frac']:.2f}, "
                       f"dchi2 {m['dchi2']:.0f}, var {m['var_ratio']:.1f}x, dip {m['dip_sig']:.1f} sigma")
def plot_stack(path, kic, m, dur_h):
    DT, R, sig = m['stack']
    dur = dur_h / 24
    fig, ax = plt.subplots(figsize=(7, 4))
    s = np.abs(DT) <= 3 * dur
    ax.plot(DT[s] * 24, R[s] * 1e6, '.', ms=3, color='0.6', label='stacked events')
    x = np.linspace(-3 * dur, 3 * dur, 400)
    if np.isfinite(m.get('trap_amp', np.nan)):
        ax.plot(x * 24, trapezoid(x, m['trap_amp'], m['trap_cen_h'] / 24,
                                  m['trap_width_h'] / 24, m['trap_flat']) * 1e6,
                label=f"trapezoid chi2={m['chi2_trap']:.0f}")
        ax.plot(x * 24, flare(x, m['flare_amp'], m['trap_cen_h'] / 24 - dur / 4,
                              m['flare_tau_rise_h'] / 24, m['flare_tau_decay_h'] / 24) * 1e6,
                label=f"flare chi2={m['chi2_flare']:.0f}")
    ax.axhline(0, color='k', lw=0.5)
    ax.set_xlabel('hours from pulse centre'); ax.set_ylabel('detrended flux (ppm)')
    ax.set_title(f"KIC {kic}: {m['verdict']} — {m['reason']}", fontsize=9)
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(path, dpi=100); plt.close(fig)
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--outdir', default='slb'); ap.add_argument('--plot', action='store_true')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.csv)))
    out = []
    for r in rows:
        try:
            kic = int(_col(r, 'kic', 'KIC'))
            P = float(_col(r, 'P', 'P_d', 'period', 'period_d'))
            ep = float(_col(r, 'ep', 'ep_mjd', 'epoch', 'epoch_mjd', 't0_mjd'))
            dur_h = float(_col(r, 'dur', 'dur_h', 'duration_h'))
            bad = _bad_input(P, ep, dur_h)
            if bad:
                raise ValueError(bad)
        except Exception as e:
            kic_raw = r.get('kic') or r.get('KIC') or '?'
            print(f'KIC {kic_raw}: unclear — invalid input: {e}')
            out.append(dict(kic=kic_raw, verdict='unclear',
                            reason=f'invalid input: {e}'))
            continue
        try:
            t, pdc, sap, q, qt = load(fetch(kic, a.cache))
        except Exception as e:
            print(f'{kic}: download/read failed: {e}', file=sys.stderr)
            out.append(dict(kic=kic, verdict='unclear', reason=f'download failed: {e}'))
            continue
        m = analyse(t, pdc, q, P, ep, dur_h)
        if a.plot and 'stack' in m:
            plot_stack(os.path.join(a.outdir, f'{kic}.png'), kic, m, dur_h)
        print(f"KIC {kic}: {m['verdict']} — {m['reason']} "
              f"(nev {m.get('nev')}, nev_sig {m.get('nev_sig')}, gate SNR {m.get('event_snr_gate', '?')}, "
              f"amp {m.get('amp_ppm', float('nan')):.0f} ppm, "
              f"stack {m.get('stack_amp_ppm', float('nan')):.0f}+-{m.get('stack_err_ppm', float('nan')):.0f} ppm "
              f"SNR {m.get('stack_snr', float('nan')):.1f}, chi2 p {m.get('stack_chi2_p', float('nan')):.3g}, "
              f"{m.get('n_positive')}/{m.get('nev')} positive)")
        keep = {k: v for k, v in m.items() if k not in ('per_event', 'stack')}
        out.append(dict(kic=kic, P=P, ep=ep, dur_h=dur_h, **keep))
    keys = sorted({k for r in out for k in r})
    with open(os.path.join(a.outdir, 'metrics.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(out)
    return 0
if __name__ == '__main__':
    sys.exit(main())
