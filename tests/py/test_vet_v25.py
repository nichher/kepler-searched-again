#!/usr/bin/env python3
"""vet_periodic v2.5 (synthetic, no network), vetter queue V05:
1. TTV-aware depth test: a planet whose transits move on a smooth TTV curve fails the linear-ephemeris depth test but
   passes with each transit at its own smoothed time ('inconsistent-depths-ttv' warning); the same timing jitter drawn
   independently per transit (no TTV curve) and an eclipsing binary with varying depths still fail;
2. occultation allowance: an ultra-short-period planet's own occultation at phase 0.5 (Kepler-10 b-like) only warns
   ('secondary-occultation'); a secondary off phase 0.5, or deeper than a planet's occultation, still fails;
3. rows without the v2.5 columns (older versions) keep the v2.4 verdicts."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_vet_periodic import run  # noqa: E402
import vet_periodic as vp  # noqa: E402

EP = 55000.3


def lc_with(seed, P, dur_h, depth, noise=150e-6, shift=None, depths=None, sec=None, quarters=4):
    """4 quarters of 88 d; transit n centred at EP + n P + shift(n) days; depths(n) optional; sec = (phase, depth)"""
    rng = np.random.default_rng(seed)
    t = np.concatenate([55000 + 93 * q + np.arange(0, 88, vp.CAD) for q in range(quarters)])
    qt = np.concatenate([np.full(np.arange(0, 88, vp.CAD).size, q) for q in range(quarters)])
    n = np.round((t - EP) / P).astype(int)
    s = np.array([shift(k) for k in n]) if shift else 0.0
    ph = t - (EP + n * P + s)
    d = np.array([depths(k) for k in n]) if depths else depth
    pdc = 1 + noise * rng.standard_normal(t.size)
    pdc -= np.where(np.abs(ph) < 0.5 * dur_h / 24, d, 0.0)
    if sec:
        p0, sd = sec
        php = ((t - EP) / P - p0 + 0.5) % 1 - 0.5
        pdc[np.abs(php) < 0.5 * dur_h / 24 / P] -= sd
    sap = pdc + 20e-6 * rng.standard_normal(t.size)
    cx = 500 + 1e-3 * rng.standard_normal(t.size); cy = 300 + 1e-3 * rng.standard_normal(t.size)
    return dict(t=t, pdc=pdc, sap=sap, q=np.zeros(t.size, int), qt=qt, cx=cx, cy=cy)


P, DUR = 7.8, 3.0
AMP = 1.35 / 24         # 81 min TTV amplitude (Kepler-247-like), inside the +-half-duration search


def ttv(k):
    return AMP * math.sin(2 * math.pi * k / 11.0)


def test_v25_ttv_planet_warns_not_fails():
    o = run(lc_with(1, P, DUR, 3000e-6, shift=ttv), P=P, ep=EP, dur_h=DUR)
    assert not o['chi2_p_clip'] > 1e-3, o                  # the linear fold smears the depths
    assert o['chi2_p_ttv'] > 1e-3 and o['ttv_coh_p'] < 1e-3, o
    assert 30 < o["ttv_rms_min"] < 90, o
    assert 'inconsistent-depths' not in o['fails'].split(), o
    assert 'inconsistent-depths-ttv' in o['warn'], o


def test_v25_uncorrelated_jitter_still_fails():
    rng = np.random.default_rng(7); jit = {k: rng.uniform(-AMP * 1.4, AMP * 1.4) for k in range(-5, 60)}
    o = run(lc_with(2, P, DUR, 3000e-6, shift=lambda k: jit[k]), P=P, ep=EP, dur_h=DUR)
    assert not o['chi2_p_clip'] > 1e-3, o
    assert not o['ttv_coh_p'] < 1e-3, o
    assert 'inconsistent-depths' in o['fails'].split(), o


def test_v25_varying_depths_without_ttv_still_fail():
    rng = np.random.default_rng(3); dd = {k: rng.uniform(500e-6, 2500e-6) for k in range(-5, 60)}
    o = run(lc_with(4, P, DUR, None, depths=lambda k: dd[k]), P=P, ep=EP, dur_h=DUR)
    assert 'inconsistent-depths' in o['fails'].split(), o


def test_v25_ordinary_planet_unchanged():
    o = run(lc_with(5, P, DUR, 400e-6), P=P, ep=EP, dur_h=DUR)
    assert o['pass'] == 1 and np.isnan(o['chi2_p_ttv']), o


PK, DK = 0.8375, 1.8      # Kepler-10 b: P, duration (h); R*/a ~ pi T / P = 0.28


def test_v25_occultation_allowance_value():
    o = run(lc_with(6, PK, DK, 150e-6, noise=40e-6), P=PK, ep=EP, dur_h=DK)
    ra = math.pi * DK / 24 / PK
    assert ra ** 2 < o['occ_max_frac'] <= 0.1, o            # reflected (R*/a)^2 = 0.079 plus a thermal term


def test_v25_kepler10b_like_occultation_warns():
    o = run(lc_with(6, PK, DK, 150e-6, noise=40e-6, sec=(0.5, 9e-6)), P=PK, ep=EP, dur_h=DK)
    assert o['sec_sig'] >= 5 and o['sec_depth_ppm'] > 0.03 * o['depth_ppm'], o   # the v2.4 rule fails it
    assert 'secondary' not in o['fails'].split(), o
    assert 'secondary-occultation' in o['warn'], o
    assert o['pass'] == 1, o


def test_v25_eb_secondary_still_fails():
    o = run(lc_with(6, PK, DK, 150e-6, noise=40e-6, sec=(0.5, 60e-6)), P=PK, ep=EP, dur_h=DK)
    assert 'secondary' in o['fails'].split(), o


def test_v25_off_phase_secondary_still_fails():
    o = run(lc_with(6, PK, DK, 150e-6, noise=40e-6, sec=(0.3, 12e-6)), P=PK, ep=EP, dur_h=DK)
    assert abs(o['sec_phase'] - 0.3) < 0.05, o
    assert 'secondary' in o['fails'].split(), o


BASE = dict(snr=12.0, snr_clip=12.0, n_tr=100, odd_even_sig=0.5, sec_sig=0.5, sec_depth_ppm=0.0, depth_ppm=100.0,
            chi2_p_clip=0.5, max_frac=0.1, sap_ratio=1.0, cen_sig=0.0, cen_offset_pix=0.0, wing_frac=0.0,
            wing_sig=0.0, period_d=0.84, duration_h=1.8, null_chi2red=1.0, half_z=1.0, season_p=0.5,
            season_minfrac=0.9, ph05_frac=0.0, ph05_snr=0.0, ph05_n=10, ph05_share=0.1)


def verdict(cuts=None, **kw):
    o = dict(BASE, **kw); vp.verdict(o, 3, cuts=cuts); return o       # v2.6: cuts reach verdict() (they went into the row)


def test_v25_verdict_rules():
    sec = dict(sec_sig=6.0, sec_depth_ppm=6.0, sec_phase=0.5)
    assert 'secondary' in verdict(**sec)['fails'].split()                     # legacy row: no occ_max_frac
    o = verdict(occ_max_frac=0.09, **sec)
    assert 'secondary' not in o['fails'].split() and 'secondary-occultation' in o['warn']
    assert 'secondary' in verdict(occ_max_frac=0.09, **dict(sec, sec_phase=0.3))['fails'].split()
    assert 'secondary' in verdict(occ_max_frac=0.02, **sec)['fails'].split()  # long period: 3 % rule
    assert 'secondary' in verdict(occ_max_frac=0.09, **dict(sec, sec_sig=40.0, sec_depth_ppm=30.0))['fails'].split()
    assert 'secondary' in verdict(occ_max_frac=0.1, **dict(sec, sec_sig=5.5, sec_depth_ppm=20.0))['fails'].split()  # 20 % EB
    assert 'secondary' in verdict(occ_max_frac=0.09, **dict(sec, sec_phase=0.5 + 0.8 * 1.8 / 24 / 0.84))['fails'].split()
    o = verdict(occ_max_frac=0.09, cuts={'legacy': 1}, **sec)
    assert 'secondary' not in o['fails'].split()
    o = dict(BASE, occ_max_frac=0.09, **sec); vp.verdict(o, 3, cuts={'kbonus': 1})
    assert 'kb-secondary' not in o['fails'].split() and 'secondary-occultation' in o['warn'], o
    assert 'inconsistent-depths' in verdict(chi2_p_clip=1e-5)['fails'].split()   # legacy row
    o = verdict(chi2_p_clip=1e-5, chi2_p_ttv=0.2, ttv_coh_p=1e-6)
    assert 'inconsistent-depths' not in o['fails'].split() and 'inconsistent-depths-ttv' in o['warn']
    assert 'inconsistent-depths' in verdict(chi2_p_clip=1e-5, chi2_p_ttv=0.2, ttv_coh_p=0.3)['fails'].split()
    assert 'inconsistent-depths' in verdict(chi2_p_clip=1e-5, chi2_p_ttv=1e-5, ttv_coh_p=1e-6)['fails'].split()


def test_v25_occ_no_overflow_long_period():
    o = run(lc_with(8, 600.0, 0.5, 2000e-6, quarters=4), P=600.0, ep=55010.0, dur_h=0.5)
    assert 0 <= o.get('occ_max_frac', 0) < 1e-3 or o['fails'] == 'no-data', o


def test_v25_quarter_depth_change_still_fails():
    """depths that change by quarter (a blend whose dilution changes with the aperture), no TTV: still a fail"""
    lc = lc_with(9, P, DUR, 0.0)
    ph = (lc['t'] - EP + 0.5 * P) % P - 0.5 * P
    for q, d in enumerate((500e-6, 2500e-6, 800e-6, 2200e-6)):
        lc['pdc'][(lc['qt'] == q) & (np.abs(ph) < 0.5 * DUR / 24)] -= d
    o = run(lc, P=P, ep=EP, dur_h=DUR)
    assert 'inconsistent-depths' in o['fails'].split(), o


def test_v25_secondary_local_rule():
    """Kepler-1541 b (Gaia DR4 refutes it): raw 7.2 sigma, 38 %-deep secondary at phase 0.632, red-noise scale 13.8"""
    k = dict(sec_sig=7.2, null_chi2red=13.8, sec_depth_ppm=55.0, depth_ppm=145.0, sec_phase=0.632, period_d=8.407,
             duration_h=1.87, occ_max_frac=0.0005)
    assert 'secondary' in verdict(cuts={'sec_mode': 'raw'}, **k)['fails'].split()   # v2.5 default: raw 7.2 sigma (vq6)
    # v2.6 default 'gated': a row with scan 2.42 < cut 4.49 but a secondary that replicates in both halves still fails
    assert 'secondary' in verdict(**dict(k, sec_sig_scan=2.42, sec_scan_cut=4.49, sec_half_min=6.0))['fails'].split()
    # the secondary-local rule backs up the v2.4 'scaled' convention (7.2 / sqrt(13.8) = 1.9), kept as a switch
    vs = lambda **kw: (lambda o: (vp.verdict(o, 3, cuts={'sec_mode': 'scaled'}), o)[1])(dict(BASE, **kw))
    assert 'secondary' not in vs(**k)['fails'].split()
    k = dict(k, sec_scan_cut=4.5, sec_half_min=3.5)
    assert 'secondary-local' in vs(sec_sig_scan=5.0, **k)['fails'].split()
    assert vs(sec_sig_scan=4.2, **k)['pass'] == 1                       # below the trials-scaled cut
    assert vs(sec_sig_scan=5.0, **dict(k, sec_half_min=0.5))['pass'] == 1   # not in both mission halves
    assert vs(sec_sig_scan=5.0, **dict(k, sec_depth_ppm=20.0))['pass'] == 1   # 14 %: below the depth ratio
    assert vs(sec_sig_scan=5.0, **dict(k, sec_sig=2.5))['pass'] == 1    # raw sigma < 3
    assert vs(**{x: v for x, v in k.items() if x not in ('sec_scan_cut', 'sec_half_min')})['pass'] == 1   # older rows


def _red(lc, seed, amp, tau=1 / 24):
    rng = np.random.default_rng(seed); a = math.exp(-vp.CAD / tau)
    g = rng.standard_normal(lc['t'].size) * amp * math.sqrt(1 - a * a); x = np.zeros(lc['t'].size)
    for i in range(1, x.size):
        x[i] = a * x[i - 1] + g[i]
    lc['pdc'] = lc['pdc'] + x; lc['sap'] = lc['sap'] + x
    return lc


def test_v25_eccentric_secondary_in_red_noise():
    o = run(_red(lc_with(12, 8.4, 1.87, 400e-6, noise=100e-6, sec=(0.632, 150e-6)), 2, 150e-6), P=8.4, ep=EP, dur_h=1.87)
    assert abs(o['sec_phase'] - 0.632) < 0.01 and o['sec_sig_scan'] >= 4, o
    assert 'secondary' in o['fails'].split(), o                   # v2.5 default: the raw secondary rule catches it
    o2 = {x: v for x, v in o.items() if x not in ('pass', 'fails', 'warn')}; vp.verdict(o2, 3, cuts={'sec_mode': 'scaled'})
    assert 'secondary-local' in o2['fails'].split(), o2             # and so does secondary-local under the v2.4 convention


def test_v25_no_secondary_local_false_alarms_in_red_noise():
    """planets without any secondary on red-noise stars: the scan maximum is noise, never secondary-local"""
    for sd in range(8):
        o = run(_red(lc_with(60 + sd, 8.4, 1.87, 300e-6, noise=100e-6), 70 + sd, 300e-6), P=8.4, ep=EP, dur_h=1.87)
        assert 'secondary-local' not in o['fails'].split(), (sd, o)


def test_v25_scan_one_window_no_crash():
    o = run(lc_with(13, 0.6, 5.5, 2000e-6), P=0.6, ep=EP, dur_h=5.5)      # dur / P ~ 0.38: at most a window or two
    assert not str(o['fails']).startswith('error'), o


def test_v25_sec_modes():
    k = dict(sec_sig=7.2, null_chi2red=13.8, sec_depth_ppm=55.0, depth_ppm=145.0, sec_phase=0.632, period_d=8.4,
             duration_h=1.87, occ_max_frac=0.0005)
    run_ = lambda m, **x: (lambda o: (vp.verdict(o, 3, cuts={'sec_mode': m}), o)[1])(dict(BASE, **dict(k, **x)))
    assert 'secondary' not in run_('scaled')['fails'].split()
    assert 'secondary' not in (lambda o: (vp.verdict(o, 3), o)[1])(dict(BASE, **k))['fails'].split()   # v2.6 gated, unconfirmed
    assert 'secondary' in run_('gated', sec_half_min=6.0)['fails'].split()                       # replicates in both halves
    assert 'secondary' in run_('raw')['fails'].split()
    assert 'secondary' in run_('tier', sec_sig=3.5)['fails'].split() and 'secondary' not in run_('raw', sec_sig=3.5)['fails'].split()
    assert 'secondary' not in run_('tier', sec_sig=3.5, sec_depth_ppm=12.0)['fails'].split()   # 8 % < 10 %


def test_v25_mai2_variant_switches():
    """MAI-2 review variants are switches (cuts); defaults: odd/even emp and secondary raw (vq6), the rest as v2.4"""
    v = lambda cuts=None, **kw: (lambda o: (vp.verdict(o, 3, cuts=cuts), o)[1])(dict(BASE, **kw))
    k = dict(odd_even_sig=2.0, odd_even_sig_emp=4.0)
    assert 'odd-even' in v(**k)['fails'].split() and v({'oe_mode': 'scaled'}, **k)['pass'] == 1
    assert v(odd_even_sig=4.0)['fails'].split() == ['odd-even']        # rows without odd_even_sig_emp: the v2.4 value
    k = dict(snr=8.0, snr_clip=8.0, null_chi2red=16.0)
    assert v(**k)['pass'] == 1 and 'snr-calibrated' in v({'snr_mode': 'cal'}, **k)['fails'].split()
    k = dict(ph05_frac=0.6, ph05_snr=5.0, ph05_n=10, ph05_share=0.1, null_chi2red=9.0)
    assert 'half-period' in v(**k)['fails'].split() and v({'ph05_mode': 'scaled'}, **k)['pass'] == 1
    k = dict(cen_sig_det=4.0, cen_sig_det_cal=2.0, cen_offset_pix_det=5.0, cen_mirrored=0)
    assert 'centroid-offset' in v(**k)['fails'] and 'centroid-offset' not in v({'cen_mode': 'cal'}, **k)['fails']
    k = dict(sec_sig=8.0, sec_depth_ppm=2.0, sec_phase=0.3)
    assert v(**k)['pass'] == 1 and 'secondary' in v({'sec_frac': 0.01}, **k)['fails'].split()
    assert 'no-null-calibration' in v(null_chi2red=float('nan'))['warn']
    assert 'v-shape' in v(shape=0.2)['warn'] and 'v-shape' not in v(shape=0.8)['warn']


def test_v25_noise_windows_stay_inside_runs():
    """a step between two runs (a quarter edge) must not enter an n-cadence mean (MAI-2 review 6)"""
    rng = np.random.default_rng(0); n = 4000
    res = 100e-6 * rng.standard_normal(n); res[1003::10] += 0.0      # white noise
    seg = np.ones(n, int); seg[1003:] = 2; seg[2507:] = 3            # runs whose lengths are not multiples of 6
    step = res.copy(); step[1003:2507] += 5e-3                       # run 2 offset by 50 sigma
    oot = np.ones(n, bool)
    a = vp.noise_per_window(res, oot, 6, seg); b = vp.noise_per_window(step, oot, 6, seg)
    assert 0.8 < a / (100e-6 / math.sqrt(6)) < 1.25, a
    # the offset run's windows are all inside it: the robust scatter of the means barely moves (no straddling window)
    assert b < 3 * a, (a, b)
    nan = res.copy(); nan[500:520] = np.nan
    assert np.isfinite(vp.noise_per_window(nan, oot, 6, seg))
