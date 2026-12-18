#!/usr/bin/env python3
"""vet_periodic v2.6 (synthetic, no network): MAI-2 review of v2.5.
1. secondary 'gated' (default): the raw sec_sig fails a planet only when the secondary is confirmed by its own phase scan
   or by both mission halves; phase-coherent red noise that reaches raw 5 sigma no longer fails ('secondary');
   Kepler-1541 b (vq6 row) still fails;
2. odd/even: the per-class contrast is a Welch t judged by its p-value (2 + 2 events: ~2 dof, |t| >= 3 is ~10 %, not
   0.27 %); a NaN per-class value falls back to odd_even_sig instead of switching the veto off;
3. --kbonus kb-secondary uses the --sec-mode significance."""
import math, os, sys
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_vet_periodic import run  # noqa: E402
from test_vet_v25 import lc_with, EP  # noqa: E402
import vet_periodic as vp  # noqa: E402

BASE = dict(snr=12.0, snr_clip=12.0, n_tr=100, odd_even_sig=0.5, sec_sig=0.5, sec_depth_ppm=0.0, depth_ppm=100.0,
            chi2_p_clip=0.5, max_frac=0.1, sap_ratio=1.0, cen_sig=0.0, cen_offset_pix=0.0, wing_frac=0.0,
            wing_sig=0.0, period_d=8.4, duration_h=1.87, null_chi2red=1.0, half_z=1.0, season_p=0.5,
            season_minfrac=0.9, ph05_frac=0.0, ph05_snr=0.0, ph05_n=10, ph05_share=0.1)


def verdict(cuts=None, **kw):
    o = dict(BASE, **kw); vp.verdict(o, 3, cuts=cuts); return o


def fails(cuts=None, **kw):
    return verdict(cuts, **kw)['fails'].split()


# --- 1. secondary ---------------------------------------------------------------------------------------------------
# MAI-2 example: a 5 %-deep secondary at raw 5.1 sigma on a red-noise star (scale 25) that its own scan does not single
# out (sec_sig_scan 1) and that does not replicate in the two mission halves (0.2 sigma): phase-coherent variability
VAR = dict(depth_ppm=1000.0, sec_depth_ppm=50.0, sec_sig=5.1, null_chi2red=25.0, sec_sig_scan=1.0, sec_scan_cut=4.5,
           sec_half_min=0.2, sec_phase=0.37, occ_max_frac=0.0005)
# Kepler-1541 b (KIC 10714072, Gaia DR4 SB1), its vq6 row: raw 7.16, scan 2.42 < cut 4.49, 3.24 sigma in each half
K1541 = dict(depth_ppm=144.3, sec_depth_ppm=55.0, sec_sig=7.16, null_chi2red=13.529, sec_sig_scan=2.42, sec_scan_cut=4.49,
             sec_half_min=3.24, sec_phase=0.632, period_d=8.40693, duration_h=1.866, occ_max_frac=0.0008)


def test_v26_variability_secondary_no_longer_fails():
    assert 'secondary' in fails({'sec_mode': 'raw'}, **VAR)            # v2.5 default failed it
    o = verdict(**VAR)
    assert 'secondary' not in o['fails'].split() and 'secondary-local' not in o['fails'].split(), o
    assert o['pass'] == 1, o


def test_v26_confirmed_secondary_still_fails():
    assert 'secondary' in fails(**dict(VAR, sec_sig_scan=5.0))         # stands out of its own phase scan
    assert 'secondary' in fails(**dict(VAR, sec_half_min=3.0))         # replicates in both mission halves
    assert 'secondary' not in fails(**dict(VAR, sec_half_min=2.9))
    assert 'secondary' not in fails(**dict(VAR, sec_sig_scan=4.4))     # below the trials-scaled cut


def test_v26_kepler1541b_still_fails():
    assert 'secondary' in fails(**K1541)
    assert 'secondary' not in fails({'sec_mode': 'scaled'}, **K1541)   # what v2.4 got wrong


def test_v26_scaled_secondary_fails_without_confirmation():
    """a secondary significant after the red-noise scaling needs no confirmation (the v2.4 rule is kept)"""
    o = dict(VAR, sec_sig=30.0)                                        # 30 / sqrt(25) = 6
    assert 'secondary' in fails(**o)
    # white-noise star (scale 1): gated == raw == scaled
    assert 'secondary' in fails(**dict(VAR, null_chi2red=1.0))


def test_v26_older_rows_scaled():
    """rows without sec_sig_scan / sec_half_min (before v2.5) are judged as v2.4 (scaled)"""
    old = {k: v for k, v in VAR.items() if k not in ('sec_sig_scan', 'sec_scan_cut', 'sec_half_min')}
    assert 'secondary' not in fails(**old)
    assert 'secondary' in fails(**dict(old, sec_sig=26.0))


def test_v26_occultation_allowance_unchanged():
    o = verdict(**dict(VAR, sec_sig_scan=6.0, sec_phase=0.5, period_d=0.84, duration_h=1.8, occ_max_frac=0.09,
                       sec_depth_ppm=60.0))
    assert 'secondary' not in o['fails'].split() and 'secondary-occultation' in o['warn'], o


# --- 2. odd/even ------------------------------------------------------------------------------------------------------
def test_v26_welch_helpers():
    assert vp.welch_dof(1.0, np.inf, 1.0, np.inf) == np.inf
    assert abs(vp.welch_dof(1.0, 1.0, 1.0, 1.0) - 2.0) < 1e-12       # 2 + 2 events, equal errors: 2 dof
    assert abs(vp.welch_dof(1.0, 1.0, 1.0, np.inf) - 4.0) < 1e-12    # one class known: (1 + 1)^2 / 1
    assert abs(vp.two_sided_p(3.0, np.inf) - vp.OE_P_CUT) < 1e-15
    p2 = vp.two_sided_p(3.0, 2.0)
    assert 0.09 < p2 < 0.10, p2                                      # the reviewer's 9.6 %
    assert abs(vp.OE_P_CUT - 0.0026998) < 1e-6


def test_v26_odd_even_two_vs_two_calibrated():
    """null 2 + 2 (and 3 + 3) events whose scatter is 3x / 10x the formal error, classes built as vet()'s wm_emp does
    (error floored at the formal one, n - 1 dof): |t| >= 3 fails several % of them, the p-value rule at most 0.27 %"""
    rng = np.random.default_rng(26); e = 1.0
    for s, k, n in ((3.0, 2, 20000), (10.0, 2, 20000), (3.0, 3, 20000)):
        hit_t = hit_p = 0
        for _ in range(n):
            cls = []
            for _c in range(2):
                d = s * rng.standard_normal(k); m = d.mean(); r2 = np.sum((d - m) ** 2) / e ** 2 / (k - 1)
                cls.append((m, math.sqrt(max(1.0, r2) * e * e / k), k - 1.0))
            (m1, e1, n1), (m2, e2, n2) = cls
            t = abs(m1 - m2) / math.hypot(e1, e2)
            hit_t += t >= 3
            hit_p += vp.two_sided_p(t, vp.welch_dof(e1, n1, e2, n2)) < vp.OE_P_CUT
        assert hit_t / n > 0.03, (s, k, hit_t / n)
        assert hit_p / n <= vp.OE_P_CUT + 3 * math.sqrt(vp.OE_P_CUT / n), (s, k, hit_p / n)


def test_v26_odd_even_verdict_uses_p():
    # 2 + 2 events: t = 3.5 at ~2 dof is p ~ 0.07: no odd-even (v2.5 failed it at emp >= 3)
    o = dict(odd_even_sig=1.0, odd_even_sig_emp=3.5, odd_even_dof_emp=2.0, odd_even_p_emp=vp.two_sided_p(3.5, 2.0))
    assert 'odd-even' not in fails(**o)
    # many events (dof large): the same t fails
    o = dict(odd_even_sig=1.0, odd_even_sig_emp=3.5, odd_even_dof_emp=200.0, odd_even_p_emp=vp.two_sided_p(3.5, 200.0))
    assert fails(**o) == ['odd-even']
    # a real EB with 2 + 2 events and a large contrast still fails (t = 25 at 2 dof: p ~ 0.0016)
    o = dict(odd_even_sig=8.0, odd_even_sig_emp=25.0, odd_even_dof_emp=2.0, odd_even_p_emp=vp.two_sided_p(25.0, 2.0))
    assert fails(**o) == ['odd-even']
    assert verdict({'oe_mode': 'scaled'}, **dict(o, odd_even_sig=1.0))['pass'] == 1   # the switch still works


def test_v26_odd_even_nan_falls_back():
    """a NaN per-class value (a class with < 2 events) no longer switches the veto off (v2.5 did)"""
    nan = float('nan')
    assert fails(odd_even_sig=4.0, odd_even_sig_emp=nan, odd_even_dof_emp=nan, odd_even_p_emp=nan) == ['odd-even']
    assert fails(odd_even_sig=4.0, odd_even_sig_emp=nan) == ['odd-even']            # v2.5 row with NaN emp
    assert fails(odd_even_sig=1.0, odd_even_sig_emp=nan, odd_even_p_emp=nan) == []
    assert fails(odd_even_sig=1.0, odd_even_sig_emp=4.0) == ['odd-even']            # v2.5 row: emp >= 3 as before
    assert fails(odd_even_sig=4.0) == ['odd-even']                                  # rows before v2.5


def test_v26_odd_even_columns_from_vet():
    """vet() writes the class counts, Welch dof and p-value; 2 + 2 transits give a few dof, many transits many"""
    P = 22.0
    o = run(lc_with(41, P, 3.0, 2000e-6, noise=150e-6, quarters=1), P=P, ep=EP, dur_h=3.0)
    assert o['odd_n'] in (1, 2, 3) and o['even_n'] in (1, 2, 3), o          # 4 transits in one 88-d quarter
    if np.isfinite(o['odd_even_sig_emp']):
        assert np.isfinite(o['odd_even_p_emp']), o
        exp = vp.two_sided_p(o['odd_even_sig_emp'], o['odd_even_dof_emp'])
        assert abs(o['odd_even_p_emp'] - exp) < 1e-12, o
    o = run(lc_with(42, 2.5, 2.0, 1000e-6, noise=150e-6), P=2.5, ep=EP, dur_h=2.0)
    assert o['odd_n'] > 20 and o['even_n'] > 20, o
    assert np.isfinite(o['odd_even_p_emp']) and (o['odd_even_dof_emp'] > 20 or not np.isfinite(o['odd_even_dof_emp'])), o
    assert o['pass'] == 1, o


def test_v26_odd_even_eb_still_fails():
    """an EB at twice the period (alternating 3000 / 1500 ppm) still fails odd-even"""
    o = run(lc_with(43, 3.1, 2.5, None, depths=lambda k: 3000e-6 if k % 2 else 1500e-6, noise=150e-6), P=3.1, ep=EP,
            dur_h=2.5)
    assert 'odd-even' in o['fails'].split(), o


# --- 3. kbonus secondary follows --sec-mode ----------------------------------------------------------------------------
def test_v26_kbonus_secondary_follows_sec_mode():
    row = dict(sec_sig=4.5, sec_depth_ppm=10.0, null_chi2red=4.0, sec_scan_cut=4.5, sec_phase=0.37)
    for mode, extra, exp in (('raw', {}, True), ('scaled', {}, False), ('gated', {}, False),
                             ('gated', {'sec_sig_scan': 5.0}, True), ('gated', {'sec_half_min': 3.1}, True),
                             ('scaled', {'sec_sig_scan': 5.0}, False)):
        o = verdict({'kbonus': 1, 'sec_mode': mode}, **dict(row, **extra))
        assert ('kb-secondary' in o['fails'].split()) == exp, (mode, extra, o['fails'])
        assert 'secondary' not in o['fails'].split(), (mode, o['fails'])           # raw 4.5 < 5: no main-rule fail
