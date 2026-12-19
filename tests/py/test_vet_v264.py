#!/usr/bin/env python3
"""vet_periodic v2.6.4 (synthetic, no network): the event-robust secondary.
A KBonus background-source candidate failed 'secondary' in v2.5-v2.6.3: a few bad events (one at a single-event SNR of
~25) made a raw ~6-sigma 'secondary' that stood out of its phase scan but was in one mission half only.
v2.6.4 repeats the scan with the 1-3 strongest-dip events of each window dropped and fails a secondary only if that view
fails too. Here: the same pattern on a synthetic light curve (fails in v2.6.3 / --sec-robust off, passes with a warning in
v2.6.4), an eclipsing binary with a secondary in every event (fails in both), and the verdict rules on stored rows."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_vet_periodic import run  # noqa: E402,F401  (sets up the import path of vet_periodic)
import vet_periodic as vp  # noqa: E402

P, DUR_H, EP = 12.9, 5.0, 55000.3
QUARTERS = 12


def lc(seed, depth=600e-6, noise=150e-6, bad=(), sec=None):
    """QUARTERS quarters of 88 d, transit every P; bad = [(cycle, phase, depth)] single-event dips of one duration;
    sec = (phase, depth) in every orbit"""
    rng = np.random.default_rng(seed)
    t = np.concatenate([55000 + 93 * q + np.arange(0, 88, vp.CAD) for q in range(QUARTERS)])
    qt = np.concatenate([np.full(np.arange(0, 88, vp.CAD).size, q) for q in range(QUARTERS)])
    x = (t - EP) / P
    pdc = 1 + noise * rng.standard_normal(t.size)
    w = 0.5 * DUR_H / 24 / P
    pdc[np.abs(((x + 0.5) % 1) - 0.5) < w] -= depth
    if sec:
        pdc[np.abs(((x - sec[0] + 0.5) % 1) - 0.5) < w] -= sec[1]
    for (n, p0, dd) in bad:
        pdc[np.abs(x - (n + p0)) < w] -= dd
    sap = pdc + 20e-6 * rng.standard_normal(t.size)
    cx = 500 + 1e-3 * rng.standard_normal(t.size); cy = 300 + 1e-3 * rng.standard_normal(t.size)
    return dict(t=t, pdc=pdc, sap=sap, q=np.zeros(t.size, int), qt=qt, cx=cx, cy=cy)


def vet(lcd, cuts=None):
    vp.load_lc = lambda files: {k: v.copy() for k, v in lcd.items()}
    o, _ = vp.vet(dict(kic='1', period_d=P, epoch_mjd=EP, duration_h=DUR_H), [])
    vp.verdict(o, 3, cuts=cuts)
    return o


# the pattern seen on the background candidate: three bad events at phase 0.80, all in the second half of the mission, one much stronger
BAD = [(50, 0.80, 1700e-6), (58, 0.80, 700e-6), (66, 0.80, 600e-6)]


def test_v264_drop_k():
    assert [vp.sec_drop_k(n) for n in (0, 1, 2, 3, 4, 14, 15, 29, 30, 44, 45, 92, 400)] == \
           [0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3]


def test_v264_event_driven_secondary_passes():
    lcd = lc(11, bad=BAD)
    old = vet(lcd, {'sec_robust': 0})                        # v2.6.3
    assert 'secondary' in old['fails'].split(), old
    o = vet(lcd)
    assert o['pass'] == 1, o
    assert 'secondary-event-driven' in o['warn'].split(), o
    # the raw columns are those of v2.6.3; the robust scan no longer sees a secondary
    assert o['sec_sig'] == old['sec_sig'] and o['sec_sig'] >= 5, o
    assert o['sec_kdrop'] == 3 and o['sec_sig_rob'] < 4, o


def test_v264_eclipsing_binary_still_fails():
    """a secondary in every orbit (an EB: 15 % of the primary at phase 0.5, and an eccentric one at 0.37) survives
    the drop of 3 events and fails in both versions"""
    for sec in ((0.5, 90e-6), (0.37, 90e-6)):
        lcd = lc(12, sec=sec)
        old = vet(lcd, {'sec_robust': 0}); o = vet(lcd)
        assert 'secondary' in old['fails'].split(), (sec, old)
        assert 'secondary' in o['fails'].split(), (sec, o)
        assert 'secondary-event-driven' not in o['warn'].split(), (sec, o)
        assert o['sec_sig_rob'] > 0.8 * o['sec_sig'], (sec, o)
        assert abs(o['sec_phase_rob'] - sec[0]) < 0.02, (sec, o)


def test_v264_eb_plus_bad_events_fails():
    """bad events on top of a real secondary at another phase: the robust view finds the real one and the row fails"""
    o = vet(lc(13, sec=(0.5, 90e-6), bad=BAD))
    assert 'secondary' in o['fails'].split(), o


def test_v264_null_scale():
    """pure noise: the robust maximum stays on the raw scale (median-shift correction), so 5 sigma means the same"""
    d = []
    for s in range(4):
        o = vet(lc(100 + s))
        d.append(o['sec_sig_rob'] - o['sec_sig'])
        assert o['pass'] == 1, o
    assert abs(float(np.median(d))) < 1.0, d


BASE = dict(snr=40.0, snr_clip=40.0, n_tr=80, odd_even_sig=0.5, depth_ppm=500.0, chi2_p_clip=0.5, max_frac=0.05,
            sap_ratio=1.0, cen_sig=0.0, cen_offset_pix=0.0, wing_frac=0.0, wing_sig=0.0, period_d=12.9, duration_h=5.0,
            null_chi2red=2.6, half_z=1.0, season_p=0.5, season_minfrac=0.9, ph05_frac=0.0, ph05_snr=0.0, ph05_n=10,
            ph05_share=0.1, occ_max_frac=0.0001,
            # an event-driven secondary: raw significant and scan-confirmed, robust view flat
            sec_sig=6.2, sec_depth_ppm=60.0, sec_phase=0.80, sec_sig_scan=6.0, sec_scan_cut=4.3, sec_half_min=0.5,
            sec_sig_rob=1.8, sec_depth_rob_ppm=20.0, sec_phase_rob=0.89, sec_sig_scan_rob=2.0, sec_half_min_rob=0.9)


def verdict(cuts=None, **kw):
    o = dict(BASE, **kw); vp.verdict(o, 3, cuts=cuts); return o


def test_v264_verdict_rules():
    for cu in ({}, {'kbonus': 1}):
        o = verdict(cu)
        assert o['pass'] == 1 and 'secondary-event-driven' in o['warn'].split(), o
        for off in (0, '0', 'off'):
            o = verdict(dict(cu, sec_robust=off))
            assert 'secondary' in o['fails'].split(), o                  # v2.6.3
        # robust view fails too (a real secondary that survives the drop): fails with the raw name
        o = verdict(cu, sec_sig_rob=6.0, sec_depth_rob_ppm=58.0, sec_sig_scan_rob=5.5, sec_phase_rob=0.80)
        assert 'secondary' in o['fails'].split() and 'secondary-event-driven' not in o['warn'], o
        # rows without the robust columns (before v2.6.4): v2.6.3
        old = {k: v for k, v in BASE.items() if not k.endswith('_rob') and k != 'sec_depth_rob_ppm'}
        o = dict(old); vp.verdict(o, 3, cuts=cu)
        assert 'secondary' in o['fails'].split(), o
    # a secondary the drop hardly changes (robust > 0.6 x raw) is not event-driven, even if the robust view slides under
    # a threshold (here the 20 % depth line of the unconfirmable rule, and the 4-sigma kb cut)
    o = verdict(sec_sig=7.5, sec_depth_ppm=105.0, sec_sig_scan=np.nan, sec_half_min=np.nan, sec_sig_rob=7.2,
                sec_depth_rob_ppm=95.0, sec_sig_scan_rob=np.nan, sec_half_min_rob=np.nan)
    assert 'secondary' in o['fails'].split() and 'secondary-event-driven' not in o['warn'], o
    o = verdict({'kbonus': 1}, sec_sig=4.0, sec_depth_ppm=105.0, sec_sig_scan=np.nan, sec_half_min=np.nan, sec_sig_rob=3.7,
                sec_sig_scan_rob=np.nan, sec_half_min_rob=np.nan, sec_depth_rob_ppm=95.0)
    assert 'kb-secondary' in o['fails'].split(), o
    # fewer than 10 transits: not released (one orbit is > 10 % of the data)
    o = verdict(n_tr=9)
    assert 'secondary' in o['fails'].split() and 'secondary-event-driven' not in o['warn'], o
    assert verdict(n_tr=10)['pass'] == 1
    # the robust view never adds a fail
    o = verdict(sec_sig=1.0, sec_sig_scan=1.0, sec_sig_rob=9.0, sec_sig_scan_rob=9.0, sec_half_min_rob=9.0)
    assert o['pass'] == 1 and 'secondary-event-driven' not in o['warn'], o
    # kb-secondary: an event-driven 4-5 sigma secondary is released as well
    o = verdict({'kbonus': 1}, sec_sig=4.5, sec_sig_scan=5.0)
    assert o['pass'] == 1 and 'secondary-event-driven' in o['warn'].split(), o
    o = verdict({'kbonus': 1, 'sec_robust': 0}, sec_sig=4.5, sec_sig_scan=5.0)
    assert 'kb-secondary' in o['fails'].split(), o


def test_v264_round_trip():
    """a row written by round_row and re-scored keeps its verdict"""
    o = verdict()
    r = vp.round_row(dict(o)); r.pop('pass'); r.pop('fails'); r.pop('warn')
    vp.verdict(r, 3)
    assert r['pass'] == o['pass'] and r['warn'] == o['warn'], (r, o)


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_'):
            v(); print(k, 'ok')
