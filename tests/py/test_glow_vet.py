#!/usr/bin/env python3
"""Synthetic checks of tools/analysis/glow_vet.py (no network, no FITS): a BEER signal on the target passes every
gate; the same signal with a centroid shift (a background binary), with no counterpart in SAP flux (made by PDC),
on a crowded target, or from evolving spots, or at a catalogued rotation period, fails the matching gate; a
signal too weak for the centroids to locate is `centroid-inconclusive`, not a pass.
Run: python3 tests/py/test_glow_vet.py"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glow_vet as gv  # noqa: E402
from test_glow_search import kepler_times, beer, systematics, spot_signal  # noqa: E402

P, T0 = 2.37, 140.123


def make(seed, signal='beer', crowd=0.99, cen_shift=0.0, sap_signal=True, amp=(80, 10, 40), cen_noise=2e-5):
    rng = np.random.default_rng(seed)
    t, q = kepler_times(seed)
    if signal == 'beer':
        s = beer(t, P, T0, *amp)
    else:
        s = spot_signal(t, rng)
    pdc = s + systematics(t, q, rng) + rng.normal(0, 100e-6, t.size)
    sap = (crowd * s if sap_signal else 0.0) + systematics(t, q, rng) + rng.normal(0, 100e-6, t.size)
    cx = cen_shift * s + rng.normal(0, cen_noise, t.size) + 1e-4 * np.sin(t / 7.0)
    cy = 0.5 * cen_shift * s + rng.normal(0, cen_noise, t.size)
    return dict(t=t, pdc=pdc, sap=sap, cx=cx, cy=cy, q=q, season=(q + 2) % 4,
                crowdsap=np.full(16, crowd), flfrcsap=np.full(16, 0.9))


def vet(v, period=P, prot=np.nan):
    return gv.vet_row(dict(kic=1, period_d=period), v, (), prot)


def test_on_target_passes():
    o = vet(make(31))
    assert o['vet_pass'] == 1, o
    assert abs(o['sap_pdc_ratio'] - 0.99) < 0.1 and o['cen_offset_sig'] < 3, o
    print(f"ok on target: SAP/PDC {o['sap_pdc_ratio']:.3f} (CROWDSAP 0.99), centroid offset "
          f"{o['cen_offset_pix']:.3f} +- {o['cen_offset_err']:.3f} pix, sideband {o['sideband_excess']:.2f}: passes "
          f"({o['note']})")


def test_centroid_shift_fails():
    o = vet(make(32, cen_shift=0.8))
    assert o['gate_centroid'] == 0 and not o['vet_pass'], o
    print(f"ok background binary: centroid offset {o['cen_offset_pix']:.2f} pix at {o['cen_offset_sig']:.0f} sigma "
          f"fails ({o['vet_fails']})")


def test_pdc_artifact_fails():
    o = vet(make(33, sap_signal=False))
    assert o['gate_sap'] == 0, o
    print(f"ok PDC-made signal: SAP/PDC {o['sap_pdc_ratio']:.2f}, chi2 {o['sap_chi2']:.0f}: fails ({o['vet_fails']})")


def test_crowded_fails():
    o = vet(make(34, crowd=0.8))
    assert o['gate_crowding'] == 0 and o['gate_sap'] == 1, o
    print(f"ok crowded: CROWDSAP 0.80, a contaminant would need {o['blend_amp_frac']:.2e} fractional amplitude: "
          f"fails ({o['vet_fails']})")


def test_spots_fail():
    v = make(35, signal='spots')
    o = vet(v, period=3.1)
    assert o['gate_spot'] == 0 and o['sideband_excess'] > 2 and abs(o['prot_pre'] / 3.1 - 1) < 0.05, o
    print(f"ok evolving spots: sideband excess {o['sideband_excess']:.1f}, pre-subtraction period "
          f"{o['prot_pre']:.2f} d ({o['spot_dominant']}): fails ({o['vet_fails']})")


def test_catalogue_rotation_fails():
    o = vet(make(36), prot=2 * P * 1.01)
    assert o['gate_spot'] == 0 and o['cat_match'] == '2P', o
    print(f"ok catalogue rotation at 2P: fails ({o['vet_fails']})")


def test_weak_signal_centroid_inconclusive():
    o = vet(make(37, amp=(8, 1, 4), cen_noise=2e-3))
    assert o['gate_centroid'] == -1 and 'centroid-inconclusive' in o['vet_fails'] and not o['vet_pass'], o
    print(f"ok weak signal: centroid error {o['cen_offset_err']:.2f} pix: inconclusive, not a pass")


if __name__ == '__main__':
    test_on_target_passes()
    test_centroid_shift_fails()
    test_pdc_artifact_fails()
    test_crowded_fails()
    test_spots_fail()
    test_catalogue_rotation_fails()
    test_weak_signal_centroid_inconclusive()
    print('all glow_vet tests passed')
