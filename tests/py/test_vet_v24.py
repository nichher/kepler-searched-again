#!/usr/bin/env python3
"""vet_periodic v2.4 (synthetic, no network):
1. a short-period transit (dur / P > 0.1) without a secondary is not failed as 'secondary' (the scan used to
   start at phase 0.1, inside the primary);
2. snr_clip is required in every mode (99 events at 0.65 sigma + one 8-sigma glitch: snr 7.2, snr_clip 6.5);
3. a centroid offset fixed on the sky, which cancels in detector coordinates over four rotated quarters, is found
   on the sky (cen_sig) while the detector-frame diagnostic (cen_sig_det) misses it;
4. cen_sig >= 5 asks for a difference image at any implied offset (centroid-check warning, not a fail)."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_vet_periodic import fake_lc, run  # noqa: E402
import vet_periodic as vp  # noqa: E402


def with_wcs(lc, angles_deg, sky_shift=None, ep=55000.3, P=5.0, dur_h=3.0):
    """Give each quarter a pixel -> sky matrix rotated by its angle (4" pixels); optionally move the in-transit
    centroid by a fixed sky offset (deg), seen in each quarter through the inverse of its matrix."""
    s = 3.98 / 3600
    lc = {k: v.copy() for k, v in lc.items()}
    for k in ('cd11', 'cd12', 'cd21', 'cd22'):
        lc[k] = np.full(lc['t'].size, np.nan)
    ph = (lc['t'] - ep + 0.5 * P) % P - 0.5 * P
    intr = np.abs(ph) < 0.5 * dur_h / 24
    for q, a in zip(range(4), angles_deg):
        sel = lc['qt'] == q; c, si = math.cos(math.radians(a)), math.sin(math.radians(a))
        cd = s * np.array([[c, -si], [si, c]])
        lc['cd11'][sel], lc['cd12'][sel], lc['cd21'][sel], lc['cd22'][sel] = cd[0, 0], cd[0, 1], cd[1, 0], cd[1, 1]
        if sky_shift is not None:
            dpix = np.linalg.solve(cd, np.asarray(sky_shift))
            lc['cx'][sel & intr] += dpix[0]; lc['cy'][sel & intr] += dpix[1]
    return lc


def test_v24_short_period_no_false_secondary():
    P, dur = 1.2, 4.0                                     # dur / P = 0.14: the old scan's phase 0.1 is in the primary
    o = run(fake_lc(11, depth=600e-6, P=P, dur_h=dur), P=P, dur_h=dur)
    assert o['n_tr'] > 200, o
    assert 'secondary' not in o['fails'], o
    assert not (o['sec_sig'] >= 5), o
    assert np.isnan(o['sec_phase']) or min(o['sec_phase'], 1 - o['sec_phase']) * P >= dur / 24, o


def test_v24_snr_clip_in_every_mode():
    base = dict(snr=7.2, snr_clip=6.5, n_tr=100, odd_even_sig=0.5, sec_sig=0.5, sec_depth_ppm=0.0, depth_ppm=100.0,
                chi2_p_clip=0.5, max_frac=0.1, sap_ratio=1.0, cen_sig=0.0, cen_offset_pix=0.0, wing_frac=0.0,
                wing_sig=0.0, period_d=5.0, null_chi2red=1.0, half_z=1.0, season_p=0.5, season_minfrac=0.9,
                ph05_frac=0.0, ph05_snr=0.0, ph05_n=10, ph05_share=0.1)
    for cuts in (None, dict(kbonus=1)):
        o = dict(base); vp.verdict(o, 3, cuts=cuts)
        assert 'snr-clipped' in o['fails'].split() and o['pass'] == 0, (cuts, o)
    o = dict(base, snr_clip=7.5); vp.verdict(o, 3)
    assert o['pass'] == 1, o
    o = dict(base); del o['snr_clip']; vp.verdict(o, 3)   # rows from older versions have no snr_clip
    assert 'snr-clipped' not in o['fails'], o
    # the glitch example from the review note: snr counts the glitch, snr_clip does not
    d = np.r_[np.full(99, 0.65), 8.0]
    snr = d.sum() / math.sqrt(d.size); snr_clip = d[:99].sum() / math.sqrt(99)
    assert snr > 7.0 > snr_clip, (snr, snr_clip)


def test_v24_centroid_on_sky_survives_rotation():
    shift = (2.5e-4 * 3.98 / 3600, 0.0)                   # 0.25 mpix-equivalent per 1 pixel, fixed on the sky
    lc = with_wcs(fake_lc(5), (0, 90, 180, 270), sky_shift=shift)
    o = run(lc)
    assert o['cen_n_quarters'] == 4, o
    assert o['cen_sig'] > 5, o                            # found on the sky
    assert o['cen_sig_det'] < 3, o                        # cancels in detector coordinates
    assert o['cen_ra_mas'] > 0 and abs(o['cen_dec_mas']) < 0.5 * o['cen_ra_mas'], o
    null = [run(with_wcs(fake_lc(s), (0, 90, 180, 270)))['cen_sig'] for s in range(8)]
    assert 0.5 < float(np.median(null)) < 2.5, null       # pure noise stays ~1 on the sky too


def test_v24_strong_centroid_small_offset_warns():
    for cs, off in ((7.84, 0.80), (5.13, 0.925)):        # KIC 9412623, KIC 10121344 (main06-09)
        o = dict(snr=20.0, snr_clip=20.0, n_tr=20, odd_even_sig=0.5, sec_sig=0.5, sec_depth_ppm=0.0, depth_ppm=100.0,
                 chi2_p_clip=0.5, max_frac=0.1, sap_ratio=1.0, cen_sig=cs, cen_offset_pix=off, wing_frac=0.0,
                 wing_sig=0.0, period_d=5.0, null_chi2red=1.0, half_z=1.0, season_p=0.5, season_minfrac=0.9,
                 ph05_frac=0.0, ph05_snr=0.0, ph05_n=10, ph05_share=0.1)
        vp.verdict(o, 3)
        assert 'centroid-check' in o['warn'] and o['pass'] == 1, o
    o = dict(o, cen_sig=4.9, cen_offset_pix=0.8); vp.verdict(o, 3)
    assert 'centroid-check' not in o['warn'], o


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_v24'):
            f(); print('ok', name)
