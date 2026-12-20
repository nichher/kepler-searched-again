#!/usr/bin/env python3
"""vet_periodic v2.4 (synthetic, no network), after the MAI-2 review of 946b5dd:
1. a short-period transit (dur / P > 0.1) without a secondary is not failed as 'secondary';
2. snr_clip: required in every mode, missing or non-finite fails ('no-snr-clip') unless --legacy-rows, and the threshold
   applies to the raw value (6.995 fails a 7.0 floor);
3. real Kepler WCS fixture (KIC 11259686's aperture CD matrix, which is the same in all four seasons), centroid noise
   correlated between MOM_CENTR1 and MOM_CENTR2, and gaps: a source offset is recovered on the sky within its error,
   and pure noise gives cen_sig ~ 1 (the full 2-D covariance and gap-aware windows keep it calibrated);
4. per-quarter depths: the same sky offset seen through quarters with different dilution is still recovered;
5. a synthetic 90-degree rotation of the matrix between quarters (algebra check only: real stars keep one matrix);
6. null-epoch calibration: with red centroid noise, pure noise gives a calibrated cen_sig ~ 1 while a real offset stays;
7. warnings: centroid-check at cen_sig >= 5 at any offset, centroid-disagree for a strong v2.3 mission-average
   centroid with a weak per-quarter one."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_vet_periodic import fake_lc, run  # noqa: E402
import vet_periodic as vp  # noqa: E402
REAL_LOAD_LC = vp.load_lc      # test_vet_periodic.run() monkeypatches vp.load_lc; the FITS test needs the real one

# KIC 11259686, aperture image WCS (CDELT_i * PC_ij), deg / pixel; identical in seasons 0-3 (modules 15/3/11/23, output 3)
KEPLER_CD = np.array([[5.174893e-04, -9.926917e-04], [-9.786211e-04, -5.093498e-04]])
EP, P, DUR_H = 55000.3, 5.0, 3.0


def kepler_lc(seed, depth=400e-6, offset_arcsec=(0.0, 0.0), rho=0.7, cen_noise=2e-3, dilution=None, cds=None, cen_red=0.0):
    """fake_lc's 4 quarters with real WCS, correlated centroid noise, a 2-day gap in each quarter, and an in-transit
    centroid shift = depth_q x source offset (sky offset -> pixels through the quarter's matrix)."""
    rng = np.random.default_rng(seed + 100000)            # independent of fake_lc's flux noise (same seed there)
    lc = fake_lc(seed, depth=0.0)
    t, qt = lc['t'], lc['qt']
    ph = (t - EP + 0.5 * P) % P - 0.5 * P
    intr = np.abs(ph) < 0.5 * DUR_H / 24
    keep = np.ones(t.size, bool)
    for q in range(4):                                     # a gap of 2 days inside every quarter
        t0 = t[qt == q][0] + 40
        keep &= ~((qt == q) & (t > t0) & (t < t0 + 2))
    g = rng.standard_normal((2, t.size))
    lc['cx'] = 500 + cen_noise * g[0]
    lc['cy'] = 300 + cen_noise * (rho * g[0] + math.sqrt(1 - rho * rho) * g[1])
    if cen_red:   # AR(1) centroid drift on ~6 h scales: window means scatter more than white noise predicts
        a = math.exp(-vp.CAD / 0.25)
        for key in ('cx', 'cy'):
            e = rng.standard_normal(t.size) * cen_red * math.sqrt(1 - a * a); x = np.zeros(t.size)
            for i in range(1, t.size):
                x[i] = a * x[i - 1] + e[i]
            lc[key] = lc[key] + x
    for k in ('cd11', 'cd12', 'cd21', 'cd22'):
        lc[k] = np.zeros(t.size)
    off = np.asarray(offset_arcsec, float) / 3600
    for q in range(4):
        sel = qt == q
        cd = KEPLER_CD if cds is None else cds[q]
        lc['cd11'][sel], lc['cd12'][sel], lc['cd21'][sel], lc['cd22'][sel] = cd[0, 0], cd[0, 1], cd[1, 0], cd[1, 1]
        dq = depth * (1.0 if dilution is None else dilution[q])
        lc['pdc'][sel & intr] -= dq; lc['sap'][sel & intr] -= dq
        dpix = np.linalg.solve(cd, dq * off)               # the photocentre moves by depth x offset
        lc['cx'][sel & intr] += dpix[0]; lc['cy'][sel & intr] += dpix[1]
    return {k: v[keep] for k, v in lc.items()}


def test_v24_short_period_no_false_secondary():
    Ps, dur = 1.2, 4.0                                     # dur / P = 0.14: the old scan's phase 0.1 is in the primary
    o = run(fake_lc(11, depth=600e-6, P=Ps, dur_h=dur), P=Ps, dur_h=dur)
    assert o['n_tr'] > 200, o
    assert 'secondary' not in o['fails'], o
    assert not (o['sec_sig'] >= 5), o
    assert np.isnan(o['sec_phase']) or min(o['sec_phase'], 1 - o['sec_phase']) * Ps >= dur / 24, o


BASE = dict(snr=7.2, snr_clip=6.5, n_tr=100, odd_even_sig=0.5, sec_sig=0.5, sec_depth_ppm=0.0, depth_ppm=100.0,
            chi2_p_clip=0.5, max_frac=0.1, sap_ratio=1.0, cen_sig=0.0, cen_offset_pix=0.0, wing_frac=0.0,
            wing_sig=0.0, period_d=5.0, null_chi2red=1.0, half_z=1.0, season_p=0.5, season_minfrac=0.9,
            ph05_frac=0.0, ph05_snr=0.0, ph05_n=10, ph05_share=0.1)


def verdict(cuts=None, **kw):
    o = dict(BASE, **kw); vp.verdict(o, 3, cuts=cuts); return o


def test_v24_snr_clip_rules():
    for cuts in (None, dict(kbonus=1)):
        o = verdict(cuts); assert 'snr-clipped' in o['fails'].split() and o['pass'] == 0, (cuts, o)
    assert verdict(snr_clip=7.5)['pass'] == 1
    o = dict(BASE); del o['snr_clip']; vp.verdict(o, 3)
    assert 'no-snr-clip' in o['fails'].split() and o['pass'] == 0, o           # fails closed
    o = verdict(snr_clip=float('nan')); assert 'no-snr-clip' in o['fails'].split(), o
    o = dict(BASE); del o['snr_clip']; vp.verdict(o, 3, cuts=dict(legacy=1))
    assert 'no-snr-clip' in o['warn'].split() and 'no-snr-clip' not in o['fails'], o
    o = verdict(snr=7.2, snr_clip=6.995); assert 'snr-clipped' in o['fails'].split(), o   # raw value, not round(.,2)
    d = np.r_[np.full(99, 0.65), 8.0]                     # the review note's glitch example
    assert d.sum() / math.sqrt(d.size) > 7.0 > d[:99].sum() / math.sqrt(99)


def test_v24_real_wcs_offset_recovered_and_null_calibrated():
    true = (4.0, -2.0)                                     # arcsec, a neighbour at 4.5" (~1.1 px)
    o = run(kepler_lc(21, depth=1500e-6, offset_arcsec=true))
    assert o['cen_n_quarters'] == 4 and o['cen_indeterminate'] == 0, o
    assert o['cen_sig'] > 5, o
    for got, want in ((o['cen_offset_ra_arcsec'], true[0]), (o['cen_offset_dec_arcsec'], true[1])):
        assert abs(got - want) < 3 * o['cen_offset_err_arcsec'], o
    null = [run(kepler_lc(s, depth=1500e-6))['cen_sig'] for s in range(30, 42)]
    # 2-D significance of pure noise: median sqrt(chi2_2 median) ~ 1.18; a diagonal covariance with rho = 0.7
    # noise would misplace it
    assert 0.6 < float(np.median(null)) < 2.0, null


def test_v24_quarter_dilution_does_not_bias_offset():
    true = (3.0, 3.0)
    o = run(kepler_lc(23, depth=2000e-6, offset_arcsec=true, dilution=(1.0, 0.5, 1.0, 0.5)))
    assert o['cen_sig'] > 5, o
    for got, want in ((o['cen_offset_ra_arcsec'], true[0]), (o['cen_offset_dec_arcsec'], true[1])):
        assert abs(got - want) < 3 * o['cen_offset_err_arcsec'], o


def test_v24_rotated_matrices_algebra():
    s = 3.98 / 3600
    cds = []
    for a in (0, 90, 180, 270):                            # algebra check: real stars keep one matrix (see the docstring)
        c, si = math.cos(math.radians(a)), math.sin(math.radians(a))
        cds.append(s * np.array([[c, -si], [si, c]]))
    true = (4.0, 0.0)
    o = run(kepler_lc(25, depth=1500e-6, offset_arcsec=true, cds=cds))
    assert o['cen_sig'] > 5 and abs(o['cen_offset_ra_arcsec'] - 4.0) < 3 * o['cen_offset_err_arcsec'], o


def test_v24_centroid_null_calibration():
    # red centroid noise: the raw significance of pure noise is inflated, the null-epoch scale brings it back to ~1
    raw, cal, scale = [], [], []
    for sd in range(50, 58):
        o = run(kepler_lc(sd, depth=1500e-6, cen_red=4e-3))
        raw.append(o['cen_sig_raw']); cal.append(o['cen_sig']); scale.append(o.get('cen_null_scale', 1.0))
    assert float(np.median(scale)) > 1.3, (scale, raw)
    assert float(np.median(raw)) > float(np.median(cal)), (raw, cal)
    assert 0.5 < float(np.median(cal)) < 2.2, (cal, raw, scale)
    o = run(kepler_lc(60, depth=3000e-6, offset_arcsec=(6.0, 0.0), cen_red=4e-3))   # a real offset survives it
    assert o['cen_sig'] > 5 and abs(o['cen_offset_ra_arcsec'] - 6.0) < 3 * o['cen_offset_err_arcsec'], o
    assert o['cen_null_n'] >= 3 and o['cen_sig'] <= o['cen_sig_raw'], o


def test_v24_null_offsets_when_transits_miss_quarters():
    # long periods: the real transits fall in a few quarters and a null epoch in others. The null offset fit must
    # still run there (mission depth, this quarter's own error), not drop every quarter. The real epoch's quarterly
    # depths are replaced by quarters that never occur, as for a null epoch in other quarters.
    real = vp.centroid_on_sky
    def disjoint(*a, **k):
        if k.get('fix_dq') is not None:
            k['fix_dq'] = {999: (1e-3, 1e-12)}
        return real(*a, **k)
    vp.centroid_on_sky = disjoint
    try:
        o = run(kepler_lc(52, depth=1500e-6, cen_red=4e-3))
    finally:
        vp.centroid_on_sky = real
    assert o.get('cen_null_n_offset', 0) >= 3 and not o.get('cen_offset_uncalibrated'), o


# real per-season aperture CD matrices (deg / pixel) from the CD survey of the main06-09 passes (2026-12-16)
REAL_CD = {
    '7619120': [[5.440843e-04, 9.496941e-04, -9.590008e-04, 5.490742e-04], [5.455649e-04, 9.486994e-04, -9.578114e-04, 5.505182e-04],
                [5.451751e-04, 9.490262e-04, -9.584200e-04, 5.501254e-04], [5.456684e-04, 9.499594e-04, -9.581922e-04, 5.500727e-04]],
    '7604328': [[-5.972369e-04, 9.208704e-04, 9.258159e-04, 6.006584e-04], [9.209089e-04, -5.973458e-04, 6.007471e-04, 9.260635e-04],
                [-5.975325e-04, 9.207619e-04, 9.260302e-04, 6.008672e-04], [9.208038e-04, -5.975222e-04, 6.007526e-04, 9.259634e-04]],
    '9463288': [[6.033913e-04, -9.412023e-04, -9.292176e-04, -5.952043e-04], [-9.408640e-04, 6.034366e-04, -5.948276e-04, -9.286075e-04],
                [6.034319e-04, -9.411481e-04, -9.288528e-04, -5.948106e-04], [-9.416336e-04, 6.035183e-04, -5.947333e-04, -9.290336e-04]],
}


def test_v24_real_season_matrices_ordinary_and_module13():
    # review of 9b012f1, finding 3: real four-season WCS. An ordinary star (one matrix in all seasons): the per-quarter
    # detector-frame and sky-frame shift significances agree. The two module-13 stars swap their pixel axes in
    # alternate seasons: a sky-fixed offset chosen to cancel in detector coordinates is still found on the sky.
    for kic, cds in REAL_CD.items():
        M = [np.array(c).reshape(2, 2) for c in cds]
        if kic == '7619120':
            off = (5.0, -3.0)
        else:                                              # season-0 pixel shift (1, -1) -> season-1 shift (-1, 1)
            v = M[0] @ np.array([1.0, -1.0]); off = tuple(v / np.hypot(*v) * 6.0)             # 6 arcsec on the sky
        o = run(kepler_lc(70, depth=2000e-6, offset_arcsec=off, cds=M))
        assert o['cen_shift_sig'] > 5 and o['cen_sig'] > 5, (kic, o)
        for got, want in ((o['cen_offset_ra_arcsec'], off[0]), (o['cen_offset_dec_arcsec'], off[1])):
            assert abs(got - want) < 3 * o['cen_offset_err_arcsec'], (kic, got, want, o)
        r = o['cen_sig_det_coherent'] / o['cen_shift_sig_raw']
        if kic == '7619120':
            assert 0.8 < r < 1.25, (kic, r, o)            # same frame up to a fixed rotation
        else:
            assert r < 0.5, (kic, r, o)                    # mirrored seasons cancel in detector coordinates


def test_v24_centroid_warnings():
    for cs, off in ((7.84, 0.80), (5.13, 0.925)):        # KIC 9412623, KIC 10121344 (main06-09)
        for kw in (dict(cen_sig=cs, cen_offset_pix=off, cen_mirrored=1, cen_n_quarters_fit=4, cen_indeterminate=0),     # sky rule decides
                   dict(cen_sig_det=cs, cen_offset_pix_det=off, cen_indeterminate=0)):              # pooled rule decides
            o = verdict(snr=20.0, snr_clip=20.0, **kw)
            assert 'centroid-check' in o['warn'] and o['pass'] == 1, (kw, o)
    o = verdict(snr=20.0, snr_clip=20.0, cen_sig_det=4.9, cen_offset_pix_det=0.8); assert 'centroid-check' not in o['warn'], o
    # centroid-disagree compares two shift significances, only on a determinate per-quarter result of a mirrored star
    o = verdict(snr=20.0, snr_clip=20.0, cen_sig=0.7, cen_shift_sig_raw=0.7, cen_sig_det=9.0, cen_indeterminate=0, cen_mirrored=1, cen_n_quarters_fit=4)
    assert 'centroid-disagree' in o['warn'] and o['pass'] == 1, o
    o = verdict(snr=20.0, snr_clip=20.0, cen_sig=0.7, cen_shift_sig_raw=0.7, cen_sig_det=9.0, cen_indeterminate=0, cen_mirrored=0)
    assert 'centroid-disagree' not in o['warn'], o                                     # not on other stars (noise there)
    o = verdict(snr=20.0, snr_clip=20.0, cen_shift_sig_raw=3.5, cen_sig_det=9.0, cen_indeterminate=0, cen_mirrored=1, cen_n_quarters_fit=4)
    assert 'centroid-disagree' not in o['warn'], o
    # raw vs raw: a calibrated value below 3 with a raw value above 3 does not trigger it
    o = verdict(snr=20.0, snr_clip=20.0, cen_shift_sig=1.0, cen_shift_sig_raw=4.0, cen_sig_det=9.0, cen_indeterminate=0, cen_mirrored=1, cen_n_quarters_fit=4)
    assert 'centroid-disagree' not in o['warn'], o
    # an indeterminate OFFSET (no quarter with an expected depth snr >= 2) also warns (review of 9b012f1, item 0.2)
    o = verdict(snr=20.0, snr_clip=20.0, cen_sig=float('nan'), cen_indeterminate=0, cen_offset_indeterminate=1)
    assert 'centroid-indeterminate' in o['warn'] and o['pass'] == 1, o
    o = verdict(snr=20.0, snr_clip=20.0, cen_sig=float('nan'), cen_sig_det=9.0, cen_indeterminate=1)
    assert 'centroid-disagree' not in o['warn'] and 'centroid-indeterminate' in o['warn'], o
    o = verdict(snr=20.0, snr_clip=20.0, cen_shift_sig_raw=float('nan'), cen_sig_det=9.0, cen_indeterminate=0)
    assert 'centroid-disagree' not in o['warn'], o


def test_v24_pooled_centroid_fallback():
    # where the per-quarter offset cannot decide, v2.3's pooled detector-frame rule does (centroid-offset-pooled)
    base = dict(snr=20.0, snr_clip=20.0, cen_sig=float('nan'), cen_offset_pix=float('nan'))
    for flag in (dict(cen_indeterminate=0, cen_offset_indeterminate=1), dict(cen_indeterminate=1),
                 dict(cen_indeterminate=0, cen_offset_indeterminate=0, cen_offset_uncalibrated=1)):
        o = verdict(**base, **flag, cen_sig_det=6.0, cen_offset_pix_det=4.0)
        assert 'centroid-offset-pooled' in o['fails'] and o['pass'] == 0, (flag, o)
        o = verdict(**base, **flag, cen_sig_det=6.0, cen_offset_pix_det=2.0)
        assert o['pass'] == 1 and 'centroid-check' in o['warn'], (flag, o)
        o = verdict(**base, **flag, cen_sig_det=2.0, cen_offset_pix_det=9.0)
        assert o['pass'] == 1 and 'centroid-check' not in o['warn'], (flag, o)
    # on a mirrored star a determinate, calibrated offset is judged by the per-quarter rule, not the pooled one
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_offset_indeterminate=0, cen_sig=1.0, cen_mirrored=1, cen_n_quarters_fit=4,
                cen_offset_pix=0.5, cen_sig_det=9.0, cen_offset_pix_det=5.0)
    assert o['pass'] == 1 and 'centroid-offset-pooled' not in o['fails'], o


def test_v24_unconverged_or_singular_offset_is_indeterminate():
    # optimiser not converged -> indeterminate (review of 38eb7838, point 1); near-singular Hessian -> indeterminate
    import scipy.optimize as so
    real_min = so.minimize
    def fake(f, x0, **k):
        r = real_min(f, x0, **k); r.success = False; return r
    so.minimize = fake
    try:
        o = run(kepler_lc(70, depth=2000e-6, offset_arcsec=(5.0, -3.0)))
    finally:
        so.minimize = real_min
    assert o.get('cen_offset_converged') == 0 and o['cen_offset_indeterminate'] == 1 and not np.isfinite(o['cen_sig']), o
    assert 'centroid-indeterminate' in o['warn'], o
    o = run(kepler_lc(70, depth=2000e-6, offset_arcsec=(5.0, -3.0)))
    assert o.get('cen_offset_converged') == 1 and o['cen_offset_indeterminate'] == 0, o



def test_v24_unstable_hessian_is_indeterminate():
    # MAI-2 review (scorecard branch, point 6): the covariance is trusted only when the finite-difference Hessian's
    # eigenvalues agree between steps h and 4h. A normal fit reports the agreement; a forced 50 % disagreement makes the
    # offset indeterminate.
    o = run(kepler_lc(71, depth=2000e-6, offset_arcsec=(5.0, -3.0)))
    assert o['cen_offset_indeterminate'] == 0 and np.isfinite(o['cen_sig']), o
    real_eig = np.linalg.eigvalsh
    calls = {'n': 0}
    def fake(a, *k, **kw):
        calls['n'] += 1
        ev = real_eig(a, *k, **kw)
        return ev * 1.5 if calls['n'] % 2 == 0 else ev          # the 4h Hessian disagrees by 50 %
    np.linalg.eigvalsh = fake
    try:
        o = run(kepler_lc(71, depth=2000e-6, offset_arcsec=(5.0, -3.0)))
    finally:
        np.linalg.eigvalsh = real_eig
    assert o['cen_offset_indeterminate'] == 1 and 'centroid-indeterminate' in o['warn'], o

def test_v24_load_lc_reads_real_aperture_wcs():
    # end to end through load_lc: a temporary Kepler-format LLC file whose APERTURE header carries the real
    # KIC 11259686 Q2 keywords; the expected pixel -> sky derivative comes independently from astropy.wcs
    import tempfile
    from astropy.io import fits
    from astropy.wcs import WCS
    hdr = dict(CTYPE1='RA---TAN', CTYPE2='DEC--TAN', CRVAL1=298.2689294574333, CRVAL2=48.91673529380066,
               CRPIX1=3.5, CRPIX2=4.5, CDELT1=-0.001104176140632, CDELT2=0.001104176140631647,
               PC1_1=-0.4686597, PC1_2=0.8990302, PC2_1=-0.8862879, PC2_2=-0.4612198, CUNIT1='deg', CUNIT2='deg')
    n = 200
    cols = [fits.Column(name=c, format='D', array=v) for c, v in (
        ('TIME', 200.0 + np.arange(n) * vp.CAD), ('PDCSAP_FLUX', np.ones(n)), ('SAP_FLUX', np.ones(n)),
        ('MOM_CENTR1', np.full(n, 500.0)), ('MOM_CENTR2', np.full(n, 300.0)))] + \
        [fits.Column(name='SAP_QUALITY', format='J', array=np.zeros(n, int))]
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, 'kplr011259686-2009259160929_llc.fits')
        ap = fits.ImageHDU(np.ones((8, 7), np.int32), name='APERTURE')
        for k, v in hdr.items():
            ap.header[k] = v
        fits.HDUList([fits.PrimaryHDU(header=fits.Header([('QUARTER', 2)])),
                      fits.BinTableHDU.from_columns(cols, name='LIGHTCURVE'), ap]).writeto(f)
        lc = REAL_LOAD_LC([f])
        cd = np.array([[lc['cd11'][0], lc['cd12'][0]], [lc['cd21'][0], lc['cd22'][0]]])
        w = WCS(fits.open(f)[2].header)
        x0, y0 = 3.0, 4.0
        c0 = w.pixel_to_world_values(x0, y0); cx = w.pixel_to_world_values(x0 + 0.01, y0); cy = w.pixel_to_world_values(x0, y0 + 0.01)
        dec0 = math.radians(c0[1])
        J = np.array([[(cx[0] - c0[0]) * math.cos(dec0), (cy[0] - c0[0]) * math.cos(dec0)],
                      [cx[1] - c0[1], cy[1] - c0[1]]]) / 0.01     # d(RA cos dec, Dec) / d(col, row), deg per pixel
        assert np.allclose(cd, J, rtol=2e-3, atol=1e-9), (cd, J)
        assert lc['qt'][0] == 2 and np.all(lc['cd11'] == lc['cd11'][0])


def test_v24_windows_do_not_cross_gaps():
    # every n-cadence window lies inside one contiguous run: no window spans a gap (review of 9b012f1, item 0.6)
    lc = kepler_lc(41, depth=1500e-6, rho=0.0)
    t, qt = lc['t'], lc['qt']
    sel = qt == 0
    wins = vp.window_cov((lc['cx'], lc['cy']), sel, 6, t, return_windows=True)
    assert len(wins) > 30
    runs = set()
    for r, w in wins:
        assert np.all(np.diff(t[w]) < 1.5 * vp.CAD), (r, t[w])          # consecutive cadences only
        runs.add(r)
    assert len(runs) >= 2                                               # the 2-day gap splits the quarter
    # a window that bridged the gap would hold cadences on both sides of it
    tg = t[sel][0] + 40
    assert not any((t[w] < tg).any() and (t[w] > tg + 2).any() for r, w in wins)


def test_v24_offset_coverage_over_seeds():
    # ~95 % of 2-D 2-sigma regions (chi2_2 < 5.99) should contain the true offset; a mis-sized covariance fails this
    true = np.array([4.0, -2.0]); hits = 0; n = 60
    for sd in range(100, 100 + n):
        o = run(kepler_lc(sd, depth=1500e-6, offset_arcsec=tuple(true)))
        d = np.array([o['cen_offset_ra_arcsec'], o['cen_offset_dec_arcsec']]) - true
        sr, sd_, c = o['cen_offset_ra_err_arcsec'], o['cen_offset_dec_err_arcsec'], o['cen_offset_corr']
        C = np.array([[sr * sr, c * sr * sd_], [c * sr * sd_, sd_ * sd_]])
        hits += float(d @ np.linalg.solve(C, d)) < 5.99
    # nominal 95 %: P(hits < 52 | n = 60, p = 0.95) ~ 0.3 %, so >= 52 (87 %) is a meaningful lower bound
    assert hits >= 52, hits


def test_v24_sap_ratio_judged_against_crowdsap():
    """A transit on a crowded target is shallower in SAP by CROWDSAP (DeepSeek review 2026-12-17)."""
    import importlib.util, pathlib
    p = pathlib.Path(__file__).resolve().parents[2] / 'tools/analysis/vet_periodic.py'
    spec = importlib.util.spec_from_file_location('vp_sap', p); vp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vp)
    base = dict(snr=20.0, snr_clip=20.0, n_tr=10, odd_even_sig=0.5, sec_sig=0.0, sec_depth_ppm=0.0, depth_ppm=500.0,
                chi2_p_clip=0.5, max_frac=0.1)
    for crowd, ratio, bad in ((0.4, 0.4, False), (1.0, 0.4, True), (float('nan'), 0.4, True), (0.4, 1.0, True), (0.4, 0.6, False),
                              (0.2, 1.0, True)):
        o = dict(base, crowdsap=crowd, sap_ratio=ratio)
        vp.verdict(o, 3)
        assert ('sap-pdc' in str(o.get('fails', ''))) == bad, (crowd, ratio, o.get('fails'))


def test_v24_crowded_offset_scaled_by_crowdsap():
    """CROWDSAP 0.5: the aperture's fractional dip is half the PDC depth, so the photocentre moves by
    0.5 x depth x offset; the fitted offset must still be the full offset (DeepSeek audit 2026-12-17)."""
    true = (5.0, -3.0)
    lc = kepler_lc(31, depth=2000e-6, offset_arcsec=(0.5 * true[0], 0.5 * true[1]))   # shift as for crowd 0.5
    lc['crowd'] = np.full(lc['t'].size, 0.5)
    o = run(lc)
    assert o['cen_sig'] > 5, o
    for got, want in ((o['cen_offset_ra_arcsec'], true[0]), (o['cen_offset_dec_arcsec'], true[1])):
        assert abs(got - want) < 3 * o['cen_offset_err_arcsec'] + 0.5, (got, want, o)


def test_v24_sap_ratio_uses_in_transit_crowding():
    """Crowding that differs by quarter: the SAP depth is the mean over the in-transit cadences, so a transit on the
    target gives sap_ratio = the in-transit mean CROWDSAP, not the cadence median (Code Router review, B3)."""
    lc = kepler_lc(41, depth=1500e-6)
    crowd = np.choose(lc['qt'].astype(int), [0.1, 0.1, 0.1, 0.9]).astype(float)
    lc['crowd'] = crowd
    lc['sap'] = 1 + (lc['pdc'] - 1) * crowd                # the target's dip seen through each quarter's crowding
    o = run(lc)
    ph = (lc['t'] - EP + 0.5 * P) % P - 0.5 * P
    want = crowd[np.abs(ph) < 0.5 * DUR_H / 24].mean()
    assert abs(o['crowd_intr'] - want) < 0.02, (o['crowd_intr'], want)
    assert abs(o['sap_ratio'] / o['crowd_intr'] - 1) < 0.2, o
    assert o['crowdsap'] == 0.1 and 'sap-pdc' not in o['fails'], o      # the median rule would have failed it (ratio/0.1 ~ 3)
    # verdict prefers crowd_intr; rows without it fall back to crowdsap
    assert 'sap-pdc' not in verdict(sap_ratio=0.3, crowd_intr=0.3, crowdsap=0.1)['fails']
    assert 'sap-pdc' in verdict(sap_ratio=0.3, crowdsap=0.1)['fails']
    assert 'sap-pdc-indeterminate' not in verdict(sap_ratio=0.0004, crowdsap=0.0004)['warn']   # raw, not rounded to 0
    assert vp.round_row(dict(crowdsap=0.12345))['crowdsap'] == 0.123


def test_v24_crowdsap_zero_is_indeterminate():
    """CROWDSAP 0 leaves no target dip: the SAP test cannot be made (warning, not a pass by mapping to 1) and the
    centroid fit cannot scale the depth (quarter unusable), Code Router review M1."""
    o = verdict(snr_clip=20.0, snr=20.0, sap_ratio=0.0, crowd_intr=0.0)
    assert 'sap-pdc' not in o['fails'] and 'sap-pdc-indeterminate' in o['warn'].split(), o
    lc = kepler_lc(42, depth=1500e-6, offset_arcsec=(6.0, 0.0))
    lc['crowd'] = np.zeros(lc['t'].size)
    o = run(lc)
    assert o.get('cen_indeterminate') == 1, o                 # every quarter unusable: no per-quarter result


def test_v24_one_quarter_offset_only_warns():
    """A per-quarter offset fitted from ONE quarter never decides: the pooled rule does, and the case is named
    (Code Router reviews, S3 and the rule review)."""
    kw = dict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_offset_indeterminate=0, cen_sig=8.0, cen_offset_pix=4.0,
              cen_mirrored=1)
    o = verdict(cen_n_quarters_fit=1, **kw)
    assert 'centroid-offset' not in o['fails'] and 'centroid-one-quarter' in o['warn'].split(), o
    o = verdict(cen_n_quarters_fit=1, cen_sig_det=6.0, cen_offset_pix_det=4.0, **kw)
    assert 'centroid-offset' in o['fails'].split(), o                                  # the pooled veto stands
    assert 'centroid-offset' in verdict(cen_n_quarters_fit=2, **kw)['fails'].split()


def test_v24_no_wcs_is_named():
    """No quarter has the aperture WCS: the sky test did not run, which is named in warn (S3)."""
    o = run(fake_lc(43, depth=800e-6))                      # fake_lc has no WCS columns
    assert o.get('cen_no_wcs') == 1 and 'no-wcs' in o['warn'].split(), o
    lc = kepler_lc(44, depth=800e-6)
    o = run(lc)
    assert o.get('cen_no_wcs') is None and 'no-wcs' not in o['warn'].split(), o


def test_v24_load_lc_reads_cd_matrix_keywords():
    """An aperture header written with CDi_j (no CDELT/PC) gives the same matrix (S3)."""
    import tempfile
    from astropy.io import fits
    n = 50
    cols = [fits.Column(name=c, format='D', array=v) for c, v in (
        ('TIME', 200.0 + np.arange(n) * vp.CAD), ('PDCSAP_FLUX', np.ones(n)), ('SAP_FLUX', np.ones(n)),
        ('MOM_CENTR1', np.full(n, 500.0)), ('MOM_CENTR2', np.full(n, 300.0)))] + \
        [fits.Column(name='SAP_QUALITY', format='J', array=np.zeros(n, int))]
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, 'kplr011259686-2009259160929_llc.fits')
        ap = fits.ImageHDU(np.ones((8, 7), np.int32), name='APERTURE')
        for k, v in zip(('CD1_1', 'CD1_2', 'CD2_1', 'CD2_2'), KEPLER_CD.ravel()):
            ap.header[k] = float(v)
        fits.HDUList([fits.PrimaryHDU(header=fits.Header([('QUARTER', 2)])),
                      fits.BinTableHDU.from_columns(cols, name='LIGHTCURVE'), ap]).writeto(f)
        lc = REAL_LOAD_LC([f])
        cd = np.array([[lc['cd11'][0], lc['cd12'][0]], [lc['cd21'][0], lc['cd22'][0]]])
        assert np.allclose(cd, KEPLER_CD), cd


def test_v24_verdict_uses_raw_values():
    """Thresholds apply to full-precision values; rounding happens only when a row is written (S4)."""
    kw = dict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_offset_indeterminate=0, cen_n_quarters_fit=4, cen_mirrored=1)
    assert 'centroid-offset' not in verdict(cen_sig=2.996, cen_offset_pix=5.0, **kw)['fails']   # round(.,2) gave 3.00
    assert 'centroid-offset' not in verdict(cen_sig=8.0, cen_offset_pix=2.9996, **kw)['fails']
    assert 'centroid-offset' in verdict(cen_sig=8.0, cen_offset_pix=3.0004, **kw)['fails']      # round(.,3) gave 3.000
    assert 'snr' in verdict(snr=6.9996, snr_clip=20.0)['fails'].split()
    o = run(fake_lc(45, depth=600e-6))
    assert o['snr'] != round(o['snr'], 2) or o['cen_sig'] != round(o['cen_sig'], 2), o   # raw floats reach the verdict
    r = vp.round_row(dict(o))
    assert r['snr'] == round(o['snr'], 2) and r['cen_sig'] == round(o['cen_sig'], 2), r


def test_v24_pooled_strong_shift_warns():
    """A strong pooled (detector-frame) shift with a small offset still asks for a difference image (S5)."""
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=1, cen_sig_det=6.0, cen_offset_pix_det=0.7)
    assert 'centroid-check' in o['warn'].split() and 'centroid' not in o['fails'], o
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=1, cen_sig_det=4.0, cen_offset_pix_det=0.7)
    assert 'centroid-check' not in o['warn'].split(), o



def test_v24_pooled_rule_decides_unless_mirrored():
    """Stars whose pixel axes keep one sky orientation: the pooled detector-frame rule decides and a fail-level sky
    offset it does not confirm only warns. Planted on-target planets failed on sky offsets of 3.8-22 px at cen_sig
    3.8-8 with pooled offsets of 0.3-2.3 px (re-vet scorecard); KIC 10724621 inverted: pooled 4.2 px at 45 sigma,
    sky 1.8 sigma (passed). Mirrored stars (module 13) keep the per-quarter rule."""
    base = dict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_offset_indeterminate=0, cen_n_quarters_fit=6)
    o = verdict(cen_sig=3.93, cen_offset_pix=3.83, cen_sig_det=4.0, cen_offset_pix_det=1.49, **base)     # KIC 3858164
    assert o['pass'] == 1 and {'centroid-sky-offset', 'centroid-check'} <= set(o['warn'].split()), o
    o = verdict(cen_sig=1.84, cen_offset_pix=24.1, cen_sig_det=45.1, cen_offset_pix_det=4.2, **base)     # KIC 10724621
    assert 'centroid-offset' in o['fails'].split(), o
    o = verdict(cen_sig=3.93, cen_offset_pix=3.83, cen_sig_det=4.0, cen_offset_pix_det=1.49, cen_mirrored=1, **base)
    assert 'centroid-offset' in o['fails'].split(), o                                                  # sky rule decides
    o = verdict(cen_sig=1.84, cen_offset_pix=24.1, cen_sig_det=45.1, cen_offset_pix_det=4.2, cen_mirrored=1, **base)
    assert 'centroid-offset' not in o['fails'], o
    assert {'centroid-pooled-offset', 'centroid-check'} <= set(o['warn'].split()), o   # the v2.3 veto is not silently lost


def test_v24_mirrored_flag_from_matrices():
    """cen_mirrored is set from the quarters' matrices: one orientation (KEPLER_CD in all quarters) -> 0; a matrix
    mirrored in alternate quarters -> 1."""
    assert run(kepler_lc(51, depth=1500e-6)).get('cen_mirrored') == 0
    M = KEPLER_CD @ np.array([[1.0, 0.0], [0.0, -1.0]])
    assert run(kepler_lc(52, depth=1500e-6, cds=[KEPLER_CD, M, KEPLER_CD, M])).get('cen_mirrored') == 1


def test_v24_pooled_offset_scaled_by_crowding():
    """The pooled offset is the mission-average shift over the aperture's dip (CROWDSAP x PDC depth)."""
    true = (8.0, 0.0)
    lc = kepler_lc(53, depth=2000e-6, offset_arcsec=(0.5 * true[0], 0.5 * true[1]))   # shift as for crowd 0.5
    lc['crowd'] = np.full(lc['t'].size, 0.5)
    o = run(lc)
    assert abs(o['cen_offset_pix_det'] * 3.98 - 8.0) < 2.5, o


def test_v24_orientation_rules():
    """Orientation is judged on parity and rotation angle of the quarters holding transits; a quarter with transits
    but no WCS makes it unknown (warned); a large CROWDSAP > 1 or <= 0 never shrinks the pooled offset."""
    R = lambda deg: np.array([[math.cos(math.radians(deg)), -math.sin(math.radians(deg))],
                              [math.sin(math.radians(deg)), math.cos(math.radians(deg))]])
    assert vp._orientation([KEPLER_CD, KEPLER_CD @ R(4)]) == 0
    assert vp._orientation([KEPLER_CD, KEPLER_CD @ R(-6), KEPLER_CD @ R(6)]) == 1          # 12 degree spread
    assert vp._orientation([KEPLER_CD, 1.3 * KEPLER_CD]) == 0                              # scale is not orientation
    assert vp._orientation([KEPLER_CD, KEPLER_CD @ np.diag([1.0, -1.0])]) == 1
    lc = kepler_lc(54, depth=1500e-6)
    lc['cd11'][lc['qt'] == 2] = np.nan
    o = run(lc)
    assert o.get('cen_orient_unknown') == 1 and 'centroid-orientation-unknown' in o['warn'].split(), o
    lc = kepler_lc(55, depth=2000e-6, offset_arcsec=(14.0, 0.0)); lc['crowd'] = np.full(lc['t'].size, 1.2)
    o = run(lc)
    assert abs(o['cen_offset_pix_det'] - o['cen_offset_pix_raw']) < 1e-9, o


def test_v24_strong_tiny_shift_floor():
    """The cen_sig >= 5 warning needs more than 0.5 px: a high-SNR planet's tiny photocentre motion in a crowded
    aperture is expected (1,611 on-target warnings in the scorecard without the floor)."""
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_sig_det=12.0, cen_offset_pix_det=0.1)
    assert 'centroid-check' not in o['warn'].split(), o
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_sig_det=7.84, cen_offset_pix_det=0.80)   # KIC 9412623
    assert 'centroid-check' in o['warn'].split(), o


def test_v24_missing_data_paths():
    """Final Code Router check: a row with no fit-quarter count, or with a quarter of unknown orientation, is judged by
    the pooled rule; a strong shift whose offset cannot be measured still asks for a difference image."""
    sky_fail = dict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_offset_indeterminate=0, cen_mirrored=1,
                    cen_sig=8.0, cen_offset_pix=4.0, cen_sig_det=1.0, cen_offset_pix_det=0.2)
    assert 'centroid-offset' not in verdict(**sky_fail)['fails']                               # no count: not >= 2
    assert 'centroid-offset' in verdict(cen_n_quarters_fit=3, **sky_fail)['fails'].split()
    o = verdict(cen_n_quarters_fit=3, cen_orient_unknown=1, **sky_fail)
    assert 'centroid-offset' not in o['fails'] and 'centroid-orientation-unknown' in o['warn'].split(), o
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_sig_det=9.0, cen_offset_pix_det=float('nan'))
    assert 'centroid-check' in o['warn'].split(), o
    assert vp._cd_ok(KEPLER_CD) and not vp._cd_ok(np.array([[1.0, 1.0], [1.0, 1.0 + 1e-9]]))

def test_v24_uncalibrated_mirrored_sky_offset_warns():
    """Mirrored star, < 3 null offsets (uncalibrated): the pooled rule decides, but a fail-level sky offset the pooled
    shift does not show must still ask for a difference image (DeepSeek final check)."""
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_offset_indeterminate=0, cen_offset_uncalibrated=1,
                cen_mirrored=1, cen_n_quarters_fit=4, cen_sig=8.0, cen_offset_pix=5.0, cen_sig_det=4.0, cen_offset_pix_det=1.0)
    assert 'centroid-offset' not in o['fails'], o
    assert 'centroid-sky-offset' in o['warn'] and 'centroid-check' in o['warn'], o
    # not on an unmirrored star, where the pooled shift measures the same vector
    o = verdict(snr=20.0, snr_clip=20.0, cen_indeterminate=0, cen_offset_indeterminate=0, cen_offset_uncalibrated=1,
                cen_mirrored=0, cen_n_quarters_fit=4, cen_sig=8.0, cen_offset_pix=5.0, cen_sig_det=4.0, cen_offset_pix_det=0.4)
    assert 'centroid-sky-offset' not in o['warn'], o


def test_v24_legacy_row_centroid_still_tested():
    """A pre-2.4 row has only cen_sig / cen_offset_pix (detector frame): the centroid rule must use them, not skip."""
    o = verdict(snr=20.0, snr_clip=20.0, cen_sig=8.0, cen_offset_pix=5.0)
    assert 'centroid-offset' in o['fails'], o
    o = verdict(snr=20.0, snr_clip=20.0, cen_sig=8.0, cen_offset_pix=2.0)
    assert 'centroid-offset' not in o['fails'] and 'centroid-check' in o['warn'], o


if __name__ == '__main__':
    names = [n for n in list(globals()) if n.startswith('test_')]
    for name in names:
        globals()[name](); print('ok', name)
    assert len(names) == 32 and all(n.startswith('test_v24') for n in names), names   # every test ran (Code Router review, B1)
    print(f'{len(names)} tests ok')
