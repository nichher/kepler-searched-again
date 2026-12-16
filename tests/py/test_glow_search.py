#!/usr/bin/env python3
"""Synthetic checks of tools/analysis/glow_search.py (no network, no FITS):
  1. BEER decomposition round trip (blind and with a known phase zero).
  2. The per-segment Legendre detrending keeps a 10-d sinusoid (amplitude within 5 %; 3.4 % lost here).
  3. An injected BEER signal (P = 2.37 d; A_refl 40, A_beam 8, A_ellip 15 ppm; 120 ppm white noise per
     cadence, quarter offsets and slow trends) is recovered at the right period with amplitudes within 4 sigma
     and passes every discriminator.
  4. The same signal with a known transit/occultation mask at its period (aliases at n/d of the frequency) is
     still recovered at P, not at an alias.
  5. A spot-like signal (spots born at random longitudes, 40-d lifetimes, P_rot 3.1 d with a P_rot/2
     harmonic, 400 ppm) is rejected.
  6. White noise alone gives no passing candidate.
  7. A pure sinusoid (a coherent pulsation) is rejected as one-harmonic.
Review fixes (research/glow-search, MAI-2 review):
  8. BEER errors: the propagated errors (full covariance, blind phase zero) match a Monte Carlo of the
     coefficients; the old mean-variance error underestimated the beaming error under a strong reflection.
  9. Least squares: ill-conditioned designs go to SVD (same answer as lstsq), degenerate ones give NaN.
 10. A period at the grid's end (P = pmin = 0.5 d) is found at 0.5 d (the end is a maximum too).
 11. An independent sinusoid at 4/3 of a BEER frequency is kept, not merged into the BEER family.
 12. A weaker independent BEER signal next to a strong, transit-masked one (aliases fill many raw maxima) is found.
 13. The joint trend+harmonic fit keeps a 10-d sinusoid's amplitude (the detrended residual loses ~3 %).
 14. A coherent fundamental with a drifting P/2 term fails incoherent (the other harmonic is checked too).
 15. Null light curves (roll) of a coherent BEER star lose its z; fap_from_nulls/fap_lookup are monotone and
     match an exponential tail; a FAP table turns `weak` into fap > fap_max.
Run: python3 tests/py/test_glow_search.py"""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import glow_search as gs  # noqa: E402

HDR = {'TEFF': 5800.0, 'LOGG': 4.438, 'RADIUS': 1.0, 'KEPMAG': 12.0}


def kepler_times(seed=1, years=4.0):
    """Long-cadence times in 16 quarters of ~89 d with ~4-d gaps between them and a few 1-d gaps inside."""
    rng = np.random.default_rng(seed)
    t, q = [], []
    t0 = 131.5
    for k in range(16):
        tt = np.arange(t0, t0 + 89.0, gs.CAD)
        g = rng.uniform(t0 + 10, t0 + 80)
        keep = ~((tt > g) & (tt < g + 1.0))
        t.append(tt[keep]); q.append(np.full(keep.sum(), k + 1))
        t0 += 93.0
    return np.concatenate(t), np.concatenate(q)


def beer(t, P, t0, Ar, Ab, Ae):
    ph = 2 * np.pi * (t - t0) / P
    return 1e-6 * (-Ar * np.cos(ph) + Ab * np.sin(ph) - Ae * np.cos(2 * ph))


def systematics(t, q, rng):
    """Per-quarter offset and slow polynomial drift (what PDC leaves): 300 ppm over a quarter."""
    y = np.zeros_like(t)
    for k in np.unique(q):
        i = q == k
        x = (t[i] - t[i].min()) / 89.0
        y[i] = 1e-4 * rng.normal() + 3e-4 * (rng.normal() * x + rng.normal() * x ** 2)
    return y


def run(t, q, y, ephems=(), top=3):
    return gs.analyse(1, dict(t=t, y=y, q=q, hdr=HDR), ephems, top=top)


def test_beer_roundtrip():
    for phi0 in (0.3, 2.0, -1.2):
        Ar, Ab, Ae = 40e-6, 8e-6, 15e-6
        c, s, c2, s2 = math.cos(phi0), math.sin(phi0), math.cos(2 * phi0), math.sin(2 * phi0)
        a1, b1 = -Ar * c - Ab * s, -Ar * s + Ab * c
        a2, b2 = -Ae * c2, -Ae * s2
        r = gs.beer_from_coeffs(a1, b1, a2, b2, phi0)
        assert np.allclose(r[:3], (Ar, Ab, Ae)), r
        rb = gs.beer_from_coeffs(a1, b1, a2, b2)
        assert np.allclose(rb[:3], (Ar, Ab, Ae)), rb
    print('ok beer roundtrip')


def test_detrend_keeps_10d():
    t, q = kepler_times(2)
    y = 100e-6 * np.sin(2 * np.pi * t / 10.0)
    r, k = gs.detrend(t, y, gs.segments(t, q))
    c, _, _ = gs.harmonic_fit(t[k], r[k], np.full(k.sum(), 1e-4), 10.0, (1,))
    amp = math.hypot(c[1], c[2]) * 1e6
    assert abs(amp / 100 - 1) < 0.05, amp
    print(f'ok detrend: 10-d sinusoid kept at {amp:.1f} of 100 ppm')


def check_beer(rows, P, Ar, Ab, Ae, label):
    r0 = rows[0]
    assert abs(r0['period_d'] / P - 1) < 1e-3, (label, r0['period_d'])
    for k, v, e in (('A_refl_ppm', Ar, 'e_refl'), ('A_beam_ppm', Ab, 'e_beam'), ('A_ellip_ppm', Ae, 'e_ellip')):
        assert abs(r0[k] - v) < 4 * r0[e] + 1.0, (label, k, r0[k], v, r0[e])
    assert r0['pass'] == 1, (label, r0['fails'])
    print(f"ok {label}: P {r0['period_d']:.5f} z {r0['z']:.0f} Ar {r0['A_refl_ppm']:.1f} Ab {r0['A_beam_ppm']:.1f} "
          f"Ae {r0['A_ellip_ppm']:.1f} (+-{r0['e_refl']:.1f}/{r0['e_ellip']:.1f}) coh {r0['coh_chi2r']:.2f}")


def test_beer_injection():
    rng = np.random.default_rng(3)
    t, q = kepler_times(3)
    P, T0 = 2.37, 140.123
    y = beer(t, P, T0, 40, 8, 15) + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size)
    check_beer(run(t, q, y), P, 40, 8, 15, 'BEER injection')


def test_beer_with_transit_mask():
    rng = np.random.default_rng(4)
    t, q = kepler_times(4)
    P, T0 = 1.83, 132.4
    y = beer(t, P, T0, 45, 6, 25) + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size)
    rows = run(t, q, y, ephems=[(P, T0, 3.5)])
    check_beer(rows, P, 45, 6, 25, 'BEER + transit mask')


def spot_signal(t, rng, prot=3.1, amp=400e-6, life=40.0, rate=0.08):
    """Spots appear at random times (Poisson, rate per day) and longitudes, grow and decay as Gaussians of
    width `life`; each spot gives a fundamental and a weaker first harmonic. Differential rotation: each spot's
    period differs from prot by up to +-2 %."""
    y = np.zeros_like(t)
    tmin, tmax = t.min() - 3 * life, t.max() + 3 * life
    n = rng.poisson(rate * (tmax - tmin))
    for _ in range(n):
        tb = rng.uniform(tmin, tmax); ph = rng.uniform(0, 2 * np.pi)
        p = prot * (1 + rng.uniform(-0.02, 0.02)); a = amp * rng.uniform(0.3, 1.0)
        env = np.exp(-0.5 * ((t - tb) / life) ** 2)
        w = 2 * np.pi * (t - tb) / p
        y += a * env * (np.cos(w + ph) + 0.35 * np.cos(2 * (w + ph) + 0.5))
    return y


def test_spots_rejected():
    for seed in (5, 6, 7):
        rng = np.random.default_rng(seed)
        t, q = kepler_times(seed)
        y = spot_signal(t, rng) + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size)
        rows = run(t, q, y)
        assert rows and rows[0]['z'] > 30, 'spot signal should be strong'
        passed = [r for r in rows if r['pass']]
        assert not passed, [(r['period_d'], r['z'], r['fails']) for r in rows]
        print(f"ok spots seed {seed}: top P {rows[0]['period_d']:.3f} z {rows[0]['z']:.0f} rejected: "
              f"{rows[0]['fails']} (coh chi2r {rows[0]['coh_chi2r']:.1f}, phase std {rows[0]['coh_phase_deg']:.0f} deg)")


def test_noise_only():
    rng = np.random.default_rng(8)
    t, q = kepler_times(8)
    y = systematics(t, q, rng) + rng.normal(0, 120e-6, t.size)
    rows = run(t, q, y)
    assert not any(r['pass'] for r in rows), [(r['period_d'], r['z'], r['fails']) for r in rows]
    print(f"ok noise only: best z {max(r['z'] for r in rows):.1f}, nothing passes")


def test_pure_sinusoid_rejected():
    rng = np.random.default_rng(9)
    t, q = kepler_times(9)
    y = 30e-6 * np.sin(2 * np.pi * t / 1.27 + 0.4) + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size)
    rows = run(t, q, y)
    assert rows[0]['z'] > 30
    assert not any(r['pass'] for r in rows), [(r['period_d'], r['z'], r['fails']) for r in rows]
    print(f"ok pure sinusoid: P {rows[0]['period_d']:.4f} rejected: {rows[0]['fails']}")


def test_beer_errors_mc():
    rng = np.random.default_rng(20)
    Ar, Ab, Ae, phi0 = 60e-6, 5e-6, 12e-6, 0.7
    c, s_, c2, s2 = math.cos(phi0), math.sin(phi0), math.cos(2 * phi0), math.sin(2 * phi0)
    x0 = np.array([-Ar * c - Ab * s_, -Ar * s_ + Ab * c, -Ae * c2, -Ae * s2])
    sig = 2e-6
    cov = np.diag([sig ** 2] * 4)
    cov[0, 2] = cov[2, 0] = 0.3 * sig ** 2                    # some cross-harmonic covariance
    e = gs.beer_errors(x0, cov, 1.0)
    X = rng.multivariate_normal(x0, cov, 20000)
    R = np.array([gs.beer_from_coeffs(*x)[:3] for x in X])
    AeL = R[:, 2] + gs.LAMBERT_H2 * np.maximum(R[:, 0], 0)
    mc = np.r_[R.std(0), AeL.std()]
    assert np.allclose(e, mc, rtol=0.12), (e, mc)
    old = math.sqrt(0.5 * (cov[0, 0] + cov[1, 1]))
    assert mc[1] > 1.4 * old, (mc[1], old)                    # phase-zero term: beaming error was too small
    print(f"ok BEER errors: e_beam {e[1]*1e6:.2f} (MC {mc[1]*1e6:.2f}, old {old*1e6:.2f}), "
          f"e_ellip_lambert {e[3]*1e6:.2f} (MC {mc[3]*1e6:.2f}) ppm")


def test_solve_ls_conditioning():
    rng = np.random.default_rng(21)
    A = rng.normal(size=(500, 4)); A[:, 3] = A[:, 2] + 1e-5 * rng.normal(size=500)
    b = A @ np.array([1.0, 2.0, 3.0, 4.0]) + 1e-3 * rng.normal(size=500)
    c, cov = gs.solve_ls(A, b)
    ref = np.linalg.lstsq(A, b, rcond=None)[0]
    assert np.allclose(c, ref, rtol=1e-6, atol=1e-6) and np.all(np.isfinite(cov)), (c, ref)
    A[:, 3] = A[:, 2]
    c, cov = gs.solve_ls(A, b)
    assert np.all(np.isnan(c)) and np.all(np.isnan(cov))
    t = np.linspace(0, 1, 50)                                 # a period far longer than the data: degenerate
    c, cov, dc = gs.harmonic_fit(t, np.zeros(50), np.ones(50), 1e7, (1, 2))
    assert np.all(np.isnan(c)), c
    print('ok solve_ls: SVD on poor conditioning, NaN when degenerate')


def test_endpoint_period():
    rng = np.random.default_rng(11)
    t, q = kepler_times(11)
    y = beer(t, 0.5, 140.0, 40, 5, 15) + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size)
    assert gs.local_maxima(np.arange(5.0), np.arange(5.0), 1) == [4]
    rows = run(t, q, y)
    assert abs(rows[0]['period_d'] / 0.5 - 1) < 1e-3 and rows[0]['pass'] == 1, (rows[0]['period_d'], rows[0]['fails'])
    print(f"ok endpoint: P {rows[0]['period_d']:.5f} (grid end 0.5 d) z {rows[0]['z']:.0f} passes")


def test_family_keeps_independent():
    rng = np.random.default_rng(12)
    t, q = kepler_times(12)
    P = 2.37
    y = (beer(t, P, 140.1, 40, 8, 15) + 25e-6 * np.sin(2 * np.pi * t / (P * 3 / 4) + 0.3)
         + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size))
    rows = run(t, q, y)
    ps = [r['period_d'] for r in rows]
    assert abs(ps[0] / P - 1) < 1e-3 and rows[0]['pass'] == 1, (ps, rows[0]['fails'])
    # the 1.7775-d sinusoid (4/3 of the BEER frequency) is reported, as itself or as its 2x "ellipsoidal" period
    assert any(abs(p / (P * 3 / 4) - 1) < 2e-3 or abs(p / (P * 3 / 2) - 1) < 2e-3 for p in ps[1:]), ps
    print(f'ok family: BEER {ps[0]:.4f} d and the independent 4:3 signal both reported {ps}')


def test_weak_signal_beside_masked_strong():
    rng = np.random.default_rng(13)
    t, q = kepler_times(13)
    y = (beer(t, 1.83, 132.4, 300, 30, 150) + beer(t, 4.913, 133.0, 25, 3, 10) + systematics(t, q, rng)
         + rng.normal(0, 120e-6, t.size))
    rows = run(t, q, y, ephems=[(1.83, 132.4, 3.5)])
    ps = [r['period_d'] for r in rows]
    assert abs(ps[0] / 1.83 - 1) < 1e-3, ps
    assert any(abs(p / 4.913 - 1) < 2e-3 for p in ps), ps
    print(f'ok raw maxima: weak 4.913-d signal found beside the masked 1.83-d one {ps}')


def test_joint_fit_keeps_10d():
    t, q = kepler_times(2)
    rng = np.random.default_rng(22)
    y = 100e-6 * np.sin(2 * np.pi * t / 10.0) + systematics(t, q, rng) + rng.normal(0, 50e-6, t.size)
    seg = gs.segments(t, q)
    r, k = gs.detrend(t, y, seg)
    dy = np.full(k.sum(), 50e-6)
    c, cov, _ = gs.joint_fit(t[k], y[k], dy, seg[k], 10.0, (1,))
    amp = math.hypot(c[1], c[2]) * 1e6
    cr, covr, _ = gs.harmonic_fit(t[k], r[k], dy, 10.0, (1,))
    ampr = math.hypot(cr[1], cr[2]) * 1e6
    e_j, e_r = math.sqrt(cov[1, 1]), math.sqrt(covr[1, 1])
    assert abs(amp - 100) < 3 * e_j * 1e6 + 0.5 and ampr < amp and e_j >= e_r, (amp, ampr, e_j, e_r)
    print(f'ok joint fit: 10-d amplitude {amp:.1f} (residual fit {ampr:.1f}) of 100 ppm, error {e_j*1e6:.2f} '
          f'vs {e_r*1e6:.2f} ppm')


def test_other_harmonic_incoherent():
    rng = np.random.default_rng(23)
    t, q = kepler_times(23)
    P = 2.9
    ph = 2 * np.pi * t / P
    drift = 2 * np.pi * rng.random(17)[q]                      # P/2 term phase redrawn every quarter
    y = (1e-6 * (-60 * np.cos(ph) + 3 * np.sin(ph)) - 20e-6 * np.cos(2 * ph + drift)
         + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size))
    rows = run(t, q, y)
    r0 = rows[0]
    assert abs(r0['period_d'] / P - 1) < 1e-3, r0['period_d']
    assert r0['coh_chi2r'] < 3 and 'incoherent' in r0['fails'], (r0['coh_chi2r'], r0['coh_chi2r_o'], r0['fails'])
    print(f"ok other harmonic: fundamental coherent (chi2r {r0['coh_chi2r']:.2f}), P/2 term not "
          f"(chi2r {r0['coh_chi2r_o']:.1f}): {r0['fails']}")


def test_nulls_and_fap():
    rng = np.random.default_rng(24)
    t, q = kepler_times(24)
    y = beer(t, 2.37, 140.1, 40, 8, 15) + systematics(t, q, rng) + rng.normal(0, 120e-6, t.size)
    lc = dict(t=t, y=y, q=q, hdr=HDR)
    z0 = gs.analyse(1, lc)[0]['z']
    nl = gs.null_lc(lc, (), 'roll', np.random.default_rng(1))
    zn, zp = gs.null_stats(gs.analyse(1, nl))
    assert zn < 0.3 * z0, (zn, z0)
    sh = gs.null_lc(lc, (), 'shuffle', np.random.default_rng(2))
    zs, _ = gs.null_stats(gs.analyse(1, sh))
    assert zs < 60, zs
    ph = gs.null_lc(lc, (), 'phase', np.random.default_rng(3))
    assert ph['y'].size == lc['y'].size and np.isfinite(ph['y']).all()
    # FAP from nulls: exponential sample, the fitted tail must follow it
    v = 10 + rng.exponential(4.0, 5000)
    zg = np.array([12.0, 20.0, 30.0, 50.0])
    fap = gs.fap_from_nulls(v, zg)
    true = np.exp(-(zg - 10) / 4.0)
    assert np.all(np.diff(fap) <= 0) and np.allclose(np.log(fap[1:]), np.log(true[1:]), atol=0.35), (fap, true)
    tab = (zg, fap, fap)
    f30 = gs.fap_lookup(tab, 30.0)[0]
    assert abs(f30 / fap[2] - 1) < 1e-6
    o = dict(z=40.0, fap=0.5); gs.verdict(o)
    assert 'weak' in o['fails']
    o = dict(z=10.0, fap=1e-5); gs.verdict(o)
    assert 'weak' not in o['fails']
    print(f'ok nulls: BEER z {z0:.0f} -> roll null {zn:.0f}, shuffle null {zs:.0f}; FAP tail fit '
          f'{fap[3]:.2e} vs {true[3]:.2e} at z 50')


if __name__ == '__main__':
    test_beer_roundtrip()
    test_detrend_keeps_10d()
    test_beer_injection()
    test_beer_with_transit_mask()
    test_spots_rejected()
    test_noise_only()
    test_pure_sinusoid_rejected()
    test_beer_errors_mc()
    test_solve_ls_conditioning()
    test_endpoint_period()
    test_family_keeps_independent()
    test_weak_signal_beside_masked_strong()
    test_joint_fit_keeps_10d()
    test_other_harmonic_incoherent()
    test_nulls_and_fap()
    print('all glow_search tests passed')
