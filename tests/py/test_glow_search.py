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


if __name__ == '__main__':
    test_beer_roundtrip()
    test_detrend_keeps_10d()
    test_beer_injection()
    test_beer_with_transit_mask()
    test_spots_rejected()
    test_noise_only()
    test_pure_sinusoid_rejected()
    print('all glow_search tests passed')
