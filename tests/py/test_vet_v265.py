#!/usr/bin/env python3
"""v2.6.5 (synthetic, no network): (1) the whitened S/N fallback for fast-varying stars; (2) coverage over the star's own data."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_vet_periodic import run  # noqa: E402,F401  (sets up the import path of vet_periodic)
import vet_periodic as vp  # noqa: E402
import kr_common as kc  # noqa: E402

P, DUR_H, EP = 3.7, 3.0, 55000.9


def lc(seed, depth=0.0, waves=((0.231, 4e-3), (0.317, 3e-3), (0.274, 2e-3)), noise=1.5e-4, nq=6):
    rng = np.random.default_rng(seed)
    t = np.concatenate([55000 + 93 * q + np.arange(0, 88, vp.CAD) for q in range(nq)])
    qt = np.repeat(np.arange(nq), t.size // nq)
    pdc = 1 + noise * rng.standard_normal(t.size) + sum(a * np.sin(2 * np.pi * t / p + rng.uniform(0, 6)) for p, a in waves)
    pdc[np.abs((t - EP + 0.5 * P) % P - 0.5 * P) < 0.5 * DUR_H / 24] -= depth
    c = lambda m: m + 1e-3 * rng.standard_normal(t.size)
    return dict(t=t, pdc=pdc, sap=pdc.copy(), q=np.zeros(t.size, int), qt=qt, cx=c(500), cy=c(300))


def vet(lcd, mes=40, min_snr=7.0, **kw):
    vp.load_lc = lambda files: {k: v.copy() for k, v in lcd.items()}
    c = dict(kic='1', period_d=P, epoch_mjd=EP, duration_h=DUR_H, mes=mes); c.update(kw)
    o, _ = vp.vet(c, [], min_snr=min_snr); vp.verdict(o, 3, min_snr)
    return o


def test_v265_dip_on_pulsator_regains_snr():
    o = vet(lc(1, depth=4e-4))
    assert min(o['snr'], o['snr_clip']) < 7 and o['snr_w'] > 7 and o['snr_w_drop1'] > 7, o
    assert not {'snr', 'snr-clipped'} & set(o['fails'].split()) and 'snr-whitened' in o['warn'].split(), o


def test_v265_gates():
    d = lc(1, depth=4e-4)
    for mes in (19.9, '', None, 'nan'):                     # weak or unknown search MES: no fallback
        o = vet(d, mes=mes); assert 'snr_w' not in o and 'snr' in o['fails'].split(), (mes, o)
    assert 'snr_w' not in vet(lc(1, depth=4e-4, nq=1), period_d=30.0)          # fewer than 8 dips
    q = vet(lc(2, depth=6e-4, waves=())); assert 'snr_w' not in q and q['snr'] >= 7       # quiet star: untouched
    s = q['snr'] + 1; assert 'snr_w' in vet(lc(2, depth=6e-4, waves=()), min_snr=s)       # follows --min-snr


def test_v265_no_dip_is_calibrated():
    z = []
    for seed in range(8):
        o = vet(lc(100 + seed)); assert 'snr' in o['fails'].split(), o
        z.append(o['snr_w'])
    assert np.all(np.isfinite(z)) and np.sqrt(np.mean(np.square(z))) < 1.8 and np.max(np.abs(z)) < 5, z


def test_v265_nan_never_rescues():
    o = vet(lc(1, depth=4e-4)); o = dict(o, snr_w=np.nan); vp.verdict(o, 3, 7.0); assert 'snr' in o['fails'].split()
    old = vp.whitened_snr
    vp.whitened_snr = lambda *a: (_ for _ in ()).throw(np.linalg.LinAlgError('singular'))
    try: o = vet(lc(1, depth=4e-4)); assert 'snr' in o['fails'].split() and 'snr_w' not in o
    finally: vp.whitened_snr = old


T = dict(P=2.159093, E=54964.079629, dur=1.2); D = dict(P=2.1583541, E=54964.572836, dur=1.5)
Q17 = ['kplr000000001-2013131215648_llc.fits']


def test_v265_span():
    s = kc.star_span(Q17)
    assert kc.match(T, D) == 'period' and kc.match(T, D, s) == 'match' and kc.match(T, D, np.array(s)) == 'match'
    assert kc.star_span([]) is None and kc.match(T, D, None) == 'period'
    assert kc.match(T, dict(D, E=D['E'] + 1.0), s) == 'period'                      # wrong phase stays wrong
    assert kc.match(T, dict(D, P=2 * T['P']), s) == 'harmonic'
    a, b = kc.star_span(['kplr1-2009166043257_llc.fits'] + Q17); assert abs(a - kc.SPAN[0]) < 1 and abs(b - kc.SPAN[1]) < 1


def test_v265_lazy_span():
    n = []
    f = kc.lazy_span(1, lambda k: n.append(k) or Q17)
    assert kc.match(T, dict(D, P=9.9), f) == '' and n == []                         # no lookup unless the period agrees
    assert kc.match(T, D, f) == 'match' and kc.match(T, D, f) == 'match' and n == [1]
    bad = kc.lazy_span(1, lambda k: (_ for _ in ()).throw(OSError('offline')))
    assert kc.match(T, D, bad) == 'period'                                          # no list: the old rule, no crash


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_') and callable(v):
            v(); print('ok', k)
