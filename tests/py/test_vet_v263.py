#!/usr/bin/env python3
"""vet_periodic v2.6.3 (synthetic, no network): duration vs stellar density (research idea #1).
The longest transit a star allows at the detected period is a central (b = 0) circular transit around the ~2-sigma low
density (M - 2 sigma, R + 2 sigma, independent), times sqrt((1+e)/(1-e)) at e = 0.2 (stellar_density.t14_max);
dur_ratio = duration_h / that maximum. > 2 fails 'duration-density', > 1.5 warns, no usable star parameters warn
'density-unknown'. Rows without the new columns (older metrics, --stellar none, --kbonus) are unchanged."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
from test_vet_v26 import verdict, fails  # noqa: E402
import vet_periodic as vp  # noqa: E402
import stellar_density as sd  # noqa: E402

# a Sun-like DR25 row (R 1.0 +0.1/-0.1, M 1.0 +0.1/-0.1, dens from M/R^3)
SUN = dict(kepid='1', mass='1.0', mass_err1='0.1', mass_err2='-0.1', radius='1.0', radius_err1='0.1', radius_err2='-0.1',
           dens='1.408', dens_err1='0.3', dens_err2='-0.3', logg='4.44')


def test_v263_version():
    assert vp.VERSION >= '2.6.3'          # later versions keep the v2.6.3 density rule


def test_rho_lower_mass_radius():
    lo, rho, src = sd.rho_lower(SUN, 2.0)
    assert src == 'mass_radius' and abs(rho - 1.408) < 1e-9
    assert abs(lo - 1.408 * 0.8 / 1.2 ** 3) < 1e-9                      # M - 0.2, R + 0.2


def test_rho_lower_floors_and_fallback():
    big = dict(SUN, mass_err2='-0.9', radius_err1='5.0')                 # M - 2 sigma < 0: floored at 0.1 M; R_hi = 11
    assert abs(sd.rho_lower(big, 2.0)[0] - 1.408 * 0.1 / 11.0 ** 3) < 1e-12
    nom = dict(SUN, mass_err2='', radius_err1='')                        # no mass/radius errors: tabulated density
    lo, rho, src = sd.rho_lower(nom, 2.0)
    assert src == 'dens' and abs(lo - (1.408 - 0.6)) < 1e-9
    assert sd.rho_lower(dict(nom, dens='', dens_err2=''), 2.0) is None
    assert sd.rho_lower(dict(nom, dens='1.4', dens_err2=''), 2.0) is None   # no usable error at all


def test_t14_max_bounds_circular_central():
    d = 0.001
    t, lo, rho, src = sd.t14_max(25.0, SUN, d, 2.0, 0.2)
    assert abs(t - sd.t14_expected(25.0, lo, 0.0, d) * math.sqrt(1.2 / 0.8)) < 1e-9
    assert t > sd.t14_expected(25.0, rho, 0.0, d) > sd.t14_expected(25.0, rho, 0.6, d)
    assert sd.t14_max(25.0, dict(SUN, mass='', dens=''), d) is None


def cols(P, dur, depth=300.0, row=SUN):
    return vp.density_columns(row, P, dur, depth)


def test_density_columns_ratio_and_status():
    c = cols(25.0, 6.0)
    tmax = sd.t14_max(25.0, SUN, 300e-6)[0]
    assert c['dens_status'] == 'ok' and c['dens_src'] == 'mass_radius' and abs(c['dur_ratio'] - 6.0 / tmax) < 1e-9
    assert cols(25.0, 6.0, row=None)['dens_status'] == 'unknown'
    assert cols(25.0, 6.0, row=dict(SUN, mass='', dens=''))['dens_status'] == 'unknown'
    assert cols(25.0, float('nan'))['dens_status'] == 'unknown'
    assert cols(float('nan'), 6.0)['dens_status'] == 'unknown'
    assert cols(25.0, 6.0, depth=float('nan'))['dens_status'] == 'ok'     # missing depth: chord 1 (k = 0)


def test_verdict_fail_warn_pass_thresholds():
    for r, want_fail, want_warn in ((2.01, True, False), (1.99, False, True), (1.51, False, True), (1.49, False, False)):
        o = verdict(dens_status='ok', dur_ratio=r)
        assert ('duration-density' in o['fails'].split()) == want_fail, (r, o)
        assert ('duration-density' in o['warn'].split()) == want_warn, (r, o)
        assert o['pass'] == int(not want_fail)


def test_verdict_unknown_warns_only():
    o = verdict(dens_status='unknown')
    assert 'density-unknown' in o['warn'].split() and o['pass'] == 1 and 'duration-density' not in o['fails']


def test_verdict_without_columns_unchanged():
    o = verdict()                                                      # older rows, --stellar none, --kbonus
    assert 'duration-density' not in o['fails'] + o['warn'] and 'density-unknown' not in o['warn'] and o['pass'] == 1


def test_physical_cases():
    # a 15 h dip at 22 d around an M dwarf (R 0.6, M 0.58, small errors) is not a transit of that star; at 3 h it is fine
    mdw = dict(kepid='2', mass='0.58', mass_err1='0.06', mass_err2='-0.06', radius='0.595', radius_err1='0.06', radius_err2='-0.06')
    assert cols(22.0, 15.0, 250.0, mdw)['dur_ratio'] > 2.0 and cols(22.0, 3.0, 250.0, mdw)['dur_ratio'] < 1.0
    # a Jupiter-size transit (2 % depth) of a Sun-like star at 25 d lasts ~ 7 h: 7 h passes with margin
    assert cols(25.0, 7.0, 20000.0)['dur_ratio'] < 1.0


def test_round_row_keeps_ratio_side_of_thresholds():
    for v in (1.4996, 1.5004, 1.9996, 2.0004):
        o = {'dur_ratio': v}; vp.round_row(o)
        assert (o['dur_ratio'] >= 1.5) == (v >= 1.5) and (o['dur_ratio'] >= 2.0) == (v >= 2.0), (v, o)


def test_load_stellar_none_and_unavailable(tmp_path=None):
    assert vp.load_stellar('none') is None and vp.load_stellar(None) is None
    import tempfile
    d = tempfile.mkdtemp()
    old = sd.fetch_dr25_stellar
    sd.fetch_dr25_stellar = lambda path, **k: (_ for _ in ()).throw(RuntimeError('offline'))
    try:
        assert vp.load_stellar('auto', d) is None                      # offline: the check is off, never an error
    finally:
        sd.fetch_dr25_stellar = old
    p = os.path.join(d, 'st.csv')
    with open(p, 'w') as f:
        f.write('kepid,mass,mass_err1,mass_err2,radius,radius_err1,radius_err2,dens,dens_err1,dens_err2\n1,1.0,0.1,-0.1,1.0,0.1,-0.1,1.408,0.3,-0.3\n')
    st = vp.load_stellar(p)
    assert set(st) == {1} and cols(25.0, 6.0, row=st[1])['dens_status'] == 'ok'


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_') and callable(v):
            v(); print('ok', k)
