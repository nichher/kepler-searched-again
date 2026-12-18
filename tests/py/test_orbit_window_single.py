import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools', 'analysis'))
import orbit_window_single as ows


def _o(P):
    return dict(period=P, period_error=0.0, t_periastron_bkjd=3000.0, t_periastron_error=1.0,
                eccentricity=0.1, arg_periastron=30.0, arg_periastron_error=1.0)


def test_short_period_covers_whole_window():
    c = ows.conjunctions(_o(50.0))
    for lab in 'AB':
        ts = [t for l, t, s in c if l == lab]
        assert len(ts) >= 29 and all(100 < t < 1620 for t in ts)


def test_long_period_unchanged():
    c = ows.conjunctions(_o(1816.0))
    assert 1 <= len(c) <= 2
