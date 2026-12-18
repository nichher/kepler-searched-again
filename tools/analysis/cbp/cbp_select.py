"""One event selector for every consumer of cbp_search.py events (cbp_group, cbp_qats, cbp_injrec,
cbp_known_check), so candidates, injection recovery and the known-planet check count the same events.

A clean event:
  * is >= MIN_GAP_D (0.25 d) from a data gap,
  * has |depth| <= MAX_DEPTH (deeper dips are eclipses, not planets),
  * has >= MIN_COVER of its box covered by data,
  * was found by >= MIN_NDETREND of the detrendings (n_detrend),
  * does not overlap a padded eclipse window (in_pad == 0),
  * does not overlap a strong shared-glitch interval (in_strong_glitch; v3).
Event files without the n_detrend or in_pad columns (pre-v2 runs) fail the selector: they cannot show that
the event passes those tests.

The scripts run as `python3 -I script.py`, which leaves the script's directory off sys.path, so consumers load
this file by path:
    _sp = importlib.util.spec_from_file_location('cbp_select', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cbp_select.py'))
    SEL = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(SEL)"""

import os as _os
MIN_GAP_D = float(_os.environ.get('CBP_SEL_GAP', 0.25))        # v3 (was 0.3): the flipped-control event density per 0.1 d of gap distance is elevated (2-4x)
                        # below 0.25 d and flat from 0.25 d out (full4: SNR>=7 flips 234/94/63/43 per 0.1 d at 0.2-0.25/
                        # 0.25-0.3/0.3-0.4/0.4-0.5 d); Kepler-1647 B2 sits at 0.30 d
MAX_DEPTH = 5e4          # ppm
MIN_COVER = 0.75
MIN_NDETREND = 2


GLITCH_STRENGTH = float(_os.environ.get('CBP_SEL_GSTR', 3.0))
_GL = []


def _glitch_iv():
    """(start, end, n_stars / background) of data/cbp/glitch_intervals.csv (path relative to this file)."""
    if not _GL:
        import csv
        p = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', '..', 'data', 'cbp', 'glitch_intervals.csv')
        _GL.append([(float(r['start_bkjd']), float(r['end_bkjd']), int(r['n_stars']) / float(r['background']))
                    for r in csv.DictReader(open(p))] if _os.path.exists(p) else [])
    return _GL[0]


def in_strong_glitch(e):
    """v3: the search keeps the shared-glitch intervals (it masks only their 'active' cadences); events whose box
    overlaps an interval with n_stars / background >= GLITCH_STRENGTH are dropped here. full5: such intervals (185 d)
    carry 5x the flipped false-alarm rate per day of the rest (SNR >= 10), weaker ones (22 d) 2-3x."""
    if str(e.get('in_glitch', '0')) in ('0', '', '0.0'):
        return False
    t, hw = float(e['t']), float(e['dur_h']) / 48.0
    return any(r >= GLITCH_STRENGTH for a, b, r in _glitch_iv() if a < t + hw and b > t - hw)


def _num(e, k):
    v = e.get(k)
    if v is None or v == '':
        return None
    return float(v)


def clean_event(e):
    nd, ip = _num(e, 'n_detrend'), _num(e, 'in_pad')
    if nd is None or ip is None:
        return False
    return (float(e['gap_dist_d']) >= MIN_GAP_D and abs(float(e['depth_ppm'])) <= MAX_DEPTH
            and float(e['cover']) >= MIN_COVER and int(nd) >= MIN_NDETREND and not int(ip) and not in_strong_glitch(e))


def thresholds(path_or_value):
    """Duration-binned single-event thresholds: cbp_group.py's OUT_thr.json, or one number for all durations.
    Returns thr_of(dur_h)."""
    import json
    if isinstance(path_or_value, str) and path_or_value.endswith('.json'):
        tj = json.load(open(path_or_value))
        bins, thr = tj['bins'], tj['thr']

        def thr_of(d):
            return next(t for (lo, hi), t in zip(bins, thr) if lo <= d < hi)
        return thr_of
    v = float(path_or_value)
    return lambda d: v


def above(e, thr_of):
    return float(e['snr']) >= thr_of(float(e['dur_h']))

