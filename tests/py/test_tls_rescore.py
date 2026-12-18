#!/usr/bin/env python3
"""tls_rescore / tls_threshold (synthetic, no network, no TLS run): window classes, known-signal masking shared by
candidates and controls, the overlap-based epoch match, and the false-alarm threshold / completeness checks."""
import csv, os, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import tls_rescore as tr  # noqa: E402
import tls_threshold as tt  # noqa: E402


class R:  # stand-in for a TLS result
    def __init__(self, period, T0, duration):
        self.period, self.T0, self.duration = period, T0, duration


def test_window_class_snaps_and_is_shared():
    assert tr.window_class(5 / 24) == 0.75 and tr.window_class(2 / 24) == 0.75
    assert tr.window_class(7.5 / 24) == 1.0          # 0.9375 d
    assert tr.window_class(15 / 24) == 1.875
    assert tr.window_class(12.5 / 24) == 1.5         # 1.5625 d -> 1.5
    assert {tr.window_class(h / 24) for h in range(1, 40)} <= set(tr.WINDOW_CLASSES)


KN = {'11499263': [dict(source='EB_Kirk2016', kic='11499263', period_d='46.6982', epoch_bkjd='167.36', duration_h=''),
                   dict(source='KOI', kic='11499263', period_d='10.0', epoch_bkjd='140.0', duration_h='3.0')],
      '5': [dict(source='EB_Kirk2016', kic='5', period_d='3.0', epoch_bkjd='', duration_h='')]}


def test_known_others_masks_everything_but_own_signal():
    s = tr.known_others(11499263, KN)                      # control: no own signal, the EB is masked (default duration)
    assert s.count('|') == 1 and '46.698200/' in s and f'/{tr.EB_DEFAULT_DUR_H:.3f}' in s
    assert abs(float(s.split('|')[0].split('/')[1]) - (167.36 + tr.BKJD_TO_MJD)) < 1e-6
    s2 = tr.known_others(11499263, KN, own_period=20.0)    # candidate at 2x the KOI period: that alias is not masked
    assert '10.000000' not in s2 and '46.698200' in s2
    assert tr.known_others(11499263, KN, own_period=46.6982) .count('|') == 0
    assert tr.known_others(99, KN) == ''
    assert tr.known_unmaskable(5, KN) == 1 and tr.known_others(5, KN) == ''


def test_epoch_match_is_overlap_based():
    d5 = 5 / 24
    assert tr.match(R(10.0, 100.0, d5), 10.0, 100.0, d5) == (1, 1)
    assert tr.match(R(10.0, 100.0 + 0.49 * d5, d5), 10.0, 100.0, d5)[1] == 1      # 51 % overlap: ok
    assert tr.match(R(10.0, 100.0 + 0.6 * d5, d5), 10.0, 100.0, d5)[1] == 0       # 40 % overlap: no
    # the old rule (max(duration, 2 h) from centre) accepted an offset of one full duration: no overlap now
    assert tr.match(R(10.0, 100.0 + d5, d5), 10.0, 100.0, d5)[1] == 0
    # short period: a 1.5 h box whose centre is 2 h off passed the old 2 h tolerance, now no overlap
    assert tr.match(R(1.0, 50.0 + 2 / 24, 1.5 / 24), 1.0, 50.0, 1.5 / 24)[1] == 0
    # wrap-around of the phase
    assert tr.match(R(10.0, 100.0 + 10.0 * 3 - 0.01, d5), 10.0, 100.0, d5)[1] == 1
    # wrong period: no match at all; period match without epoch match keeps pm
    assert tr.match(R(10.1, 100.0, d5), 10.0, 100.0, d5) == (0, 0)
    assert tr.match(R(10.0, 103.0, d5), 10.0, 100.0, d5) == (1, 0)
    # centres more than 10 % of the period apart never match, even if both boxes are wide
    assert tr.match(R(1.0, 100.3, 0.9), 1.0, 100.0, 0.9)[1] == 0
    assert tr.match(R(10.0, 100.0, d5), float('nan'), 100.0, d5) == ('', '')


def _row(kic, w, search, sde, variant='inv', P='', pm='', em=''):
    return dict(kic=str(kic), label='', variant=variant, search=search, period_d=P, sde=str(sde), detrend_window_d=str(w),
                period_match=pm, epoch_match=em, error='')


def _controls(n, w, rng, scale=1.0):
    rows = []
    for k in range(n):
        rows.append(_row(k + 1, w, 'window', rng.exponential(scale) + 5))
        rows.append(_row(k + 1, w, 'blind', rng.exponential(scale) + 8))
    return rows


def test_threshold_is_the_1_in_100_quantile():
    s = np.arange(1000, dtype=float)                       # S = 0..999
    t, lo, hi = tt.threshold(s, 0.01)
    assert t == 989.0 and tt.false_alarm_fraction(s, t) == 0.010   # 10 of 1,000 exceed
    assert lo <= t <= hi
    assert tt.false_alarm_fraction(s, tt.threshold(s, 0.05)[0]) <= 0.05


def test_star_is_false_alarm_if_any_search_exceeds():
    rows = [_row(1, 0.75, 'window', 3), _row(1, 0.75, 'blind', 30),   # blind only
            _row(2, 0.75, 'window', 30), _row(2, 0.75, 'blind', 3)]  # window only
    kics = [1, 2]
    st = tt.control_stats(rows, kics, 2, (0.75,))
    assert st[0.75] == {'1': 30.0, '2': 30.0}


def test_incomplete_controls_are_rejected():
    rng = np.random.default_rng(1)
    rows = _controls(10, 0.75, rng)
    kics = list(range(1, 11))
    assert len(tt.control_stats(rows, kics, 10, (0.75,))[0.75]) == 10
    for bad, why in [(rows[:-1], 'missing search'), (rows + [dict(rows[0])], 'duplicate'),
                     (rows[:-2], 'missing star')]:
        try:
            tt.control_stats(bad, kics, 10, (0.75,)); assert False, why
        except tt.Incomplete:
            pass
    e = [dict(r) for r in rows]; e[3]['error'] = 'tls: boom'
    try:
        tt.control_stats(e, kics, 10, (0.75,)); assert False
    except tt.Incomplete:
        pass
    try:
        tt.control_stats(rows, kics, 10, (0.75, 1.0)); assert False  # a whole window class missing
    except tt.Incomplete:
        pass
    try:
        tt.control_stats(rows, kics, 1000, (0.75,)); assert False     # wrong control count
    except tt.Incomplete:
        pass


def test_candidates_dedupe_to_stars_and_use_own_class_threshold():
    thr = {0.75: 15.0, 1.875: 25.0}
    rows = [_row(7, 0.75, 'window', 11, 'real', '41.0', '1', '1'), _row(7, 0.75, 'blind', 18, 'real', '41.0', '1', '1'),
            _row(7, 0.75, 'blind', 6, 'inv', '41.0'), _row(7, 0.75, 'window', 5, 'inv', '41.0'),
            _row(7, 0.75, 'blind', 20, 'real', '41.1', '1', '0'),             # second row of the star: no epoch match
            _row(8, 1.875, 'blind', 20, 'real', '9.0', '1', '1'),             # 20 < 25: does not clear in its class
            _row(9, 0.75, 'window', 30, 'real', '300.0', '1', '1'),           # P > 100: window search only
            _row(9, 0.75, 'blind', 99, 'real', '300.0', '0', '0'),            # blind does not count for P > 100
            _row(10, 0.75, 'blind', 40, 'real', '12.0', '1', '0')]            # period but not epoch: no
    v = tt.candidate_verdicts(rows, thr)
    assert set(v) == {'7', '8', '9', '10'}
    assert v['7']['clears'] and v['7']['n_rows'] == 2 and not v['7']['inv_exceeds']
    assert not v['8']['clears'] and v['9']['clears'] and not v['10']['clears']
    assert v['7']['best_row'] == '41.0:blind'


def test_untestable_candidate_rows_do_not_clear_and_untestable_controls_are_refused():
    r = _row(5, 0.75, 'window', '', 'real', '0.567', '', '')
    r['note'] = 'untestable: window below'
    rows = [r, _row(6, 0.75, 'blind', 50, 'real', '5.0', '1', '1')]
    v = tt.candidate_verdicts(rows, {0.75: 15.0})
    assert not v['5']['clears'] and v['5']['untestable'] == 1 and v['6']['clears']
    c = _controls(10, 0.75, np.random.default_rng(2)); c[0]['sde'] = ''
    try:
        tt.control_stats(c, list(range(1, 11)), 10, (0.75,)); assert False
    except tt.Incomplete:
        pass


def test_cli_end_to_end_and_refusal():
    rng = np.random.default_rng(3)
    with tempfile.TemporaryDirectory() as d:
        kics = list(range(1, 1001))
        with open(os.path.join(d, 'controls.csv'), 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['kic', 'label']); [w.writerow([k, 'control']) for k in kics]
        keys = ['kic', 'label', 'variant', 'search', 'period_d', 'sde', 'detrend_window_d', 'period_match', 'epoch_match', 'error']
        for w_ in tr.WINDOW_CLASSES:
            with open(os.path.join(d, f'ctrl_w{w_:g}_0.csv'), 'w', newline='') as fh:
                wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader()
                for r in _controls(1000, w_, rng, scale=w_):
                    wr.writerow({k: r.get(k, '') for k in keys})
        argv = ['--controls', os.path.join(d, 'ctrl_w*.csv'), '--controls-list', os.path.join(d, 'controls.csv'),
                '--summary-out', os.path.join(d, 's.json')]
        sys.argv = ['x'] + argv
        assert tt.main() == 0
        # drop one control row of one class: the report is refused
        p = os.path.join(d, 'ctrl_w1_0.csv'); lines = open(p).read().splitlines()
        open(p, 'w').write('\n'.join(lines[:-1]) + '\n')
        assert tt.main() == 1


if __name__ == '__main__':
    for n, f in sorted(globals().items()):
        if n.startswith('test_'):
            f(); print('ok', n)
