#!/usr/bin/env python3
"""vet_periodic.py --siblings: a candidate is vetted with its own star's EARLIER search passes cut out (as the search
masked them before it found the candidate). Without --siblings, or for a row with no earlier pass, nothing changes.
Synthetic light curves, no network."""
import csv, math, os, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'tools', 'analysis'))
import vet_periodic as vp  # noqa: E402
from test_vet_periodic import fake_lc  # noqa: E402

COLS = ['kic', 'pass', 'mes', 'period_d', 'epoch_mjd', 'duration_h', 'class']


def write_csv(path, rows, cols=COLS):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(cols); w.writerows(rows)


def same(a, b):
    """dicts equal, NaN == NaN"""
    if a.keys() != b.keys():
        return False
    for k in a:
        x, y = a[k], b[k]
        if isinstance(x, float) and isinstance(y, float) and math.isnan(x) and math.isnan(y):
            continue
        if x != y:
            return False
    return True


def test_load_and_select():
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 's.csv')
        write_csv(p, [[7, 1, 30, 3.1, 55001.0, 4.0, 'new'], [7, 2, 12, 5.0, 55000.3, 3.0, 'new'],
                      [7, 3, 8, 11.0, 55002.0, 6.0, 'systematic'], [7, 1, 30, 3.1, 55001.0, 4.0, 'new'],   # duplicate
                      [8, 1, 40, 2.0, 55000.5, 2.0, 'new'], [7, '', 9, 9.0, 55000.0, 2.0, 'new'],         # no pass
                      [7, 1, 9, 'nan', 55000.0, 2.0, 'new'], [7, 1, 9, 4.0, 55000.0, 0, 'new']])         # bad ephemerides
        s = vp.load_siblings(p)
        assert sorted(s) == ['7', '8'] and len(s['7']) == 4, s
        assert vp.sibling_others(s, dict(kic='7', **{'pass': '1'})) == ()
        assert vp.sibling_others(s, dict(kic='7', **{'pass': '2'})) == ((3.1, 55001.0, 4.0 / 24),)
        assert vp.sibling_others(s, dict(kic='7', **{'pass': '3'})) == ((3.1, 55001.0, 4.0 / 24), (5.0, 55000.3, 3.0 / 24))
        assert vp.sibling_others(s, dict(kic='7')) == ()                    # no pass column: nothing
        assert vp.sibling_others(s, dict(kic='9', **{'pass': '2'})) == ()   # another star
        assert vp.sibling_others(s, dict(kic='007', **{'pass': '2'})) == ((3.1, 55001.0, 4.0 / 24),)   # KIC as int


def run(lc, others):
    vp.load_lc = lambda files: {k: v.copy() for k, v in lc.items()}
    out, _ = vp.vet(dict(kic='1', period_d=5.0, epoch_mjd=55000.3, duration_h=3.0), [], others)
    vp.verdict(out, 3)
    return out


def test_earlier_pass_masked():
    # pass 1 found a deeper planet (3.1 d, 1500 ppm); the 400 ppm candidate (pass 2) is vetted without its transits
    lc = fake_lc(4, other=(3.1, 55001.0, 4.0, 1500e-6))
    sib = {'1': [(1, 3.1, 55001.0, 4.0 / 24), (2, 5.0, 55000.3, 3.0 / 24)]}
    o = run(lc, vp.sibling_others(sib, {'kic': '1', 'pass': '2'}))
    assert o['n_other'] == 1 and o['n_masked_other'] > 0, o
    assert o['pass'] == 1 and abs(o['depth_ppm'] - 400) < 60, o


def test_first_pass_unchanged():
    # the pass-1 row gets no siblings, so its metrics are bit-identical to a run without --siblings
    lc = fake_lc(5, other=(3.1, 55001.0, 4.0, 1500e-6))
    sib = {'1': [(1, 5.0, 55000.3, 3.0 / 24), (2, 3.1, 55001.0, 4.0 / 24)]}
    assert same(run(lc, vp.sibling_others(sib, {'kic': '1', 'pass': '1'})), run(lc, ()))


def cli(d, extra, lc):
    """vet_periodic.main() on one candidate row with fetch/load_lc stubbed; returns the metrics rows"""
    rows = os.path.join(d, 'rows.csv'); out = os.path.join(d, 'out' + str(len(extra)))
    write_csv(rows, [[1, 2, 12, 5.0, 55000.3, 3.0, 'new']])
    vp.fetch = lambda kic, cache: []
    vp.load_lc = lambda files: {k: v.copy() for k, v in lc.items()}
    argv = sys.argv
    sys.argv = ['vet_periodic.py', rows, '--outdir', out, '--cache', d, '--stellar', 'none', '--kbonus'] + extra
    try:
        vp.main()
    finally:
        sys.argv = argv
    return list(csv.DictReader(open(os.path.join(out, 'metrics.csv'))))


def test_cli_off_identical_and_on_masks():
    lc = fake_lc(6, other=(3.1, 55001.0, 4.0, 1500e-6))
    with tempfile.TemporaryDirectory() as d:
        sib = os.path.join(d, 'sib.csv')
        # siblings of another star only: the row is unchanged, byte for byte
        write_csv(sib, [[2, 1, 30, 3.1, 55001.0, 4.0, 'new']])
        base = cli(d, [], lc)
        assert cli(d, ['--siblings', sib], lc) == base
        assert base[0]['n_other'] == '0'
        # the star's own pass-1 detection: cut out
        write_csv(sib, [[1, 1, 30, 3.1, 55001.0, 4.0, 'new'], [1, 2, 12, 5.0, 55000.3, 3.0, 'new']])
        on = cli(d, ['--siblings', sib], lc)
        assert on[0]['n_other'] == '1' and int(on[0]['n_masked_other']) > 0, on


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_'):
            f(); print(k, 'ok')
