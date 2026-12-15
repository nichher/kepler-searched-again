#!/usr/bin/env python3
"""glow_batch.py: shard line ranges, de-duplication and status formatting (no network)."""
import os, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import glow_batch as gb  # noqa: E402


def test_read_ids():
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as fh:
        fh.write('# header\n10\n11\n10\n12 extra\n\n13\n14\n')
    try:
        assert gb.read_ids(fh.name, 1, 0) == [10, 11, 12, 13, 14]
        assert gb.read_ids(fh.name, 2, 3) == [10, 11]           # lines 2..4: 10, 11, 10 (dup)
        assert gb.read_ids(fh.name, 5, 3) == [12, 13]           # lines 5..7: 12, blank, 13
        assert gb.read_ids(fh.name, 99, 5) == []
    finally:
        os.unlink(fh.name)


def test_fmt_status():
    info = dict(kic=757450, n_files=17, crowdsap=0.99512, cdpp6_ppm=float('nan'), teff=5612.0, logg=4.41,
                kepmag=13.2, )
    s = gb.fmt_status(info, 'ok', 3.21)
    assert s.split(' ') == ['757450', 'ok', '17', '0.99512', '', '5612', '4.41', '13.2', '3.2']
    assert len(s.split(' ')) == len(gb.STATUS_COLS)


if __name__ == '__main__':
    test_read_ids(); test_fmt_status(); print('glow_batch tests passed')
