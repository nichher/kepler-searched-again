#!/usr/bin/env python3
"""vet_periodic v2.6.2 (synthetic, no network): the two verdict patches accepted by the autovet loop.
#4  a secondary at sec_sig >= 10 fails from 1 % of the transit depth (below 10 sigma the 3 % cutoff stands);
#15 wing_frac > 0.4 and wing_sig > 10 fails 'wide-dip-strong'; the looser wide-dip stays a warning."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_vet_v26 import verdict, fails  # noqa: E402
import vet_periodic as vp  # noqa: E402

# a scan-confirmed secondary (gated mode uses the raw significance) at phase 0.37, 2 % of the transit depth
SEC = dict(depth_ppm=1000.0, sec_depth_ppm=20.0, sec_phase=0.37, sec_sig_scan=30.0, sec_scan_cut=4.5, sec_half_min=6.0,
           occ_max_frac=0.0005)


def test_v262_version():
    assert vp.VERSION >= '2.6.2'


def test_v262_strong_small_secondary_fails():
    assert 'secondary' in fails(**dict(SEC, sec_sig=12.0))            # 2 % at 12 sigma: was passed by the 3 % cutoff


def test_v262_weaker_small_secondary_unchanged():
    assert 'secondary' not in fails(**dict(SEC, sec_sig=8.0))         # below 10 sigma the 3 % cutoff still applies
    assert 'secondary' in fails(**dict(SEC, sec_depth_ppm=40.0, sec_sig=8.0))   # 4 % at 8 sigma still fails


def test_v262_tiny_strong_secondary_unchanged():
    assert 'secondary' not in fails(**dict(SEC, sec_depth_ppm=5.0, sec_sig=12.0))   # 0.5 % < 1 %


def test_v262_wide_dip_strong_fails():
    o = verdict(wing_frac=0.5, wing_sig=12.0)
    assert 'wide-dip-strong' in o['fails'].split() and 'wide-dip' in o['warn'].split() and o['pass'] == 0, o


def test_v262_wide_dip_moderate_still_warns_only():
    for kw in (dict(wing_frac=0.5, wing_sig=8.0), dict(wing_frac=0.35, wing_sig=12.0), dict(wing_frac=-0.6, wing_sig=-12.0)):
        o = verdict(**kw)
        assert 'wide-dip-strong' not in o['fails'].split() and 'wide-dip' in o['warn'].split() and o['pass'] == 1, (kw, o)
