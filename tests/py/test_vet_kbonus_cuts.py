#!/usr/bin/env python3
"""The KBonus v1 cuts in vet_periodic.verdict() act only with --kbonus.

1. Without --kbonus, no KBonus cut ever fires on main-run rows (tests/data/vet_live_main0609_sample.csv = all 65
   main06-09 passes + 935 random other v2.3 rows), and adding the KBonus cut values to a non-kbonus cuts dict changes
   no verdict. (Before v2.4 this test also required v2.3's exact verdicts; v2.4 changes main verdicts on purpose,
   e.g. the CROWDSAP-aware SAP/PDC test and the clipped-snr floor, so that half no longer applies.)
2. With --kbonus, each of the three cuts fires on its own and a clean row still passes."""
import csv, importlib.util, math, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
spec = importlib.util.spec_from_file_location('vp', os.path.join(ROOT, 'tools', 'analysis', 'vet_periodic.py'))
vp = importlib.util.module_from_spec(spec)
argv, sys.argv = sys.argv, ['vet_periodic.py']
spec.loader.exec_module(vp)
sys.argv = argv

SKIP = ('fails', 'warn', 'pass', 'vet_cfg', 'kic', 'shape')


def metrics(r):
    o = {}
    for k, v in r.items():
        if k in SKIP or v in ('', None):
            continue
        try:
            o[k] = float(v)
        except ValueError:
            o[k] = v
    o['n_tr'] = int(o.get('n_tr', 0))
    return o


n = 0
for r in csv.DictReader(open(os.path.join(ROOT, 'tests', 'data', 'vet_live_main0609_sample.csv'))):
    o = metrics(r); o2 = dict(o)
    vp.verdict(o, 3, cuts={'legacy': 1})
    vp.verdict(o2, 3, cuts=dict({'legacy': 1}, **{f'kb_{k}': v for k, v in vp.KBONUS_CUTS.items()}))
    assert not any(w.startswith('kb-') for w in (o['fails'] + ' ' + o['warn']).split()), (r['kic'], o['fails'])
    assert (o['fails'], o['warn'], o['pass']) == (o2['fails'], o2['warn'], o2['pass']), r['kic']
    n += 1
assert n == 1000, n

clean = dict(snr=20.0, snr_clip=20.0, n_tr=20, odd_even_sig=0.5, sec_sig=0.5, sec_depth_ppm=0.0, depth_ppm=1000.0,
             chi2_p_clip=0.5, max_frac=0.1, sap_ratio=1.0, cen_sig=0.0, cen_offset_pix=0.0, wing_frac=0.0, wing_sig=0.0,
             period_d=5.0, null_chi2red=1.0, half_z=1.0, season_p=0.5, season_minfrac=0.9, ph05_frac=0.0, ph05_snr=0.0,
             ph05_n=10, ph05_share=0.1)
KB = dict(kbonus=1)


def fails(over, cuts=KB):
    o = dict(clean, **over)
    vp.verdict(o, 3, cuts=cuts)
    return o['fails'].split()


assert fails({}) == [] and fails({}, cuts=None) == []
assert fails({'snr_clip': 9.0}) == ['kb-snr-clipped'] and fails({'snr_clip': 9.0}, cuts=None) == []
assert fails({'snr_clip': 6.0}) == ['snr-clipped']                       # the old floor still names itself
assert fails({'season_minfrac': 0.4}) == ['kb-seasonal'] and fails({'season_minfrac': 0.4}, cuts=None) == []
assert fails({'sec_sig': 4.5, 'sec_depth_ppm': 100.0}) == ['kb-secondary']
assert fails({'sec_sig': 4.5, 'sec_depth_ppm': 100.0}, cuts=None) == []
assert fails({'sec_sig': 6.0, 'sec_depth_ppm': 100.0}) == ['secondary']  # not reported twice
assert fails({'sec_sig': 4.5 * math.sqrt(2.0), 'sec_depth_ppm': 100.0, 'null_chi2red': 2.0},
             cuts=dict(KB, sec_mode='scaled')) == ['kb-secondary']           # v2.4 secondary convention
assert fails({'sec_sig': 4.5 * math.sqrt(2.0), 'sec_depth_ppm': 100.0, 'null_chi2red': 2.0},
             cuts=dict(KB, sec_mode='raw')) == ['secondary']                 # v2.5 raw
# v2.6 default 'gated': an unconfirmed secondary (no scan / half-mission confirmation) is judged scaled, as v2.4
assert fails({'sec_sig': 4.5 * math.sqrt(2.0), 'sec_depth_ppm': 100.0, 'null_chi2red': 2.0}) == ['kb-secondary']
# v2.6 (MAI-2 review 3): kb-secondary follows --sec-mode. raw 4.5 at scale 4 (scaled 2.25): v2.5 never fired kb-secondary
kb = {'sec_sig': 4.5, 'sec_depth_ppm': 100.0, 'null_chi2red': 4.0}
assert fails(kb, cuts=dict(KB, sec_mode='raw')) == ['kb-secondary']
assert fails(kb, cuts=dict(KB, sec_mode='scaled')) == []
assert fails(kb) == []                                                     # gated, unconfirmed: scaled 2.25
assert fails(dict(kb, sec_sig_scan=5.0, sec_scan_cut=4.5)) == ['kb-secondary']   # gated, scan-confirmed: raw 4.5
assert fails(dict(kb, sec_half_min=3.2)) == ['kb-secondary']                    # gated, both halves >= 3
print(f'vet_periodic: {n} saved main-run rows reproduce without --kbonus; KBonus v1 cuts act only with --kbonus: ok')
