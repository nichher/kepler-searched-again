#!/usr/bin/env python3
"""pilot_summary.py must match known signals on the source's OWN KIC ID (KBonus names the file kic-NNNNNNNNN when the
source has one) and must class sources whose own KIC is a DR25 target as 'target', not 'new'.
Regression: 900488157 = KIC 9279669 = KOI-585.01 (CONFIRMED) was reported as the best new candidate of stage 1."""
import csv, os, subprocess, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PS = os.path.join(ROOT, 'tools', 'kbonus', 'pilot_summary.py')


def path(name):
    return f'lcs/x/x/hlsp_kbonus-bkg_kepler_kepler_{name}_kepler_v1.0_lc.fits'


with tempfile.TemporaryDirectory() as d:
    with open(f'{d}/list.txt', 'w') as f:
        f.write('# pid gaia_source_id mast_path G role tpf_target nn_koi_kic nn_dist_arcsec psffrac\n')
        f.write(f'900000001 111 {path("kic-009279669")} 14.9 stage 9279645 0 0.00 0.36\n')   # the KOI host itself
        f.write(f'900000002 222 {path("kic-001234567")} 15.0 stage 7654321 0 0.00 0.60\n')   # a DR25 target
        f.write(f'900000003 333 {path("gaia-dr3-333")} 17.0 stage 7654321 0 0.00 0.60\n')    # no KIC ID
    with open(f'{d}/known.csv', 'w') as f:
        f.write('source,kic,label,disposition,period_d,epoch_bkjd,duration_h\n')
        f.write('KOI,9279669,K00585.01,CONFIRMED,3.722158895,171.560055,1.9941\n')
    with open(f'{d}/targets.txt', 'w') as f:
        f.write('1234567\n9279669\n')
    os.makedirs(f'{d}/res/stars')
    for pid, P, E in ((900000001, 3.72216, 55004.060055), (900000002, 7.5, 55001.0), (900000003, 7.5, 55001.0)):
        with open(f'{d}/res/stars/{pid}.txt', 'w') as f:
            f.write(f'status {pid} ok\n')
            f.write(f'tce {pid} 1 2.0 53.0 {P} {E} 300 a b det 1\n')
    subprocess.run([sys.executable, PS, f'{d}/list.txt', f'{d}/res', '--known', f'{d}/known.csv',
                    '--targets', f'{d}/targets.txt', '--out', f'{d}/out.csv'], check=True, stdout=subprocess.DEVNULL)
    rows = {r['kic']: r for r in csv.DictReader(open(f'{d}/out.csv'))}
    r1, r2, r3 = rows['900000001'], rows['900000002'], rows['900000003']
    assert r1['class'] == 'leak' and r1['leak_match'] == 'K00585.01:KOI:CONFIRMED:kic9279669:self', r1
    assert r1['own_kic'] == '9279669' and r1['dr25_target'] == '1', r1
    assert r2['class'] == 'target' and r2['own_kic'] == '1234567', r2
    assert r3['class'] == 'new' and r3['own_kic'] == '' and r3['dr25_target'] == '0', r3
print('pilot_summary matches known signals on the source\'s own KIC and classes DR25 targets: ok')
