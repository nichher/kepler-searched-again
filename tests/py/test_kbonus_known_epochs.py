#!/usr/bin/env python3
"""pilot_summary.py and unreliable known-signal epochs (MAI-2 review 2026-12-17): a known signal whose epoch is
missing or outside BKJD 100-1600 matches on period alone (tagged epoch-unknown); a full-BJD epoch is converted; a
detection at a known period but another epoch stays 'new' and is annotated in known_period_only."""
import csv, os, subprocess, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PS = os.path.join(ROOT, 'tools', 'kbonus', 'pilot_summary.py')


def path(name):
    return f'lcs/x/x/hlsp_kbonus-bkg_kepler_kepler_{name}_kepler_v1.0_lc.fits'


with tempfile.TemporaryDirectory() as d:
    with open(f'{d}/list.txt', 'w') as f:
        f.write('# pid gaia_source_id mast_path G role tpf_target nn_koi_kic nn_dist_arcsec psffrac\n')
        for i, kic in enumerate((1000001, 1000002, 1000003, 1000004, 1000005, 1000006, 1000007, 1000008), 1):
            f.write(f'90000000{i} {i} {path(f"kic-{kic:09d}")} 15.0 stage 7654321 0 0.00 0.60\n')
    with open(f'{d}/known.csv', 'w') as f:
        f.write('source,kic,label,disposition,period_d,epoch_bkjd,duration_h\n')
        f.write('EB_Kirk2016,1000001,EB1,EB,5.0,-49345.2,\n')          # absurd epoch
        f.write('EB_Kirk2016,1000002,EB2,EB,5.0,,\n')                  # no epoch
        f.write('PSCOMP,1000003,P3 b,CONFIRMED,5.0,2455003.5,3.0\n')   # full BJD = BKJD 170.5 = MJD 55003.0
        f.write('KOI,1000004,K4.01,CANDIDATE,5.0,170.5,3.0\n')         # good epoch; detection is 2 d off
        f.write('PSCOMP,1000005,P5 b,CONFIRMED,5.0,2454822.0,3.0\n')  # pre-launch BJD = BKJD -11.0; detection 2 d off
        f.write('KOI,1000006,K6.01,CANDIDATE,5.0,55003.0,3.0\n')       # epoch given as MJD
        f.write('EB_Kirk2016,1000007,EB7,EB,5.0,,\n')                  # epoch-unknown row listed first ...
        f.write('KOI,1000007,K7.01,CANDIDATE,5.0,170.5,3.0\n')         # ... must not hide this exact match
        f.write('KOI,1000008,K8.01,CANDIDATE,5.0,170.5,NA\n')          # unparseable duration keeps the signal
    os.makedirs(f'{d}/res/stars')
    for i, E in enumerate((55001.0, 55001.0, 55003.0, 55005.0, 54823.5, 55003.0, 55003.0, 55003.0), 1):
        with open(f'{d}/res/stars/90000000{i}.txt', 'w') as f:
            f.write(f'status 90000000{i} ok\ntce 90000000{i} 1 2.0 20.0 5.0 {E} 100 a b det 1\n')
    subprocess.run([sys.executable, PS, f'{d}/list.txt', f'{d}/res', '--known', f'{d}/known.csv',
                    '--out', f'{d}/out.csv'], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    r = {x['kic']: x for x in csv.DictReader(open(f'{d}/out.csv'))}
    assert r['900000001']['class'] == 'leak' and 'epoch-unknown' in r['900000001']['leak_match'], r['900000001']
    assert r['900000002']['class'] == 'leak' and 'epoch-unknown' in r['900000002']['leak_match'], r['900000002']
    assert r['900000003']['class'] == 'leak' and 'epoch-unknown' not in r['900000003']['leak_match'], r['900000003']
    assert r['900000004']['class'] == 'new' and 'K4.01' in r['900000004']['known_period_only'], r['900000004']
    assert r['900000005']['class'] == 'new' and 'P5 b' in r['900000005']['known_period_only'], r['900000005']
    assert r['900000006']['class'] == 'leak' and 'epoch-unknown' not in r['900000006']['leak_match'], r['900000006']
    assert r['900000007']['class'] == 'leak' and r['900000007']['leak_match'].startswith('K7.01'), r['900000007']
    assert r['900000008']['class'] == 'leak' and r['900000008']['leak_match'].startswith('K8.01'), r['900000008']
print('pilot_summary: unusable known epochs match on period, BJD/MJD converted, off-mission epochs kept, exact match first, bad duration kept, period-only annotation: ok')
