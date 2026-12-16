#!/usr/bin/env python3
"""Vet every unexplained short-cadence detection of a stage.

Usage: sc_vet_batch.py DETECTIONS_CSV OUT_CSV [--fits /tmp/scfits] [--jobs 4] [--keep]
DETECTIONS_CSV is sc_report.py --out. Rows matched to a known signal in period and epoch are skipped (period-only matches are vetted); detections of one star within 0.1% in
period are merged (highest MES kept). Each star's 1-minute files are fetched from the public Kepler bucket on
AWS (s3://stpubdata, no account needed), vetted with sc_vet.py, and deleted afterwards unless --keep.
"""
import argparse, csv, json, os, re, shutil, subprocess, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
S3 = 'https://stpubdata.s3.amazonaws.com'


def fetch(kic, d):
    k = f'{int(kic):09d}'
    url = f'{S3}/?list-type=2&prefix=kepler/public/lightcurves/{k[:4]}/{k}/'
    for i in range(5):
        try:
            listing = urllib.request.urlopen(url, timeout=60).read().decode(); break
        except Exception:
            if i == 4:
                raise
            time.sleep(5 * (i + 1))
    keys = re.findall(r'<Key>([^<]+_slc\.fits)</Key>', listing)
    os.makedirs(d, exist_ok=True)
    for key in keys:
        out = os.path.join(d, os.path.basename(key))
        if not os.path.exists(out):
            for _ in range(3):
                if subprocess.run(['curl', '-fsS', '--retry', '5', '--retry-all-errors', '-o', out + '.part', f'{S3}/{key}']).returncode == 0:
                    os.replace(out + '.part', out); break
            else:
                raise RuntimeError(f'download failed: {key}')
    return len(keys)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('det'); ap.add_argument('out')
    ap.add_argument('--fits', default='/tmp/scfits'); ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--keep', action='store_true')
    a = ap.parse_args()
    by = defaultdict(list)
    for r in csv.DictReader(open(a.det)):
        # skip only detections matched to a known signal in period AND epoch (sc_report 'known' column);
        # a period-only match is vetted like any other row. Old files without the column: skip epoch-checked matches.
        if r.get('known', '') != '':
            if r['known'] == '1':
                continue
        elif r.get('match') and not r['match'].startswith('period-only'):
            continue
        r['mes'] = float(r['mes']); r['period'] = float(r['period'])
        for o in by[r['kic']]:
            if abs(o['period'] / r['period'] - 1) < 1e-3:
                if r['mes'] > o['mes']:
                    o.update(r)
                break
        else:
            by[r['kic']].append(r)

    def one(kic):
        d = os.path.join(a.fits, kic)
        res = []
        try:
            try:
                fetch(kic, d)
            except Exception as e:
                print(f'{kic}: {e}', file=sys.stderr)
                return [dict(kic=kic, period=r['period'], epoch_bkjd=r['epoch_bkjd'], dur_h=r['dur_h'], mes=r['mes'],
                             npass=r['npass'], leak=r.get('leak', ''), flags=['fetch_failed']) for r in by[kic]]
            for r in by[kic]:
                p = subprocess.run([sys.executable, os.path.join(HERE, 'sc_vet.py'), d, kic, str(r['period']), r['epoch_bkjd'], r['dur_h'], '--json'],
                                   capture_output=True, text=True)
                v = json.loads(p.stdout) if p.returncode == 0 else {'flags': ['vet_failed']}
                v.update(mes=r['mes'], leak=r.get('leak', ''), npass=r['npass'], match=r.get('match', ''))
                if v.get('leak'):
                    v.setdefault('warnings', []).append('leak?')
                res.append(v)
        finally:
            if not a.keep:
                shutil.rmtree(d, ignore_errors=True)
        return res

    rows = []
    with ThreadPoolExecutor(a.jobs) as ex:
        for res in ex.map(one, sorted(by)):
            rows += res
    cols = ['kic', 'period', 'epoch_bkjd', 'epoch_fit_bkjd', 'dur_h', 'dur_fit_h', 'duty', 'mes', 'npass', 'depth_ppm', 'depth_err_ppm',
            'snr_search', 'snr', 'beta', 'odd_even', 'secondary', 'sec_ppm', 'max_offtransit', 'offtransit_expect', 'sub_k', 'halves',
            'halves_frac', 'half_snr', 'shape', 'top_event', 'oot_chi2', 'oot_range_ppm', 'bic_box_minus_sine', 'n_events', 'nbins', 'match', 'leak', 'flags', 'warnings']
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore'); w.writeheader()
        for r in rows:
            r['flags'] = ';'.join(r.get('flags', []))
            r['warnings'] = ';'.join(r.get('warnings', []))
            w.writerow(r)
    clean = [r for r in rows if not r['flags']]
    print(f'vetted {len(rows)} detections on {len(by)} stars; no hard flag (look by eye): {len(clean)}')
    for r in sorted(clean, key=lambda r: -float(r.get('snr', 0))):
        print(f"  {r['kic']} P {float(r['period']):.6f} d dur {r['dur_fit_h']} h depth {float(r['depth_ppm']):.0f} ppm SNR {float(r['snr']):.1f} "
              f"MES {r['mes']:.1f} events {r['n_events']} | {r['warnings'] or 'no warning'}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
