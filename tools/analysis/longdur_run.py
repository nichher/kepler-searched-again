#!/usr/bin/env python3
"""S02: long-duration trial grid (18/21/24/30 h) and shared-glitch mask, old vs new, on real Kepler light curves (CPU).

Per star (download from STScI's public AWS mirror of MAST, tools/export_tps.py, a stand-in stitch, CPU kr_search):
  fa     flipped control (KR_INVERT=1), whole period range >= --pmin d; the best detection (pass 1) per config
  inj    one injected transit per star (P log-uniform 40-400 d, duration U(18, 36) h, depth for a target box MES of 12-32),
         ephemeris-window search (+-2 % of P); recovered = best detection matches the injected P and epoch
  known  (task file) a published KOI at its catalogue ephemeris, same window search
Configs (all: KR_PASSES=1, stand-in stitch):
  A  DR25 14 durations, no mask                    (old)
  B  A + 18/21/24/30 h, no mask                    (durations only)
  C  B + glitch mask, all 146 intervals            (new, full mask)
  D  B + glitch mask, mid-data intervals only      (new, near_gap == 0)
Output CSV rows: kind,kic,cfg,P_inj,dur_inj,mes_target,mes,P,dur,epoch_mjd,matched,exp,meas,wall_s (exp/meas: injected signal's MES
through the star's whitening, and the MES measured at the injected ephemeris; no other detections kept).
Usage: longdur_run.py STARS.txt OUT.csv --kinds fa,inj [--part I --nparts N] [--known KNOWN.csv] [--pmin 50]
       KNOWN.csv columns: kic,period_d,epoch_bkjd,duration_h,label"""
import argparse, csv, glob, os, re, subprocess, sys, tempfile, time, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'tests', 'py')); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import test_inj_mes_e2e as E  # noqa: E402

BK2MJD = 2454833.0 - 2400000.5
DR25 = list(E.DR25_DURS)
LONG = DR25 + [18, 21, 24, 30]
MASK = os.path.join(ROOT, 'data', 'glitch_mask', 'weird_full_intervals.csv')
CONFIGS = {  # name: (durations, mask variant)
    'A': (DR25, None), 'B': (LONG, None), 'C': (LONG, 'full'), 'D': (LONG, 'mid')}
S3 = 'https://stpubdata.s3.amazonaws.com'


def fetch(url, tries=5, timeout=120):
    for k in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=timeout).read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(3 * (k + 1))


def download(kic, d):
    kp = f'{kic:09d}'
    pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    xml = fetch(f'{S3}/?list-type=2&prefix={pre}').decode()
    files = sorted(set(re.findall(rf'<Key>{pre}(kplr{kp}-\d+_llc\.fits)</Key>', xml)))
    if not files:
        raise RuntimeError('no light curves')
    for f in files:
        open(os.path.join(d, f), 'wb').write(fetch(f'{S3}/{pre}{f}', timeout=300))
    return len(files)


def base_env():
    return {k: v for k, v in os.environ.items() if not k.startswith('KR_')}


def export(d, kic, tag, extra):
    table = os.path.join(d, f'table_{tag}.txt')
    env = base_env(); env.update(extra)
    c0, c1 = 1105, 72531
    r = subprocess.run([sys.executable, E.EXPORT, d, table, str(c0), str(c1), str(kic)], env=env, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError('export: ' + r.stderr[-300:])
    return table


def search(dump, durs, window=None, pmin=None, inj_file=None):
    env = base_env()
    env.update(KR_GPU_LOCK_DIR='none', KR_PASSES='1', OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS', '2'),
               KR_DURATIONS=','.join(str(x) for x in durs))
    if window:
        env.update(KR_MIN_PERIOD=f'{window[0]:.6f}', KR_MAX_PERIOD=f'{window[1]:.6f}')
    else:
        env.update(KR_MIN_PERIOD=str(pmin))
    if inj_file:
        env['KR_INJ_FILE'] = inj_file
    t = time.time()
    r = subprocess.run([E.KRS, dump, '1e-6'], env=env, capture_output=True, text=True, timeout=14400)
    if r.returncode:
        raise RuntimeError('search: ' + r.stderr[-300:])
    tce = [l.split() for l in r.stdout.splitlines() if l.startswith('tce ')]
    im = [l.split() for l in r.stdout.splitlines() if l.startswith('injmes ')]
    exp = meas = ''
    if im:
        exp, meas = float(im[0][7]), float(im[0][11])
    return (tce[0] if tce else None), time.time() - t, exp, meas


def run_kind(d, kic, kind, rows, pmin, spec=None):
    """Export once per mask variant, stitch, search per config."""
    base = {}
    if kind == 'fa':
        base = dict(KR_INVERT='1')
    elif kind == 'inj':
        base = dict(KR_INJECT_RANDOM='1', KR_INJ_PMIN='40', KR_INJ_PMAX='400', KR_INJ_DUR='18,36', KR_INJ_MES='12,32')
    tables = {}
    for variant in (None, 'full', 'mid'):
        env = dict(base)
        if variant:
            env['KR_GLITCH_MASK'] = MASK
            if variant == 'mid':
                env['KR_GLITCH_MID_ONLY'] = '1'
        tables[variant] = export(d, kic, f'{kind}_{variant}', env)
    info = dict(P_inj='', dur_inj='', mes_target='')
    t0 = None
    if kind == 'inj':
        inj = open(tables[None] + '.inject').read().split()
        P, t0, dep, dur, tgt = (float(x) for x in inj[2:7])
        info = dict(P_inj=P, dur_inj=dur, mes_target=tgt)
    elif kind == 'known':
        P, t0, dur = spec['P'], spec['t0'], spec['dur']
        info = dict(P_inj=P, dur_inj=dur, mes_target='')
    dumps = {}
    for variant, tab in tables.items():
        dd = os.path.join(d, f'dump_{kind}_{variant}'); E.stand_in_stitch(tab, dd, kic); dumps[variant] = dd
    for cfg, (durs, variant) in CONFIGS.items():
        win = None if kind == 'fa' else (0.98 * info['P_inj'], 1.02 * info['P_inj'])
        t, wall, exp, meas = search(dumps[variant], durs, win, pmin, tables[variant] + '.inject' if kind == 'inj' else None)
        mes = P_f = dur_f = ep = ''; matched = ''
        if t:
            mes, P_f, ep, dur_f = float(t[4]), float(t[5]), float(t[6]), float(t[3])
            if kind != 'fa':
                ph = (ep - t0) / info['P_inj']
                matched = int(abs(P_f / info['P_inj'] - 1) < 0.005 and abs(ph - round(ph)) * info['P_inj'] < max(info['dur_inj'] / 48, 0.1))
        if kind == 'inj' and not matched:   # an unmatched best detection could be a real signal of the star: not kept
            mes = P_f = dur_f = ep = ''
        rows.append(dict(kind=kind, kic=kic, cfg=cfg, mes=mes, P=P_f, dur=dur_f, epoch_mjd=ep, matched=matched, exp=exp, meas=meas,
                         wall_s=round(wall, 1), **info))


FIELDS = ['kind', 'kic', 'cfg', 'P_inj', 'dur_inj', 'mes_target', 'mes', 'P', 'dur', 'epoch_mjd', 'matched', 'exp', 'meas', 'wall_s']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('stars'); ap.add_argument('out')
    ap.add_argument('--kinds', default='fa,inj'); ap.add_argument('--part', type=int, default=0)
    ap.add_argument('--nparts', type=int, default=1); ap.add_argument('--known')
    ap.add_argument('--pmin', type=float, default=50.0); ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--budget-min', type=float, default=0, help='start no new star after this many minutes')
    a = ap.parse_args()
    kinds = a.kinds.split(',')
    stars = [int(x) for x in open(a.stars).read().split() if x.strip().isdigit()]
    tasks = []
    if 'known' in kinds:
        for r in csv.DictReader(open(a.known)):
            tasks.append((int(r['kic']), 'known', dict(P=float(r['period_d']), t0=float(r['epoch_bkjd']) + BK2MJD,
                                                        dur=float(r['duration_h']), label=r['label'])))
    if any(x in kinds for x in ('fa', 'inj')):
        tasks += [(k, 'star', None) for k in stars]
    tasks = [t for i, t in enumerate(tasks) if i % a.nparts == a.part]
    if a.limit:
        tasks = tasks[:a.limit]
    new = not os.path.exists(a.out)
    done = set()
    if not new:
        done = {(r['kind'], int(r['kic']), r['P_inj']) for r in csv.DictReader(open(a.out))}
    f = open(a.out, 'a', newline=''); w = csv.DictWriter(f, FIELDS)
    if new:
        w.writeheader()
    t_start = time.time()
    for kic, typ, spec in tasks:
        if a.budget_min and time.time() - t_start > 60 * a.budget_min:
            print('time budget used: stopping', flush=True); break
        ks = [k for k in kinds if (k == 'known') == (typ == 'known')]
        with tempfile.TemporaryDirectory() as d:
            try:
                t = time.time(); n = download(kic, d)
                print(f'{kic} {typ}: {n} files in {time.time() - t:.0f} s', flush=True)
            except Exception as e:
                print(f'{kic} download failed: {e}', flush=True); continue
            for kind in ks:
                if typ == 'known' and (kind, kic, f"{spec['P']}") in done:
                    continue
                rows = []
                try:
                    run_kind(d, kic, kind, rows, a.pmin, spec)
                except Exception as e:
                    print(f'{kic} {kind} failed: {e}', flush=True); continue
                for r in rows:
                    w.writerow(r)
                f.flush()
                print(f'{kic} {kind}: ' + ' '.join(f"{r['cfg']}={r['mes'] if r['mes'] == '' else round(r['mes'], 2)}" for r in rows), flush=True)


if __name__ == '__main__':
    main()
