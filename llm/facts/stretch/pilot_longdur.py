"""Long-duration (>15 h) trial-grid pilot, CPU, synthetic red-noise Kepler-like stars (stretch fork).
Grid A = DR25 14 durations (1.5-15 h); grid B = A + 18,21,24,30 h.
Part 1 (injection): per star one trapezoid transit, P 60-300 d, duration 6-36 h, depth 1000 ppm;
  search a +-2% period window with each grid; record the search's MES at the injected period/epoch.
Part 2 (false alarms / cost): no injection, KR_INVERT=1, period range 50 d..max (where long durations matter); record the top
  MES and the wall time for each grid.
Usage: python3 pilot_longdur.py WT_ROOT OUT.csv N_INJ N_FA"""
import os, sys, time, subprocess, tempfile, csv
import numpy as np
ROOT = os.path.abspath(sys.argv[1]); OUT = sys.argv[2]; NINJ = int(sys.argv[3]); NFA = int(sys.argv[4])
sys.path.insert(0, os.path.join(ROOT, 'tests', 'py')); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import test_inj_mes_e2e as E  # noqa: E402
E.NQ = 12                                  # ~3 yr baseline so 60-300 d periods get >= 3 transits
A = E.DR25_DURS
B = A + [18, 21, 24, 30]
BK = 2454833.0 - 2400000.5


def base_env():
    return {k: v for k, v in os.environ.items() if not k.startswith('KR_')}


def export(d, kic, seed, extra):
    end = E.make_fits(d, kic, seed, True)
    table = os.path.join(d, 'table.txt')
    env = base_env(); env.update(extra)
    r = subprocess.run([sys.executable, E.EXPORT, d, table, str(E.C0), str(end), str(kic)], env=env,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    dump = os.path.join(d, 'dump'); E.stand_in_stitch(table, dump, kic)
    return table, dump


def search(dump, durs, extra):
    env = base_env()
    env.update(KR_GPU_LOCK_DIR='none', KR_PASSES='1', OMP_NUM_THREADS='2',
               KR_DURATIONS=','.join(str(x) for x in durs), **extra)
    t = time.time()
    r = subprocess.run([E.KRS, dump, '1e-6'], env=env, capture_output=True, text=True, timeout=7200)
    assert r.returncode == 0, r.stderr[-1500:]
    tce = [l.split() for l in r.stdout.splitlines() if l.startswith('tce ')]
    return tce, time.time() - t


rows = []
rng = np.random.default_rng(42)
for i in range(NINJ):
    kic = 8100000 + i
    P = float(np.exp(rng.uniform(np.log(60), np.log(300)))); dh = float(rng.uniform(6, 36))
    with tempfile.TemporaryDirectory() as d:
        t0 = 130.0 + BK + float(rng.uniform(0, P))
        table, dump = export(d, kic, 500 + i, {'KR_INJECT': f'{P:.6f},{t0:.6f},1000,{dh:.3f}'})
        rec = dict(kind='inj', kic=kic, P=P, dur=dh)
        for lab, durs in (('A', A), ('B', B)):
            tce, dt = search(dump, durs, {'KR_MIN_PERIOD': f'{0.98 * P:.6f}', 'KR_MAX_PERIOD': f'{1.02 * P:.6f}'})
            mes = np.nan; tdur = np.nan
            if tce:
                t = tce[0]; ph = (float(t[6]) - t0) / P
                if abs(float(t[5]) / P - 1) < 0.005 and abs(ph - round(ph)) * P < max(dh / 48, 0.1):
                    mes = float(t[4])
            rec[f'mes{lab}'] = mes; rec[f'line{lab}'] = ' '.join(tce[0][:9]) if tce else ''
        rows.append(rec); print(rec, flush=True)
for i in range(NFA):
    kic = 8200000 + i
    with tempfile.TemporaryDirectory() as d:
        table, dump = export(d, kic, 900 + i, {'KR_INVERT': '1'})
        rec = dict(kind='fa', kic=kic)
        for lab, durs in (('A', A), ('B', B)):
            tce, dt = search(dump, durs, {'KR_MIN_PERIOD': '50'})
            rec[f'mes{lab}'] = max((float(t[4]) for t in tce), default=np.nan)
            rec[f'line{lab}'] = ' '.join(tce[0][:9]) if tce else ''
            rec[f'sec{lab}'] = round(dt, 1)
        rows.append(rec); print(rec, flush=True)
keys = sorted({k for r in rows for k in r})
with open(OUT, 'w', newline='') as f:
    w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
