"""Injection-recovery for the single-event search. For each light curve in LCDIR (one quarter, random stars),
injects NINJ Paczynski events (multiplying PDC and SAP), runs weird_features.features(), applies the stage-1
cuts to that star (mask, >=8 sigma, >=0.1 d, single, rollband, per_frac), the stage-2 shape test and the
stage-3 contrast and rise-time cuts, and
records whether the event was recovered within 0.3 d. Usage: inject.py LCDIR MASK.csv NINJ SEED OUT.csv"""
import csv, os, sys, glob, math, tempfile, numpy as np
sys.path.insert(0, os.environ.get('WEIRD_CODE', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from weird_features import features
from stage2 import test, credible
from stage3 import rise_time, qrange
lcdir, maskf, ninj, seed, outf = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
iv = sorted((float(r['start_bkjd']), float(r['end_bkjd'])) for r in csv.DictReader(open(maskf)))
st = np.array([a for a, b in iv]); en = np.array([b for a, b in iv])
def masked(t):
    k = np.searchsorted(st, t, side='right') - 1
    return k >= 0 and t <= en[k]
rng = np.random.default_rng(seed); out = []
tmp = tempfile.mkdtemp()
for p in sorted(glob.glob(os.path.join(lcdir, '*.npz'))):
    z = np.load(p); t = z['time']; ok = np.isfinite(t) & np.isfinite(z['pdc'])
    if ok.sum() < 2500: continue
    kic = os.path.basename(p)[:-4]
    base = features(p)
    if base.get('status') != 'ok': continue
    s = base['noise_ppm'] * 1e-6
    for i in range(ninj):
        t0 = rng.uniform(t[ok].min() + 2, t[ok].max() - 2)
        tE = 10 ** rng.uniform(math.log10(0.05), math.log10(3)); u0 = rng.uniform(0.05, 1.0)
        snr = 10 ** rng.uniform(math.log10(5), math.log10(300))
        u = np.sqrt(u0 ** 2 + ((t - t0) / tE) ** 2); A = (u ** 2 + 2) / (u * np.sqrt(u ** 2 + 4))
        Amax = (u0 ** 2 + 2) / (u0 * np.sqrt(u0 ** 2 + 4)); fs = snr * s / (Amax - 1)
        mag = 1 + fs * (A - 1)
        q = os.path.join(tmp, f'{kic}.npz')
        np.savez(q, time=t, pdc=z['pdc'] * mag, sap=z['sap'] * mag, qual=z['qual'], quarter=z['quarter'])
        r = features(q)
        rec1 = rec2 = False; why = ''
        if r.get('status') != 'ok': why = 'short'
        else:
            ev = []
            for x in (r['brt_top'] or '').split(';'):
                if x:
                    a = list(map(float, x.split(':'))); ev.append(a)
            evu = sorted([e for e in ev if not masked(e[0])], key=lambda e: -e[1])
            if masked(t0): why = 'in-mask'
            elif not evu or abs(evu[0][0] - t0) > 0.3: why = 'not-strongest' if any(abs(e[0] - t0) < 0.3 for e in ev) else 'not-detected'
            else:
                e1 = evu[0]; d2 = evu[1][1] if len(evu) > 1 else 0
                if e1[1] < 8 or e1[2] < 0.1: why = 'weak/short'
                elif d2 > 0.4 * e1[1] or int(r['n_brt']) - (len(ev) - len(evu)) > 4: why = 'not-single'
                elif e1[3] > 0.2: why = 'rollband'
                elif r['per_frac'] >= 0.8: why = 'periodic'
                else:
                    rec1 = True
                    o = test(np.load(q), e1[0], 1)
                    rec2 = bool(o and 'dchi_det' in o and credible(o)); why = 'ok' if rec2 else 'shape'
                    if rec2:   # stage 3: contrast with the star's own variability, and not flare-like
                        zq = np.load(q); rg = qrange(zq, o['t0'])
                        if not (np.isfinite(rg) and o['amp_sig'] * o['noise'] > 2 * rg): rec2 = False; why = 'contrast'
                        elif not rise_time(zq, o['t0']) >= 0.1: rec2 = False; why = 'fast-rise'
        out.append(dict(kic=kic, t0=round(t0, 3), tE=round(tE, 4), u0=round(u0, 3), snr=round(snr, 1), rec_stage1=rec1, rec=rec2, why=why))
    print(kic, flush=True)
with open(outf, 'w', newline='') as fo:
    w = csv.DictWriter(fo, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
