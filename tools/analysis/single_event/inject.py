"""Injection-recovery for the single-event search, through the production stage 1 -> 2 -> 3 path.
For each light curve in LCDIR (one quarter of a random star that is in the production feature table),
injects NINJ Paczynski events (multiplying PDC and SAP) and asks whether the production search would have
kept it:
  detection  weird_features.features() on the injected quarter must list an event within 0.3 d of t0;
  stage 1    the SAME star_select() as production, on the star's FULL-MISSION feature row with the injected
             event added (strength rescaled by quarter noise / full-mission noise, top five kept, n_brt + 1):
             so the star's brightenings in its other quarters compete with the injection (strongest, single,
             n_brt <= 4), per_frac is the full-mission value, and the same-time check runs against every
             star's events in the production run;
  stage 2/3  shape test, contrast and rise time on the injected quarter (production also uses one quarter).
Injections inside the shared-glitch mask are kept in the table as losses ('in-mask').
tE is the Einstein timescale (the event's full width at half maximum is about 3.5 u0 tE for u0 << 1), not an
observed duration. Usage: inject.py LCDIR MASK.csv NINJ SEED OUT.csv FEATURES.csv"""
import csv, os, sys, glob, math, tempfile, numpy as np
sys.path.insert(0, os.environ.get('WEIRD_CODE', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from weird_features import features
from mask_util import Mask
from stage1 import toks, Population, star_select
from stage2 import test, credible
from stage3 import rise_time, qrange
csv.field_size_limit(10**8)


def merged_row(prod, inj_ev, noise_q_ppm):
    """Production (full-mission) feature row with the injected event added to its brightenings."""
    sc = noise_q_ppm / max(float(prod['noise_ppm']), 1e-9)
    ev = toks(prod['brt_top']) + [(inj_ev[0], inj_ev[1] * sc, inj_ev[2], inj_ev[3])]
    ev = sorted(ev, key=lambda e: -e[1])[:5]
    r = dict(prod)
    r['brt_top'] = ';'.join(f'{e[0]:.2f}:{e[1]:.1f}:{e[2]:.2f}:{e[3]:.2f}' for e in ev)
    r['n_brt'] = str(int(float(prod['n_brt'])) + 1)
    return r


def main():
    lcdir, maskf, ninj, seed, outf, featf = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
    masked = Mask.load(maskf)
    prows = [r for r in csv.DictReader(open(featf)) if r.get('status') == 'ok']
    pop = Population(prows); prod = {r['kic']: r for r in prows}
    rng = np.random.default_rng(seed); out = []
    tmp = tempfile.mkdtemp()
    for p in sorted(glob.glob(os.path.join(lcdir, '*.npz'))):
        z = np.load(p); t = z['time']; ok = np.isfinite(t) & np.isfinite(z['pdc'])
        if ok.sum() < 2500: continue
        kic = os.path.basename(p)[:-4]
        if kic not in prod: continue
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
            rec1 = rec2 = False; why = ''; o = None
            if masked(t0): why = 'in-mask'
            elif r.get('status') != 'ok': why = 'short'
            else:
                near = [e for e in toks(r['brt_top']) if abs(e[0] - t0) < 0.3]
                if not near: why = 'not-detected'
                else:
                    e_inj = max(near, key=lambda e: e[1])
                    o1, w1 = star_select(merged_row(prod[kic], e_inj, r['noise_ppm']), 'brt', masked, pop)
                    if o1 is None: why = w1
                    elif abs(o1['t'] - t0) > 0.3: why = 'not-strongest'
                    else:
                        rec1 = True
                        o = test(np.load(q), o1['t'], 1)
                        rec2 = bool(o and 'dbic_det' in o and credible(o)); why = 'ok' if rec2 else 'shape'
                        if rec2:   # stage 3: contrast with the star's own variability, and not flare-like
                            zq = np.load(q); rg = qrange(zq, o['t0'])
                            if not (np.isfinite(rg) and o['amp_sig'] * o['noise'] > 2 * rg): rec2 = False; why = 'contrast'
                            elif not rise_time(zq, o['t0']) >= 0.1: rec2 = False; why = 'fast-rise'
            out.append(dict(kic=kic, t0=round(t0, 3), tE=round(tE, 4), u0=round(u0, 3), snr=round(snr, 1), rec_stage1=rec1, rec=rec2, why=why,
                            dbic_det=round(o['dbic_det'], 1) if o and 'dbic_det' in o else '', dchi_alt=round(o['dchi_alt'], 2) if o and 'dchi_alt' in o else ''))
        print(kic, flush=True)
    with open(outf, 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)


if __name__ == '__main__':
    main()
