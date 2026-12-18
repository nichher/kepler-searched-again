"""Injection-recovery for the single-event search, through the production path on FULL-MISSION light curves.
For each full-mission cache file in FULLDIR (<kic>.npz in the weird_fetch format, one random star that is in the
production feature table), injects NINJ Paczynski events (multiplying PDC and SAP) at cadences drawn uniformly from
the star's good data, and then runs exactly what production runs:
  detection  weird_features.features() on the injected FULL-MISSION light curve (the same code, noise and residual
             scatter as the production run: on an uninjected file it returns the production row) must list an
             event within 0.3 d of t0 in brt_top;
  stage 1    star_select() on that freshly measured row, against the production population of events (the star's own
             production events are not in it twice: the same-time check leaves out the star itself);
  stage 2/3  qfetch's one-quarter slice of the injected light curve (the quarter(s) whose window holds the event):
             shape test, contrast and rise time, as production, which also downloads only that quarter.
There is no rescaling of event significance and no hand-made row: the earlier version synthesised the production row
from a quarter-level detection (strength rescaled by quarter noise / full-mission noise, n_brt + 1), which is not what
production measures (it divides by the full-mission residual scatter).
Injections whose DETECTED event centroid (as production sees it, not the injected t0) lies inside the shared-glitch mask are kept in the table as losses ('in-mask'); an injection that is not detected is 'not-detected' wherever it fell.
tE is the Einstein timescale (the event's full width at half maximum is about 3.5 u0 tE for u0 << 1), not an
observed duration; the peak S/N is relative to the star's full-mission white noise (noise_ppm).
Usage: inject.py FULLDIR MASK.csv NINJ SEED OUT.csv FEATURES.csv"""
import csv, os, sys, glob, math, tempfile, numpy as np
sys.path.insert(0, os.environ.get('WEIRD_CODE', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from weird_features import features, clean
from mask_util import Mask
from stage1 import toks, Population, star_select
from stage2 import test, credible
from stage3 import rise_time, qrange
from qfetch import QR
csv.field_size_limit(10**8)


def quarter_slice(z, t0):
    """The cadences of the quarter(s) that qfetch would download for an event at t0 (its window +- 0.5 d)."""
    want = [q for q, (a, b) in QR.items() if a - 0.5 <= t0 <= b + 0.5]
    m = np.isin(z['quarter'], want)
    return {k: z[k][m] for k in ('time', 'pdc', 'sap', 'qual', 'quarter')}


def paczynski(t, t0, tE, u0, snr, noise):
    """Magnification-1 curve scaled so the peak is snr x noise (fractional flux units), as multiplier of the flux."""
    u = np.sqrt(u0 ** 2 + ((t - t0) / tE) ** 2); A = (u ** 2 + 2) / (u * np.sqrt(u ** 2 + 4))
    Amax = (u0 ** 2 + 2) / (u0 * np.sqrt(u0 ** 2 + 4)); fs = snr * noise / (Amax - 1)
    return 1 + fs * (A - 1)


def main():
    lcdir, maskf, ninj, seed, outf, featf = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
    masked = Mask.load(maskf)
    prows = [r for r in csv.DictReader(open(featf)) if r.get('status') == 'ok']
    pop = Population(prows); prod = {r['kic']: r for r in prows}
    rng = np.random.default_rng(seed); out = []
    tmp = tempfile.mkdtemp()
    for p in sorted(glob.glob(os.path.join(lcdir, '*.npz'))):
        z = dict(np.load(p)); t = z['time']
        tg = clean(z)[0]                      # exactly the cadences production keeps (quality flags, edges, outliers)
        if len(tg) < 2500: continue
        kic = os.path.basename(p)[:-4]
        if kic not in prod: continue
        base = features(p)
        if base.get('status') != 'ok': continue
        s = base['noise_ppm'] * 1e-6
        for i in range(ninj):
            t0 = float(rng.choice(tg[(tg > tg.min() + 2) & (tg < tg.max() - 2)]))
            tE = 10 ** rng.uniform(math.log10(0.05), math.log10(3)); u0 = rng.uniform(0.05, 1.0)
            snr = 10 ** rng.uniform(math.log10(5), math.log10(300))
            mag = paczynski(t, t0, tE, u0, snr, s)
            q = os.path.join(tmp, f'{kic}.npz')
            zi = dict(z); zi['pdc'] = z['pdc'] * mag; zi['sap'] = z['sap'] * mag
            np.savez(q, **zi)
            r = features(q)                      # production feature extraction on the injected FULL-MISSION light curve
            rec1 = rec2 = False; why = ''; o = None
            if r.get('status') != 'ok': why = 'short'
            else:
                near = [e for e in toks(r['brt_top']) if abs(e[0] - t0) < 0.3]
                if not near: why = 'not-detected'
                elif masked(max(near, key=lambda e: e[1])[0]): why = 'in-mask'   # production masks the extracted event centroid
                else:
                    o1, w1 = star_select(r, 'brt', masked, pop)
                    if o1 is None: why = w1
                    elif abs(o1['t'] - t0) > 0.3: why = 'not-strongest'
                    else:
                        rec1 = True
                        qq = os.path.join(tmp, f'{kic}_q.npz'); np.savez(qq, **quarter_slice(zi, o1['t']))
                        zq = np.load(qq)
                        o = test(zq, o1['t'], 1)
                        rec2 = bool(o and 'dbic_det' in o and credible(o)); why = 'ok' if rec2 else 'shape'
                        if rec2:   # stage 3: contrast with the star's own variability, and not flare-like
                            rg = qrange(zq, o['t0'])
                            if not (np.isfinite(rg) and o['amp_sig'] * o['noise'] > 2 * rg): rec2 = False; why = 'contrast'
                            elif not rise_time(zq, o['t0']) >= 0.1: rec2 = False; why = 'fast-rise'
            out.append(dict(kic=kic, t0=round(t0, 3), tE=round(tE, 4), u0=round(u0, 3), snr=round(snr, 1), rec_stage1=rec1, rec=rec2, why=why,
                            dbic_det=round(o['dbic_det'], 1) if o and 'dbic_det' in o else '', dchi_alt=round(o['dchi_alt'], 2) if o and 'dchi_alt' in o else ''))
        print(kic, flush=True)
    with open(outf, 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)


if __name__ == '__main__':
    main()
