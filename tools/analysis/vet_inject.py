#!/usr/bin/env python3
"""Vetter completeness on injected signals: run vet_periodic (v2.2, unchanged) on the detections that the
search made of KR_INJECT_RANDOM injections, with the same injection put back into the light curve it reads.

The search injected each signal into PDCSAP flux inside export_tps.py; the vetter reads the MAST light curve,
which has no injection. So here the identical trapezoid (export_tps.py: ingress/egress 10 % of the duration
each, multiplied into the flux, times cadence mid times in MJD) is multiplied into PDCSAP and into SAP
(SAP depth = depth x CROWDSAP of the quarter, as for a real on-target transit; PDC removes the
contaminating light). Centroids are left unchanged (no injected centroid motion). Everything else is
vet_periodic.vet / verdict as they are.

  vet_inject.py build STARDIR [STARDIR ...] --stage NAME --out CSV [--ptol 0.001]
      One row per recovered injection: matched as in injection_recovery.py (injected truth, any detected
      TCE at P, P/2, 2P, P/3 or 3P within ptol and an epoch within max(dur/2, 0.1 d) of an injected
      transit; the true-period match is preferred). Columns: kic, period_d, epoch_mjd, duration_h of the
      detected TCE (what a real candidate hands the vetter), det_mes, det_pass, alias, and the truth
      inj_P, inj_t0, inj_depth_ppm, inj_dur_h, stage.
  vet_inject.py CSV [vet_periodic options]
      Vets each row on its light curve with the injection (inj_* columns) applied; writes OUTDIR/metrics.csv
      with the inj_* columns, det_mes, alias and stage carried through.
"""
import argparse, csv, glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def build(argv):
    ap = argparse.ArgumentParser(prog='vet_inject.py build')
    ap.add_argument('dirs', nargs='+'); ap.add_argument('--stage', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--ptol', type=float, default=0.001)
    a = ap.parse_args(argv)
    rows, n_inj = [], 0
    for d in a.dirs:
        for f in sorted(glob.glob(os.path.join(d, '**', 'stars', '*.txt'), recursive=True)):
            L = open(f, errors='replace').read().splitlines()
            if not L or ' ok ' not in L[0]:
                continue
            tces = []
            for l in L:
                p = l.split()
                if l.startswith('tce ') and len(p) > 11 and p[11] == '1':
                    tces.append(dict(P=float(p[5]), ep=float(p[6]), mes=float(p[4]), dur=float(p[3]), pas=int(p[2])))
            for l in L:
                if not l.startswith('inj '):
                    continue
                p = l.split(); n_inj += 1
                kic, P, t0, dep, dur = int(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[5])
                hit = None
                for m in (1, 0.5, 2, 1 / 3, 3):           # true period first
                    for t in tces:
                        if abs(t['P'] - m * P) <= a.ptol * m * P:
                            ph = (t['ep'] - t0) / P
                            if abs(ph - round(ph)) * P <= max(dur / 48, 0.1):
                                hit = (t, m); break
                    if hit:
                        break
                if hit:
                    t, m = hit
                    rows.append(dict(kic=kic, period_d=t['P'], epoch_mjd=t['ep'], duration_h=t['dur'],
                                     det_mes=t['mes'], det_pass=t['pas'], alias=round(m, 4), inj_P=P, inj_t0=t0,
                                     inj_depth_ppm=dep, inj_dur_h=dur, stage=a.stage))
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f'{a.stage}: {n_inj} injections on ok stars, {len(rows)} recovered '
          f'({sum(r["alias"] == 1 for r in rows)} at the true period) -> {a.out}')


def inject(raw, c):
    lc = dict(raw)
    P, t0 = float(c['inj_P']), float(c['inj_t0'])
    dep, dh = float(c['inj_depth_ppm']) * 1e-6, float(c['inj_dur_h'])
    ph = ((lc['t'] - t0) / P + 0.5) % 1.0 - 0.5
    x = np.abs(ph * P) / (dh / 24.0)
    shape = np.clip((0.5 - x) / 0.1, 0.0, 1.0)
    shape = np.where(np.isfinite(shape), shape, 0.0)
    crowd = np.where(np.isfinite(lc['crowd']), lc['crowd'], 1.0)
    lc['pdc'] = lc['pdc'] * (1.0 - dep * shape)
    lc['sap'] = lc['sap'] * (1.0 - dep * crowd * shape)
    return lc


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'build':
        return build(sys.argv[2:])
    import vet_periodic as vp
    orig_vet, orig_load = vp.vet, vp.load_lc

    def vet_inj(c, files, others=(), _lc=None, _sub=False):
        if _lc is None:
            _lc = inject(orig_load(files), c)
        o, p = orig_vet(c, files, others, _lc=_lc, _sub=_sub)
        for k in ('inj_P', 'inj_t0', 'inj_depth_ppm', 'inj_dur_h', 'det_mes', 'det_pass', 'alias', 'stage'):
            if k in c:
                o[k] = c[k]
        return o, p
    vp.vet = vet_inj
    vp.main()


if __name__ == '__main__':
    main()
