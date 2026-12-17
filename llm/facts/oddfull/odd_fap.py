#!/usr/bin/env python3
"""Full-period false-alarm test for the timing-wobble search (unusual-transits pilot, docs/odd_transits_pilot.md).

The planted-planet test scored each method against a narrow period window around the planted period. A real search
looks at every period, so its threshold must be the highest z that blank stars reach ANYWHERE in 1..PMAX days. For
each star in --list (real and flipped light curve) and each transit length in --durs, this computes the strict fold
('lin') and wobble-tolerant fold ('tol1', each transit free within +-1 transit length) spectra over PMIN..PMAX days,
z-normalises them as the pilot did (median/MAD over +-0.1 dex in period), and writes the top peaks.

Output OUT/fap.jsonl: {kic, flip, dur_h, method, max_z, top: [[P, z, mes], ...]} per (star, flip, dur, method);
OUT/status.txt: kic status wall_s.
"""
import argparse, json, os, shutil, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import odd_pilot as op, odd_transits as ot  # noqa: E402
from odd_batch import fetch_star  # noqa: E402

CAD = ot.CAD


def zspec_fast(P, m, halfdex=0.1, minn=8):
    lp = np.log10(np.asarray(P)); m = np.asarray(m, float)
    lo = np.searchsorted(lp, lp - halfdex, 'left'); hi = np.searchsorted(lp, lp + halfdex, 'right')
    z = np.full(m.size, np.nan)
    for i in range(m.size):
        if hi[i] - lo[i] < minn or not np.isfinite(m[i]):
            continue
        x = m[lo[i]:hi[i]]; x = x[np.isfinite(x)]
        med = np.median(x); mad = 1.4826 * np.median(np.abs(x - med))
        if mad > 0:
            z[i] = (m[i] - med) / mad
    return z


def tops(P, z, m, k=5, sep_dex=0.02):
    out = []; lp = np.log10(P)
    for i in np.argsort(np.where(np.isfinite(z), -z, np.inf)):
        if not np.isfinite(z[i]) or len(out) >= k:
            break
        if any(abs(lp[i] - np.log10(p)) < sep_dex for p, _, _ in out):
            continue
        out.append([round(float(P[i]), 4), round(float(z[i]), 2), round(float(m[i]), 2)])
    return out


def one(args):
    kic, tmp, flip, dh, pmin, pmax = args
    tg, r, _ = op.prep(kic, tmp, bool(flip), 2.0)
    nd = max(1, int(round(dh / 24 / CAD))); D = nd * CAD
    s, _ = ot.ses(r, np.ones(nd)); valid = np.isfinite(s)
    rows = []
    for name, k in (('lin', 0), ('tol1', nd)):
        P, M = ot.fold_spectrum(s, valid, pmin, pmax, max(D, 2 * k * CAD), tol_cad=k)
        P = np.asarray(P); M = np.asarray(M)
        z = zspec_fast(P, M)
        t = tops(P, z, M)
        rows.append({'kic': kic, 'flip': flip, 'dur_h': dh, 'method': name,
                     'max_z': t[0][1] if t else None, 'top': t})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', required=True); ap.add_argument('--start', type=int, default=1)
    ap.add_argument('--count', type=int, default=0)
    ap.add_argument('--out', required=True); ap.add_argument('--tmp', required=True)
    ap.add_argument('--durs', default='2.5,5'); ap.add_argument('--pmin', type=float, default=1.0)
    ap.add_argument('--pmax', type=float, default=300.0)
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    a = ap.parse_args()
    ids = [int(l.split()[0]) for i, l in enumerate(open(a.list), 1)
           if l.split() and i >= a.start and (not a.count or i < a.start + a.count)]
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.tmp, exist_ok=True)
    durs = [float(x) for x in a.durs.split(',')]
    with open(os.path.join(a.out, 'fap.jsonl'), 'a') as fo, open(os.path.join(a.out, 'status.txt'), 'a') as fs, \
            ProcessPoolExecutor(a.workers) as ex:
        for kic in ids:
            t0 = time.time(); d = os.path.join(a.tmp, f'{kic:09d}')
            try:
                if not fetch_star(kic, d):
                    fs.write(f'{kic} no-files 0\n'); continue
                jobs = [(kic, a.tmp, f, dh, a.pmin, a.pmax) for f in (0, 1) for dh in durs]
                for rows in ex.map(one, jobs):
                    for r in rows:
                        fo.write(json.dumps(r) + '\n')
                fs.write(f'{kic} ok {time.time() - t0:.0f}\n')
            except Exception as e:  # noqa: BLE001
                fs.write(f'{kic} error:{type(e).__name__}:{str(e)[:80].replace(" ", "_")} {time.time() - t0:.0f}\n')
            finally:
                shutil.rmtree(d, ignore_errors=True)
            fo.flush(); fs.flush()
            print(kic, f'{time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
