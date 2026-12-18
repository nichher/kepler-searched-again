"""Injection-recovery for st_search.py: 1-2 trapezoid transits injected into real host light curves.
Usage: st_inject.py LCDIR KNOWN.csv GLITCH.csv KICS N OUT.csv [seed] [T1 T2]"""
import csv, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_search as S


def trap(t, tc, dur_d, depth):
    x = np.abs(t - tc); ing = 0.1 * dur_d; half = dur_d / 2
    m = np.ones_like(t)
    full = x <= half - ing
    m[full] = 1 - depth
    e = (x > half - ing) & (x < half)
    m[e] = 1 - depth * (half - x[e]) / ing
    return m


def main():
    lcdir, kpath, gpath, kicf, n, out = sys.argv[1:7]
    seed = int(sys.argv[7]) if len(sys.argv) > 7 else 1
    t1, t2 = (float(sys.argv[8]), float(sys.argv[9])) if len(sys.argv) > 9 else (8.0, 6.0)
    rng = np.random.default_rng(seed)
    known = S.load_known(kpath); gl = S.load_glitches(gpath)
    kics = [int(x) for x in open(kicf).read().split()]
    with open(out, 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['kic', 'ntr', 'depth_ppm', 'dur_h', 't1', 't2', 'top_hit', 'cand_hit', 'pool_hit', 'ses_inj'])
        for i in range(int(n)):
            kic = int(rng.choice(kics)); p = os.path.join(lcdir, f'{kic}.npz')
            z = np.load(p); tt = z['time'][np.isfinite(z['time']) & np.isfinite(z['pdc']) & (z['qual'] == 0)]
            usable = lambda c: (np.sum(np.abs(tt - c) <= dd / 2) >= 0.75 * dd / S.CAD
                                and np.sum(np.abs(tt - c) <= dd / 2 + S.EDGE + 0.1) >= 0.75 * (dd + 2 * S.EDGE + 0.2) / S.CAD
                                and not any(a - 0.25 - dd <= c <= b + 0.25 + dd for a, b in gl))
            if tt.size < 1000:
                continue
            ntr = int(rng.integers(1, 3))
            depth = float(np.exp(rng.uniform(np.log(100), np.log(2000)))) * 1e-6
            dur_h = float(rng.uniform(4, 20)); dd = dur_h / 24
            # transit centres on cadences that have data, away from known transits
            for _ in range(50):
                ta = float(rng.choice(tt))
                if ntr == 2:
                    sep = float(rng.uniform(300, 900)) * (1 if rng.random() < 0.5 else -1)
                    tb = ta + sep
                    if not np.any(np.abs(tt - tb) < 0.02):
                        continue
                    ts = sorted([ta, tb])
                else:
                    ts = [ta]
                if all(usable(c) for c in ts) and not any(S.mask_known(np.array(ts), known.get(kic, ()), ttv=dd + S.EDGE)):
                    break
            else:
                continue
            inj = lambda t: np.prod([trap(t, c, dd, depth) for c in ts], axis=0)
            ev = S.events(*S.prepare(p, known.get(kic, ()), gl, inject=inj))
            good = [e for e in ev if not e['edge']]
            near = lambda e, c: abs(e['t'] - c) < max(0.5, dd)
            top = good[:ntr]
            top_hit = len(top) == ntr and all(any(near(e, c) for e in top) for c in ts) and min(e['ses'] for e in top) >= (t1 if ntr == 1 else t2)
            c = S.classify(ev, t1, t2)
            cand_hit = bool(c) and all(any(abs(x - cc) < max(0.5, dd) for x in c['t']) for cc in ts) and len(c['t']) == ntr
            pool = good[:5]
            pool_hit = all(any(near(e, cc) and e['ses'] >= 5 for e in pool) for cc in ts)
            sinj = max([e['ses'] for e in good if near(e, ts[0])] or [0])
            w.writerow([kic, ntr, round(depth * 1e6, 1), round(dur_h, 2)] + [round(x, 3) for x in ts] + ([''] if ntr == 1 else [])
                       + [int(top_hit), int(cand_hit), int(pool_hit), round(sinj, 2)])
            fo.flush()


if __name__ == '__main__':
    main()
