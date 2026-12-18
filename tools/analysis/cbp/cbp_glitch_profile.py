"""Build the shared glitch profile used by cbp_search.py (GLITCH_MODE 'profile').

The shared-glitch intervals (data/cbp/glitch_intervals.csv) are times when many Kepler stars dip together
(mostly thermal settling after data gaps). v2 masked those intervals on every star, which also removed 13 of
the 45 published transits of Kepler-47, -413 and -1647. v3 instead fits, on each star, one amplitude of the
shared profile per interval and subtracts it where significant; a star's own transit is not shaped like the
shared profile and survives.

Profile: for each star in SAMPLE (published CBP hosts in KNOWN excluded), the eclipse-divided, 1.5-d biweight
detrended residual (same steps as cbp_search.py, glitch intervals not masked), divided by the star's robust
sigma; at each long cadence inside a glitch interval (+-0.3 d) the median over stars (>= MIN_STARS) is the profile
value. Cadences are matched to the nearest 0.0204 d step from a common reference time.
Usage: cbp_glitch_profile.py SAMPLE.csv LCDIR GLITCH.csv KNOWN.txt OUT.csv [nproc]
OUT.csv: t_bkjd,median_sigma,n_stars,frac_lo,frac_hi (aggregate over stars; no per-star values). frac_lo far above
frac_hi marks the cadences where the shared glitch actually makes stars dip (cbp_search GLITCH_MODE 'active')."""
import csv, os, sys, numpy as np
import importlib.util as _ilu
from concurrent.futures import ProcessPoolExecutor
_sp = _ilu.spec_from_file_location('cbp_search', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cbp_search.py'))
S = _ilu.module_from_spec(_sp); _sp.loader.exec_module(S)

T_REF = 120.5
MIN_STARS = 50
PAD = 0.3
SIG_TAIL = 2.5         # frac_lo / frac_hi: fraction of stars below -2.5 / above +2.5 sigma at the cadence


def resid(args):
    try:
        return _resid(args)
    except Exception:          # unreadable light curve: skip the star
        return None


def _resid(args):
    row, lcdir = args
    from wotan import flatten
    from scipy.ndimage import median_filter
    kic = int(row['kic']); P = float(row['period']); t0 = float(row['bjd0']) - 54833.0
    p = os.path.join(lcdir, f'{kic}.npz')
    if not os.path.exists(p):
        return None
    z = np.load(p)
    t, f, q, qu = z['time'], z['pdc'], z['qual'], z['quarter']
    ok = np.isfinite(t) & np.isfinite(f) & np.isin(q, S.QUAL_OK) & (qu > 0)
    t, f, qu = t[ok], f[ok], qu[ok]
    if t.size < 2000:
        return None
    for qq in np.unique(qu):
        m = qu == qq
        f[m] = f[m] / np.median(f[m])
    o = np.argsort(t); t, f = t[o], f[o]
    bm = S.binary_model(t, f, P, t0)
    if bm is None:
        return None
    med, nb, cnt, ph, b = bm
    r = f / med[b]
    sig = 1.4826 * np.median(np.abs(r - np.median(r)))
    for k_sig in (0.5, 1.0, 2.0, 4.0):
        wins = S.eclipse_windows(med, nb, cnt, sig, P, k_sig)
        if S.in_windows(ph, S.pad_windows(wins, P)).mean() <= 0.25 and len(wins) <= 4:
            break
    r, ecl, _ = S.etv_divide(t, f, P, t0, wins, S.template(med, nb))
    if ecl.mean() > 0.5 or (~ecl).sum() < 2000:
        return None
    t1, r1 = t[~ecl], r[~ecl]
    fl = flatten(t1, r1, method='biweight', window_length=S.DETREND_WIN, edge_cutoff=0.0, break_tolerance=0.5)
    g = np.isfinite(fl)
    t1, fl = t1[g], median_filter(fl[g], size=3, mode='nearest')
    sg = 1.4826 * np.median(np.abs(fl - np.median(fl)))
    if not sg > 0:
        return None
    c = np.round((t1 - T_REF) / S.CAD).astype(np.int64)
    return c, ((fl - 1.0) / sg).astype(np.float32)


def main():
    sample, lcdir, gf, kf, outf = sys.argv[1:6]
    nproc = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    known = {l.split()[0] for l in open(kf) if l.strip() and not l.startswith('#')}
    rows = [r for r in csv.DictReader(open(sample)) if r['kic'] not in known
            and os.path.exists(os.path.join(lcdir, f"{r['kic']}.npz"))]
    st, en = S.load_mask(gf)
    c0 = np.round((st - PAD - T_REF) / S.CAD).astype(np.int64)
    c1 = np.round((en + PAD - T_REF) / S.CAD).astype(np.int64)
    cads = np.unique(np.concatenate([np.arange(a, b + 1) for a, b in zip(c0, c1)]))
    pos = {int(c): i for i, c in enumerate(cads)}
    vals = [[] for _ in cads]
    n = 0
    with ProcessPoolExecutor(nproc) as ex:
        for res in ex.map(resid, [(r, lcdir) for r in rows], chunksize=4):
            if res is None:
                continue
            n += 1
            c, y = res
            sel = np.isin(c, cads)
            for ci, yi in zip(c[sel], y[sel]):
                vals[pos[int(ci)]].append(float(yi))
    with open(outf, 'w') as fo:
        fo.write('t_bkjd,median_sigma,n_stars,frac_lo,frac_hi\n')
        for c, v in zip(cads, vals):
            if len(v) >= MIN_STARS:
                v = np.array(v)
                fo.write(f'{T_REF + c * S.CAD:.5f},{np.median(v):.4f},{len(v)},{np.mean(v < -SIG_TAIL):.4f},'
                         f'{np.mean(v > SIG_TAIL):.4f}\n')
    print(f'stars used {n}; profile cadences {sum(1 for v in vals if len(v) >= MIN_STARS)} of {cads.size}')


if __name__ == '__main__':
    main()
