"""Single- and double-transit search on Kepler long-cadence light curves (pilot).

NASA's TPS (and our port of it) needs >= 3 transits, so planets with 1-2 transits in the 4-year data are never
TCEs. This searches each light curve for individual box-shaped dips instead:
  1. Quality-0 PDCSAP cadences; known transits/eclipses (any catalogue signal of the star, +- 0.75 x duration
     + TTV pad) and shared-glitch intervals set to NaN.
  2. Per segment (split at gaps > 0.75 d): running median over WINDOW days removed (keeps dips up to ~20 h).
  3. For each trial duration: box mean of the residual at every cadence (>= 75 % coverage); its noise is the
     robust (MAD) scatter of all box means at that duration, so correlated noise is included.
     SES = -box_mean / scatter (dips positive). Local maxima >= SES_MIN, one per duration-width.
  4. Events within MERGE days merge over durations (best SES kept). Events near segment edges are flagged.
Candidates (per star):
  single: best event SES >= T1, no other event >= SECOND x its SES.
  double: two best events each >= T2, depths within a factor 2, durations within a factor 2, separation
          >= 2 d, and no third event >= SECOND x the weaker one.
--invert searches the flipped light curve (brightenings): the false-alarm control.
Usage: st_search.py LCDIR KNOWN.csv GLITCH.csv OUT.csv [--invert] [--kics FILE]
KNOWN.csv: kic,period_d,epoch_bkjd,duration_h (any number of rows per star). GLITCH.csv: start_bkjd,end_bkjd.
Output: one row per star with its 5 best events (time_bkjd, ses, dur_h, depth_ppm, edge).
"""
import argparse, csv, json, math, os, sys
from collections import defaultdict
import numpy as np
from scipy.ndimage import median_filter

CAD = 0.0204336   # long cadence, days
DURS_H = (3.0, 4.5, 6.0, 8.0, 10.5, 13.5, 17.0, 20.0)
WINDOW = 3.0       # days, running-median detrend
SES_MIN = 4.0
MERGE = 0.5
EDGE = 0.5


BKJD_OFFSET = 2454833.0          # BKJD = BJD - 2454833
BKJD_RANGE = (-2000.0, 3000.0)   # plausible epochs (Kepler data span BKJD ~120-1600; epochs may be propagated)


def to_bkjd(t0):
    """Epoch in BKJD from BKJD, full BJD (pscomppars pl_tranmid, ~2.45e6) or BJD - 2400000 (Kirk 2016 bjd0, ~5e4).
    Returns None for a value that is none of these (e.g. BJD - 2450000), so a mis-converted epoch never masks the
    wrong times silently."""
    t0 = float(t0)
    if not math.isfinite(t0):
        return None
    if t0 > 2.4e6:
        t0 -= BKJD_OFFSET
    elif 4.0e4 < t0 < 1.0e5:
        t0 -= BKJD_OFFSET - 2400000.0
    return t0 if BKJD_RANGE[0] <= t0 <= BKJD_RANGE[1] else None


def load_known(path):
    """kic -> [(period_d, epoch_bkjd, duration_h)]. The epoch column is converted with to_bkjd() (raw BJD and
    BJD - 2400000 values are accepted); rows whose epoch is out of range after conversion are skipped."""
    k = defaultdict(list)
    with open(path) as f:
        for r in csv.DictReader(f):
            try:
                kic, p, t0 = int(r['kic']), float(r['period_d']), to_bkjd(r['epoch_bkjd'])
                if t0 is None:
                    continue
                # blank durations (5 confirmed long-period planets; Kirk EBs, whose stars are excluded from the
                # candidate lists by eb_stars()): central-transit duration of a Sun-like star at this period
                d = float(r['duration_h']) if (r.get('duration_h') or '').strip() else max(8.0, 13.0 * (p / 365.25) ** (1 / 3))
            except (ValueError, KeyError, TypeError):
                continue
            if p > 0 and math.isfinite(p) and math.isfinite(t0):
                k[kic].append((p, t0, d if math.isfinite(d) and d > 0 else 8.0))
    return k


def eb_stars(path):
    """KICs in the Kirk et al. 2016 eclipsing-binary catalogue. The catalogue gives no eclipse widths here, its
    secondaries are not masked and a few epochs are implausible, so these stars are dropped from the single/double
    candidate lists (real and flipped alike) rather than masked; the circumbinary search covers them."""
    out = set()
    with open(path) as f:
        for r in csv.DictReader(f):
            if r.get('source') == 'EB_Kirk2016':
                try:
                    out.add(int(r['kic']))
                except (ValueError, TypeError):
                    pass
    return out


def load_glitches(path):
    iv = []
    with open(path) as f:
        for r in csv.DictReader(f):
            iv.append((float(r['start_bkjd']), float(r['end_bkjd'])))
    return iv


def mask_known(t, signals, ttv=0.3):
    m = np.zeros(t.size, bool)
    for p, t0, d in signals:
        w = 0.75 * d / 24.0 + ttv
        ph = (t - t0) / p
        m |= np.abs(ph - np.round(ph)) * p <= w
    return m


def prepare(npz, signals, glitches, invert=False, inject=None):
    """Returns (t, r, seg_id) with r the detrended relative flux (NaN where masked)."""
    z = np.load(npz)
    t, f, q = z['time'].astype(float), z['pdc'].astype(float), z['qual']
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f, qq = t[ok], f[ok], z['quarter'][ok]
    o = np.argsort(t); t, f, qq = t[o], f[o], qq[o]
    for qu in np.unique(qq):
        s = qq == qu
        f[s] = f[s] / np.nanmedian(f[s])
    if inject is not None:
        f = f * inject(t)
    if invert:
        f = 2.0 - f
    bad = mask_known(t, signals)
    for a, b in glitches:
        bad |= (t >= a - 0.25) & (t <= b + 0.25)
    # put on a regular cadence grid so box sums are index windows
    i = np.round((t - t[0]) / CAD).astype(int)
    n = i[-1] + 1
    g = np.full(n, np.nan); g[i] = f
    tg = t[0] + np.arange(n) * CAD
    # segments: split where the data (before masking) have a gap > 0.75 d
    fin = np.isfinite(g)
    g[i[bad]] = np.nan
    seg = np.full(n, -1)
    idx = np.flatnonzero(fin)
    if idx.size == 0:
        return tg, g, seg
    gaps = np.flatnonzero(np.diff(idx) > 0.75 / CAD)
    starts = np.r_[idx[0], idx[gaps + 1]]; ends = np.r_[idx[gaps], idx[-1]]
    r = np.full(n, np.nan)
    w = int(round(WINDOW / CAD)) | 1
    for k, (a, b) in enumerate(zip(starts, ends)):
        x = g[a:b + 1].copy()
        good = np.isfinite(x)
        if good.sum() < 0.5 / CAD or not good.any():
            continue
        xi = x.copy()
        xi[~good] = np.interp(np.flatnonzero(~good), np.flatnonzero(good), x[good]) if (~good).any() else xi[~good]
        trend = median_filter(xi, size=min(w, (len(xi) | 1)), mode='reflect')
        rr = x / trend - 1.0
        r[a:b + 1] = rr; seg[a:b + 1] = k
    return tg, r, seg


def events(tg, r, seg):
    fin = np.isfinite(r)
    v = np.where(fin, r, 0.0); c = fin.astype(float)
    cv = np.r_[0.0, np.cumsum(v)]; cc = np.r_[0.0, np.cumsum(c)]
    # distance to segment edge, in days
    # distance to the nearest data boundary, counting masked holes (known transits, glitches) longer than
    # 0.1 d as boundaries too
    edge_d = np.full(r.size, 0.0)
    idx = np.flatnonzero(fin)
    if idx.size:
        brk = np.flatnonzero(np.diff(idx) > int(0.1 / CAD))
        for a0, b0 in zip(np.r_[idx[0], idx[brk + 1]], np.r_[idx[brk], idx[-1]]):
            ii = np.arange(a0, b0 + 1)
            edge_d[ii] = np.minimum(ii - a0, b0 - ii) * CAD
    out = []
    for dh in DURS_H:
        m = max(2, int(round(dh / 24.0 / CAD)))
        h = m // 2
        s = cv[m:] - cv[:-m]; nn = cc[m:] - cc[:-m]
        mean = np.where(nn >= 0.75 * m, s / np.maximum(nn, 1), np.nan)
        fm = np.isfinite(mean)
        if fm.sum() < 100:
            continue
        med = np.median(mean[fm]); sc = 1.4826 * np.median(np.abs(mean[fm] - med))
        if not sc > 0:
            continue
        ses = np.where(fm, -(mean - med) / sc, -np.inf)
        cand = np.flatnonzero(ses >= SES_MIN)
        taken = np.zeros(ses.size, bool)
        for j in cand[np.argsort(-ses[cand])]:
            if taken[max(0, j - m):j + m].any():
                continue
            taken[j] = True
            ctr = j + h
            out.append(dict(t=float(tg[ctr]), ses=float(ses[j]), dur_h=dh, depth_ppm=float(-(mean[j] - med) * 1e6),
                            edge=bool(edge_d[ctr] < EDGE)))
    out.sort(key=lambda e: -e['ses'])
    merged = []
    for e in out:
        if all(abs(e['t'] - x['t']) > MERGE for x in merged):
            merged.append(e)
    return merged


def classify(ev, t1, t2, second=0.75):
    ev = [e for e in ev if not e['edge']]
    if not ev:
        return None
    a = ev[0]
    if len(ev) >= 2:
        b = ev[1]
        rest = ev[2:]
        if (a['ses'] >= t2 and b['ses'] >= t2 and abs(a['t'] - b['t']) >= 2.0
                and max(a['depth_ppm'], b['depth_ppm']) <= 2 * min(a['depth_ppm'], b['depth_ppm'])
                and max(a['dur_h'], b['dur_h']) <= 2 * min(a['dur_h'], b['dur_h'])
                and (not rest or rest[0]['ses'] < second * b['ses'])):
            return dict(kind='double', t=[a['t'], b['t']], ses=[a['ses'], b['ses']])
        if a['ses'] >= t1 and b['ses'] < second * a['ses']:
            return dict(kind='single', t=[a['t']], ses=[a['ses']])
        return None
    if a['ses'] >= t1:
        return dict(kind='single', t=[a['t']], ses=[a['ses']])
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('lcdir'); ap.add_argument('known'); ap.add_argument('glitch'); ap.add_argument('out')
    ap.add_argument('--invert', action='store_true'); ap.add_argument('--kics')
    a = ap.parse_args()
    known = load_known(a.known); gl = load_glitches(a.glitch)
    kics = ([int(x) for x in open(a.kics).read().split()] if a.kics
            else sorted(int(x[:-4]) for x in os.listdir(a.lcdir) if x.endswith('.npz')))
    with open(a.out, 'w') as fo:
        for kic in kics:
            p = os.path.join(a.lcdir, f'{kic}.npz')
            if not os.path.exists(p):
                continue
            try:
                ev = events(*prepare(p, known.get(kic, ()), gl, a.invert))
            except Exception as e:
                print(kic, 'error', type(e).__name__, e, file=sys.stderr); continue
            fo.write(json.dumps(dict(kic=kic, ev=ev[:8])) + '\n'); fo.flush()
    return 0


if __name__ == '__main__':
    sys.exit(main())
