"""Per-event features for single/double-transit candidates: transit shape plus Kepler engineering channels.

The events come from st_search.events() on the PDCSAP light curve. For each event this adds features that a
real transit should not have and an instrumental dip often does (Hansen & Dittmann 2024 used the same kind of
channels as CNN inputs):
  shape:     pre/post level step, asymmetry of the two halves, U-vs-V, local noise ratio, rank vs the star's
             other events
  SAP vs PDC depth ratio
  centroid:  MOM_CENTR1/2 in-event shift (z-score vs local out-of-event scatter)
  pointing:  POS_CORR1/2 in-event excursion (z)
  background: SAP_BKG in-event excursion (z)
  flags:     quality flags within +-1 d / +-2 d (any; desaturation 32; attitude/safe/coarse/earth/manual/
             discontinuity 1|2|4|8|128|256), distance to the nearest data gap (> 0.5 d), quarter phase
  crowding:  number of other stars with an event within +-0.25 d (from a shared event-time table)
Input npz files come from fetch2.py (time, pdc, sap, bkg, c1, c2, p1, p2, qual, quarter, chan).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_search as S  # noqa: E402

FEATS = ('ses', 'depth_ppm', 'dur_h', 'ses_ratio2', 'n_close', 'step_z', 'asym_z', 'uv_ratio', 'noise_ratio',
         'sap_pdc', 'cen_z', 'pos_z', 'bkg_z', 'flag1', 'flag2', 'desat2', 'bad2', 'gap_d', 'qphase',
         'nshare', 'kepmag')

DESAT = 32
BAD = 1 | 2 | 4 | 8 | 128 | 256


def raw_grid(npz):
    """Engineering arrays on the same regular cadence grid S.prepare() uses (quality-0, finite cadences)."""
    z = np.load(npz)
    t = z['time'].astype(float)
    f = z['pdc'].astype(float)
    q = z['qual']
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    o = np.argsort(t[ok])
    tt = t[ok][o]
    i = np.round((tt - tt[0]) / S.CAD).astype(int)
    n = i[-1] + 1
    g = {}
    for k in ('sap', 'bkg', 'c1', 'c2', 'p1', 'p2'):
        a = np.full(n, np.nan)
        a[i] = z[k][ok][o].astype(float)
        g[k] = a
    qq = z['quarter'][ok][o]
    sapn = g['sap'].copy()
    for qu in np.unique(qq):   # per-quarter normalisation, as for PDC
        s = i[qq == qu]
        sapn[s] = sapn[s] / np.nanmedian(sapn[s])
    g['sapn'] = sapn
    g['quarter'] = np.full(n, -1, int)
    g['quarter'][i] = qq
    # all cadences (any quality) for the flag features
    allok = np.isfinite(t)
    oa = np.argsort(t[allok])
    g['flag_t'] = t[allok][oa]
    g['flag_q'] = q[allok][oa]
    g['t0'] = tt[0]
    return g


def _z(a, ctr, h, win):
    """(z, m): in-event mean m minus the local out-of-event linear baseline, and m over the out-of-event
    scatter of a box mean (z)."""
    lo, hi = max(0, ctr - win), min(a.size, ctr + win + 1)
    x = a[lo:hi]
    if np.sum(np.isfinite(x)) < 3 * (2 * h + 1):
        return np.nan, np.nan
    # remove a local linear trend from out-of-event points
    idx = np.arange(lo, hi)
    inn = np.abs(idx - ctr) <= h
    out = ~inn & np.isfinite(x)
    if out.sum() < 10 or not np.isfinite(x[inn]).any():
        return np.nan, np.nan
    c = np.polyfit(idx[out], x[out], 1)
    r = x - np.polyval(c, idx)
    m = np.nanmean(r[inn])
    ro = r[out]
    sc = 1.4826 * np.median(np.abs(ro - np.median(ro))) / math.sqrt(max(1, inn.sum()))
    return (float(m / sc) if sc > 0 else np.nan), float(m)


def event_features(e, evs, tg, r, g, shared_t=None, kepmag=np.nan, self_kic_times=None):
    dd = e['dur_h'] / 24.0
    ctr = int(round((e['t'] - tg[0]) / S.CAD))
    mbox = max(2, int(round(dd / S.CAD)))   # the box length st_search used for this duration
    h = mbox // 2
    m = 2 * h + 1
    win = max(5 * h, int(round(1.5 / S.CAD)))
    f = dict(ses=e['ses'], depth_ppm=e['depth_ppm'], dur_h=e['dur_h'])
    others = [x['ses'] for x in evs if abs(x['t'] - e['t']) > S.MERGE]
    f['ses_ratio2'] = (max(others) / e['ses']) if others and e['ses'] > 0 else 0.0
    f['n_close'] = float(sum(1 for s in others if s >= 0.75 * e['ses']))

    def seg(a, b):
        a, b = max(0, a), min(r.size, b)
        x = r[a:b]
        x = x[np.isfinite(x)]
        return x

    pre, post = seg(ctr - h - 2 * m, ctr - h - m // 2), seg(ctr + h + m // 2, ctr + h + 2 * m)
    loc = seg(ctr - win, ctr + win)
    sc = 1.4826 * np.median(np.abs(loc - np.median(loc))) if loc.size > 20 else np.nan
    if pre.size > 3 and post.size > 3 and sc > 0:
        f['step_z'] = abs(np.mean(pre) - np.mean(post)) / (sc / math.sqrt(min(pre.size, post.size)))
    else:
        f['step_z'] = np.nan
    a1, a2 = seg(ctr - h, ctr), seg(ctr + 1, ctr + h + 1)
    if a1.size > 1 and a2.size > 1 and sc > 0:
        f['asym_z'] = abs(np.mean(a1) - np.mean(a2)) / (sc * math.sqrt(1 / a1.size + 1 / a2.size))
    else:
        f['asym_z'] = np.nan
    core, wings = seg(ctr - h // 2, ctr + h // 2 + 1), np.r_[seg(ctr - h, ctr - h // 2), seg(ctr + h // 2 + 1, ctr + h + 1)]
    f['uv_ratio'] = (np.mean(wings) / np.mean(core)) if core.size and wings.size and np.mean(core) < 0 else np.nan
    fin = r[np.isfinite(r)]
    gsc = 1.4826 * np.median(np.abs(fin - np.median(fin))) if fin.size > 100 else np.nan
    f['noise_ratio'] = sc / gsc if gsc and gsc > 0 else np.nan
    # SAP depth: same box on the per-quarter-normalised SAP flux, local linear baseline
    sm = _z(g['sapn'], ctr, h, win)[1]
    pm = _z(np.where(np.isfinite(r), r, np.nan), ctr, h, win)[1]
    f['sap_pdc'] = (sm / pm) if np.isfinite(sm) and np.isfinite(pm) and pm != 0 else np.nan   # depth ratio
    c1, c2 = _z(g['c1'], ctr, h, win)[0], _z(g['c2'], ctr, h, win)[0]
    f['cen_z'] = math.hypot(c1, c2) if np.isfinite(c1) and np.isfinite(c2) else np.nan
    p1, p2 = _z(g['p1'], ctr, h, win)[0], _z(g['p2'], ctr, h, win)[0]
    f['pos_z'] = math.hypot(p1, p2) if np.isfinite(p1) and np.isfinite(p2) else np.nan
    f['bkg_z'] = abs(_z(g['bkg'], ctr, h, win)[0])
    ft, fq = g['flag_t'], g['flag_q']
    w1 = np.abs(ft - e['t']) <= 1.0
    w2 = np.abs(ft - e['t']) <= 2.0
    f['flag1'] = float(np.sum(fq[w1] != 0))
    f['flag2'] = float(np.sum(fq[w2] != 0))
    f['desat2'] = float(np.sum((fq[w2] & DESAT) != 0))
    f['bad2'] = float(np.sum((fq[w2] & BAD) != 0))
    # distance to the nearest data gap > 0.5 d (thermal settling after safe modes / downlinks)
    dts = np.diff(ft)
    gi = np.flatnonzero(dts > 0.5)
    edges = np.r_[ft[gi], ft[gi + 1], ft[0], ft[-1]]
    f['gap_d'] = float(np.min(np.abs(edges - e['t']))) if edges.size else np.nan
    qn = g['quarter']
    qv = qn[min(max(ctr, 0), qn.size - 1)]
    if qv >= 0:
        tq = tg[qn == qv]
        f['qphase'] = float((e['t'] - tq[0]) / max(tq[-1] - tq[0], 1e-3))
    else:
        f['qphase'] = np.nan
    if shared_t is not None and shared_t.size:
        k = int(np.searchsorted(shared_t, e['t'] + 0.25) - np.searchsorted(shared_t, e['t'] - 0.25))
        if self_kic_times is not None:
            k -= int(np.sum(np.abs(np.asarray(self_kic_times) - e['t']) <= 0.25))
        f['nshare'] = float(max(k, 0))
    else:
        f['nshare'] = np.nan
    f['kepmag'] = kepmag
    return f


def star_events(npz, signals, glitches, invert=False, inject=None, nmax=8):
    tg, r, seg = S.prepare(npz, signals, glitches, invert, inject)
    ev = S.events(tg, r, seg)
    return tg, r, (ev if nmax is None else ev[:nmax])


def inject_grid(g, inject):
    """Copy of a raw_grid with an injected signal applied to the flux-like channel (normalised SAP) too; the
    centroid, pointing and background channels are left alone, as a real transit on the target would."""
    h = dict(g)
    tgrid = g['t0'] + np.arange(g['sapn'].size) * S.CAD
    h['sapn'] = g['sapn'] * inject(tgrid)
    return h
