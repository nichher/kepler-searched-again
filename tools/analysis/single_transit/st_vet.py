"""Free per-candidate checks for single-transit candidates.
Usage: st_vet.py CAND.json SCORED.jsonl KNOWN.csv LCDIR OUT.json [flip]
  flip: the candidates are flipped-curve events (the false-alarm control); vetted on the flipped light curve.
  ST_STARS: stars.csv with kic, kepmag, dens (default ../stars.csv); ST_GLITCH: shared-glitch list (default data/).
CAND.json: output of st_score.py (list of dict(kic, kind, t[], score[])). Light curves are fetched into LCDIR if absent.
Checks per event: trapezoid shape (ingress fraction, V-ness), duration vs stellar density (minimum period for a
central transit), SAP vs PDC depth, centroid/pos_corr/background z during the event, number of other scanned events at
the same time (+-0.25 d), quality flags (any, momentum dump) near the event, whether the event sits next to a gap/edge."""
import json, math, os, sys, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_search as S
import st_feat as F

RHO_SUN = 1.41


def trap(t, t0, T, tau, d):
    """Symmetric trapezoid: total duration T, ingress tau (<= T/2), depth d."""
    x = np.abs(t - t0)
    y = np.zeros_like(t)
    half = T / 2
    inner = half - tau
    y[x <= inner] = d
    m = (x > inner) & (x < half)
    y[m] = d * (half - x[m]) / max(tau, 1e-6)
    return -y


def shape_fit(tg, f, t0, dur_h):
    """Fit trapezoid (t0, T, tau frac, depth) on f (relative, ~0 baseline) near t0; returns dict."""
    T0 = dur_h / 24.0
    sel = np.isfinite(f) & (np.abs(tg - t0) < 3 * T0 + 0.5)
    if sel.sum() < 30:
        return {}
    t, y = tg[sel], f[sel]
    # local linear baseline from out-of-event
    oot = np.abs(t - t0) > 0.75 * T0
    if oot.sum() < 15:
        return {}
    c = np.polyfit(t[oot] - t0, y[oot], 1)
    y = y - np.polyval(c, t - t0)
    sig = 1.4826 * np.median(np.abs(y[oot] - np.median(y[oot])))
    if not sig > 0:
        return {}
    best = None
    for dt in np.linspace(-0.25 * T0, 0.25 * T0, 11):
        for T in T0 * np.array([0.6, 0.75, 0.9, 1.0, 1.15, 1.3, 1.6]):
            for fr in (0.05, 0.15, 0.3, 0.5):
                tau = min(fr * T, T / 2)
                shp = trap(t, t0 + dt, T, tau, 1.0)   # unit-depth dip (negative values)
                den = float(shp @ shp)
                if den <= 0:
                    continue
                d = float((shp @ y) / den)            # positive = dip
                mod = d * shp   # shp is negative dip shape with unit depth, so mod negative for d>0
                chi = float(np.sum((y - mod)**2)) / sig**2
                if d > 0 and (best is None or chi < best['chi']):
                    best = dict(chi=chi, dt=float(dt), T_h=float(T * 24), tau_frac=float(fr), depth_ppm=float(d * 1e6))
    if best is None:
        return {}
    chi0 = float(np.sum(y**2)) / sig**2
    best['dchi2'] = chi0 - best['chi']
    best['snr'] = math.sqrt(max(best['dchi2'], 0))
    return best


# Kepler Archive Manual (Table 2-3, QUALITY column): bit 11 = 1024 "SPSD detected" (sudden pixel sensitivity dropout; flagged
# on the last non-gapped cadence BEFORE the detected drop), bit 8 = 128 cosmic ray corrected in an optimal-aperture pixel,
# bit 12 = 2048 impulsive outlier removed before cotrending. (An earlier version used 128|2048 as "SPSD"; wrong.)
SPSD_BIT = 1024    # hard veto when inside an ingress/egress window
CR_BIT = 128       # soft: down-weight only (Kitty TASK 62)
IMP_BIT = 2048     # recorded only
CR_WEIGHT = 0.5    # multiplicative weight in the verdict when a 128 flag sits in an ingress/egress window


def edge_masks(t, t0, dur_h):
    """Ingress and egress windows: box edge t0 -/+ dur/2, each +-W with W = max(dur/4, 2 cadences). The SPSD flag sits on
    the cadence just before the drop, so the window must reach before the edge as well as after it."""
    ti, te = t0 - dur_h / 48.0, t0 + dur_h / 48.0
    W = max(dur_h / 96.0, 2 * S.CAD)
    fin = np.isfinite(t)
    return fin & (np.abs(t - ti) <= W), fin & (np.abs(t - te) <= W)


def spsd_checks(z, t0, dur_h, flip=False):
    """SPSD veto inputs, from the raw arrays of the light curve:
    spsd_edge: a cadence flagged 1024 (SPSD) in the ingress or egress window (hard veto in st_verdict);
    spsd_in_event: any 1024 cadence from the ingress window to the egress window;
    cr128_edge / cr128_event: cadences flagged 128 (cosmic ray, optimal aperture) in the edge windows / whole event
                   (down-weight in st_verdict, no veto); imp2048_edge: 2048 flags in the edge windows (recorded only);
    noegress_frac: (baseline - level 1-3 d after egress) / event depth on the per-quarter normalised PDC flux
                   (flipped if flip), the smaller of a flat and a linear-trend pre-event baseline: ~0 for a transit
                   or a slow trend, ~1 for a step down that does not recover."""
    t, q = z['time'], z['qual']
    ti, te, dd = t0 - dur_h / 48.0, t0 + dur_h / 48.0, dur_h / 24.0
    fin = np.isfinite(t)
    wi, we = edge_masks(t, t0, dur_h)
    edge = wi | we
    W = max(dur_h / 96.0, 2 * S.CAD)
    ev = fin & (t >= ti - W) & (t <= te + W)
    out = dict(spsd_edge=bool(np.any((q[edge] & SPSD_BIT) != 0)),
               spsd_in_event=bool(np.any((q[ev] & SPSD_BIT) != 0)),
               cr128_edge=int(np.sum((q[edge] & CR_BIT) != 0)),
               cr128_event=int(np.sum((q[ev] & CR_BIT) != 0)),
               imp2048_edge=int(np.sum((q[edge] & IMP_BIT) != 0)))
    ok = fin & np.isfinite(z['pdc']) & (q == 0)
    tt, ff, qq = t[ok], z['pdc'][ok].astype(float), z['quarter'][ok]
    j = np.argmin(np.abs(tt - t0)) if tt.size else None
    out['noegress_frac'] = None
    if j is not None:
        s = qq == qq[j]   # same quarter only (PDC levels jump between quarters)
        tt, ff = tt[s], ff[s] / np.nanmedian(ff[s])
        if flip:
            ff = 2.0 - ff
        # local pre-event baseline [ti - 2 d, ti - 0.25 d] on the same per-quarter normalised PDC flux the event
        # comes from. Two baselines: flat (pre-event median) and the pre-event linear trend extrapolated across the
        # event; depth and post-egress drop are measured against each, and the smaller fraction is kept, so a slow
        # trend (which the linear baseline follows) cannot trip the veto, while a step that does not recover
        # trips both.
        pw = (tt >= ti - 2.0) & (tt <= ti - 0.25)
        iw = np.abs(tt - t0) <= max(dd / 4, S.CAD)
        qw = (tt >= te + 1.0) & (tt <= te + 3.0)
        if pw.sum() > 10 and iw.any() and qw.sum() > 10:
            fr = []
            c = np.polyfit(tt[pw] - t0, ff[pw], 1)
            for base in (lambda x: np.full(x.size, np.median(ff[pw])), lambda x: np.polyval(c, x - t0)):
                depth = np.median(base(tt[iw]) - ff[iw])
                if depth > 0:
                    fr.append(float(np.median(base(tt[qw]) - ff[qw]) / depth))
            out['noegress_frac'] = min(fr) if len(fr) == 2 else None
    return out


def main():
    cand = json.load(open(sys.argv[1]))
    sc = [x for x in (json.loads(l) for l in open(sys.argv[2])) if 't' in x]
    known = S.load_known(sys.argv[3])
    lcdir, outp = sys.argv[4], sys.argv[5]
    FLIP = len(sys.argv) > 6 and sys.argv[6] == 'flip'
    here = os.path.dirname(os.path.abspath(__file__))
    stars = {int(r['kic']): r for r in csv.DictReader(open(os.environ.get('ST_STARS', os.path.join(here, '..', 'stars.csv'))))}
    gl = S.load_glitches(os.environ.get('ST_GLITCH', os.path.join(here, 'data', 'glitch.csv')))
    allev_t = np.sort(np.array([r['t'] for r in sc]))
    need = [c['kic'] for c in cand if not os.path.exists(os.path.join(lcdir, f"{c['kic']}.npz"))]
    if need:
        import subprocess
        kf = outp + '.need'
        open(kf, 'w').write('\n'.join(map(str, need)) + '\n')
        subprocess.run([sys.executable, '-I', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fetch2.py'), kf, lcdir, '4'], check=False)
    out = []
    for c in cand:
        kic = c['kic']
        p = os.path.join(lcdir, f'{kic}.npz')
        if not os.path.exists(p):
            out.append(dict(kic=kic, kind=c['kind'], err='no lc'))
            continue
        sig = known.get(kic, ())
        tg, r, seg = S.prepare(p, sig, gl, invert=FLIP)
        g = F.raw_grid(p)
        z = np.load(p)
        st = stars.get(kic, {})
        try:
            dens = float(st.get('dens')) / RHO_SUN
        except (TypeError, ValueError):
            dens = float('nan')
        evs = []
        for t0, scr in zip(c['t'], c['score']):
            row = min((x for x in sc if x['kic'] == kic and x['kind'] == ('flip' if FLIP else 'real')), key=lambda x: abs(x['t'] - t0))
            dur = row['dur_h']
            ctr = int(round((t0 - tg[0]) / S.CAD))
            h = max(2, int(round(dur / 24 / S.CAD))) // 2
            win = max(5 * h, int(round(1.5 / S.CAD)))
            e = dict(t=t0, score=scr, ses=row['ses'], depth_ppm=row['depth_ppm'], dur_h=dur, kepmag=row.get('kepmag'))
            e['shape'] = shape_fit(tg, r, t0, dur)
            # duration vs stellar density: min period for a central transit of this duration
            if np.isfinite(dens) and dens > 0:
                e['rho_rel'] = dens
                e['p_min_d'] = 365.25 * (dur / 13.0) ** 3 * dens
                e['p_max_data_note'] = 'p_min>2500 d means duration too long for any plausible orbit'
            # SAP vs PDC depth
            for k in ('sapn',):
                zz, m = F._z(g[k] - 1.0 if k == 'sapn' else g[k], ctr, h, win)
                e['sap_depth_ppm'] = None if not np.isfinite(m) else float((m if FLIP else -m) * 1e6)
                e['sap_z'] = None if not np.isfinite(zz) else float(zz)
            for k in ('c1', 'c2', 'p1', 'p2', 'bkg'):
                zz, m = F._z(g[k], ctr, h, win)
                e[k + '_z'] = None if not np.isfinite(zz) else float(zz)
            # quality flags near event
            ft, fq = g['flag_t'], g['flag_q']
            near = (np.abs(ft - t0) <= dur / 24 / 2 + 0.25) & (fq != 0)
            wide = (np.abs(ft - t0) <= 1.0) & (fq != 0)
            e['flag_in_event'] = int(near.sum())
            e['flag_within_1d'] = int(wide.sum())
            e['momentum_dump_within_1d'] = bool(np.any(wide & ((fq & 32) != 0)))
            e['momentum_dump_in_event'] = bool(np.any(near & ((fq & 32) != 0)))
            e['flag_bits_within_1d'] = sorted({b for b in range(1, 18) if np.any(wide & ((fq & (1 << (b - 1))) != 0))})
            # same-time events on other stars
            lo, hi = np.searchsorted(allev_t, t0 - 0.25), np.searchsorted(allev_t, t0 + 0.25)
            e['n_scored_events_same_time'] = int(hi - lo - 1)
            # channel at the event
            j = np.argmin(np.abs(z['time'] - t0))
            e['channel'] = int(z['chan'][j])
            e['quarter'] = int(z['quarter'][j])
            # distance to nearest gap / data edge (days)
            fin = np.isfinite(r)
            i0 = int(np.clip(ctr, 0, r.size - 1))
            idx = np.flatnonzero(fin)
            brk = np.flatnonzero(np.diff(idx) > int(0.1 / S.CAD))
            starts = np.r_[idx[0], idx[brk + 1]]
            ends = np.r_[idx[brk], idx[-1]]
            k = np.searchsorted(starts, i0, side='right') - 1
            k = max(k, 0)
            e['dist_gap_d'] = float(min(i0 - starts[k], ends[k] - i0) * S.CAD) if starts[k] <= i0 <= ends[k] else 0.0
            e.update(spsd_checks(z, t0, dur, FLIP))
            evs.append(e)
        out.append(dict(kic=kic, kind=c['kind'], events=evs, dens_rel=dens, kepmag=st.get('kepmag')))
    json.dump(out, open(outp, 'w'), indent=1)
    print('vetted', len(out))


if __name__ == '__main__':
    main()
