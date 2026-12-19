"""Kepler -> TESS long-baseline transit timing.

usage: python -I ttv_fit.py targets.csv shard nshard outdir
For each KOI row: find TESS light curves (SPOC 20/120 s, TESS-SPOC FFI, QLP; one product per sector),
cut windows around transits predicted by the Kepler linear ephemeris, detrend each window with a
low-order polynomial fitted out of transit, then fit a Mandel-Agol model with the Kepler shape:
  global: dt (offset at TESS reference epoch), dP (period change), depth scale k, duration scale s
  per sector: dt only (shape fixed to the global fit)
  per transit: dt only, when the single-transit S/N allows
plus a null fit at phase 0.5. Writes one JSON line per KOI to outdir/res_<shard>.jsonl.
"""
import csv, json, os, sys, time, traceback, warnings
import numpy as np
warnings.filterwarnings('ignore')
import batman
from scipy.optimize import least_squares

KBJD = 2454833.0
TBJD = 2457000.0


def f(x):
    try:
        return float(x)
    except Exception:
        return np.nan


def get_lcs(ra, dec):
    import lightkurve as lk
    for attempt in range(3):
        try:
            sr = lk.search_lightcurve(f'{ra} {dec}', radius=6, mission='TESS')
            break
        except Exception:
            time.sleep(10)
    else:
        return [], 'search_fail'
    if len(sr) == 0:
        return [], 'none'
    t = sr.table
    # nearest target only
    dmin = np.nanmin(np.array(t['distance'], float))
    rank = {'SPOC': 0, 'TESS-SPOC': 1, 'QLP': 2}
    best = {}
    for i in range(len(t)):
        a = str(t['author'][i])
        if a not in rank or float(t['distance'][i]) > dmin + 1.0:
            continue
        sec = int(str(t['mission'][i]).split()[-1])
        ex = float(t['exptime'][i])
        key = (rank[a], 0 if ex == 120 else (1 if ex < 120 else 2), ex)
        if sec not in best or key < best[sec][0]:
            best[sec] = (key, i)
    out = []
    for sec in sorted(best):
        i = best[sec][1]
        a = str(t['author'][i])
        lc = None
        for attempt in range(3):
            try:
                lc = sr[i].download(quality_bitmask='default')
                break
            except Exception:
                time.sleep(5)
        if lc is None:
            continue
        try:
            tt = np.asarray(lc.time.value, float)
            fl = np.asarray(lc.flux.value, float)
            fe = np.asarray(lc.flux_err.value, float)
            m = np.isfinite(tt) & np.isfinite(fl) & np.isfinite(fe) & (fe > 0)
            tt, fl, fe = tt[m], fl[m], fe[m]
            if len(tt) < 50:
                continue
            med = np.nanmedian(fl)
            out.append(dict(sector=sec, author=a, exptime=float(t['exptime'][i]), t=tt, f=fl / med, e=fe / med))
        except Exception:
            continue
    return out, 'ok'


def fit1d(rr, lo, hi, step):
    """1-parameter fit by chi2 grid + fine grid + parabola. rr(p) -> residual vector.
    Returns (x, sigma, chi2_min, ndata). sigma from curvature (delta chi2 = 1), scaled by sqrt(redchi) if > 1."""
    g = np.arange(lo, hi + 1e-12, step)
    c = np.array([np.sum(rr([x]) ** 2) for x in g])
    i = int(np.argmin(c))
    fg = np.linspace(g[max(i - 1, 0)], g[min(i + 1, len(g) - 1)], 41)
    fc = np.array([np.sum(rr([x]) ** 2) for x in fg])
    j = int(np.argmin(fc))
    x0 = fg[j]; cmin = fc[j]
    # widen until delta chi2 >= 4 on both sides to fit parabola
    h = (fg[1] - fg[0]) * 2
    for _ in range(30):
        cl = np.sum(rr([x0 - h]) ** 2); cr = np.sum(rr([x0 + h]) ** 2)
        if min(cl, cr) - cmin >= 2:
            break
        h *= 1.6
    xs = np.linspace(x0 - h, x0 + h, 21)
    cs = np.array([np.sum(rr([x]) ** 2) for x in xs])
    a, b, cc = np.polyfit(xs - x0, cs, 2)
    if a > 0:
        xv = x0 - b / (2 * a)
        if abs(xv - x0) < h:
            x0 = xv
        sig = np.sqrt(1 / a)
    else:
        sig = h
    n = len(rr([x0]))
    cmin = float(np.sum(rr([x0]) ** 2))
    red = cmin / max(n - 1, 1)
    return float(x0), float(sig * np.sqrt(max(red, 1.0))), cmin, n


class Model:
    def __init__(self, rp, a, b, u, P):
        self.rp, self.a, self.b, self.u, self.P = rp, a, b, u, P

    def flux(self, t, tc, k=1.0, s=1.0, exptime_d=None):
        p = batman.TransitParams()
        p.t0 = 0.0
        p.per = self.P
        p.rp = max(self.rp * k, 1e-4)
        a = max(self.a / s, 1.05)
        p.a = a
        cosi = min(self.b / a, 0.999)
        p.inc = np.degrees(np.arccos(cosi))
        p.ecc = 0.0
        p.w = 90.0
        p.u = list(self.u)
        p.limb_dark = 'quadratic'
        x = np.asarray(t - tc, float)
        if exptime_d and exptime_d > 0.0015:
            n = int(np.ceil(exptime_d / 0.0014)) | 1
            m = batman.TransitModel(p, x, supersample_factor=n, exp_time=exptime_d)
        else:
            m = batman.TransitModel(p, x)
        return m.light_curve(p)


def windows(lcs, T0, P, dur, halfw, nref):
    """Cut and detrend windows around predicted transits. Returns list of dicts per transit."""
    res = []
    for lc in lcs:
        t = lc['t'] + TBJD - KBJD  # to BKJD
        n0 = int(np.ceil((t.min() - halfw - T0) / P))
        n1 = int(np.floor((t.max() + halfw - T0) / P))
        for n in range(n0, n1 + 1):
            tp = T0 + n * P
            w = np.abs(t - tp) < halfw
            if w.sum() < 20:
                continue
            tw, fw, ew = t[w], lc['f'][w], lc['e'][w]
            oot = np.abs(tw - tp) > (0.5 * dur + 0.5 * (halfw - 0.5 * dur))
            # require data on both sides and some in transit
            intr = np.abs(tw - tp) < 0.5 * dur
            if oot.sum() < 10 or intr.sum() < 2:
                continue
            if (tw[oot] < tp).sum() < 4 or (tw[oot] > tp).sum() < 4:
                continue
            x = tw - tp
            c = np.polyfit(x[oot], fw[oot], 2)
            base = np.polyval(c, x)
            fn = fw / base
            r = fn[oot] - 1
            mad = 1.4826 * np.median(np.abs(r - np.median(r)))
            good = np.abs(fn - 1) < 8 * max(mad, 1e-5) + 0.0  # clip gross outliers only
            good |= intr  # never clip in-transit points (deep transits)
            res.append(dict(n=n, sector=lc['sector'], author=lc['author'], exptime=lc['exptime'],
                            t=tw[good], f=fn[good], e=np.maximum(ew[good], mad)))
    return res


def run_target(r):
    P = f(r['koi_period']); T0 = f(r['koi_time0bk']); dur = f(r['koi_duration']) / 24.0
    rp = f(r['koi_ror']); a = f(r['koi_dor']); b = f(r['koi_impact'])
    if not np.isfinite(rp) or rp <= 0:
        rp = np.sqrt(max(f(r['koi_depth']), 50) * 1e-6)
    if not np.isfinite(b):
        b = 0.3
    b = min(b, 1 + rp - 0.01) if np.isfinite(b) else 0.3
    if not np.isfinite(a) or a < 1.2:
        a = P / (np.pi * dur) if dur > 0 else 10.0
    teff = f(r['koi_steff'])
    u = (0.33, 0.22) if not np.isfinite(teff) or teff > 5500 else ((0.40, 0.20) if teff > 4500 else (0.45, 0.20))
    sT0 = f(r['koi_time0bk_err1']); sP = f(r['koi_period_err1'])
    sT0 = sT0 if np.isfinite(sT0) else 0.01
    sP = sP if np.isfinite(sP) else 1e-4
    out = dict(koi=r['kepoi_name'], kepid=r['kepid'], kepler_name=r['kepler_name'], P=P, T0=T0, dur_d=dur)
    lcs, st = get_lcs(f(r['ra']), f(r['dec']))
    out['search'] = st
    out['sectors'] = [(l['sector'], l['author'], l['exptime']) for l in lcs]
    if not lcs:
        return out
    tmid = np.median(np.concatenate([l['t'] for l in lcs])) + TBJD - KBJD
    nref = int(round((tmid - T0) / P))
    sprop = np.sqrt(sT0 ** 2 + (nref * sP) ** 2)
    out['nref'] = nref; out['sprop_d'] = sprop
    scan = min(max(6 * sprop, 2.0 * dur, 0.25), 0.25 * P, 1.2)
    halfw = min(0.5 * dur + scan + max(1.0 * dur, 0.1), 0.48 * P)
    out['scan_d'] = scan
    T0e, Pe, acc, scn = T0, P, [0.0, 0.0], scan
    model = Model(rp, a, b, u, P)
    for it in range(2):
        W = windows(lcs, T0e, Pe, dur, halfw, nref)
        if len(W) == 0:
            out['nwin'] = 0
            return out
        model = Model(rp, a, b, u, P)
        out['nwin'] = len(W)
        tt = np.concatenate([w['t'] for w in W]); ff = np.concatenate([w['f'] for w in W]); ee = np.concatenate([w['e'] for w in W])
        nn = np.concatenate([np.full(len(w['t']), w['n']) for w in W])
        exps = np.concatenate([np.full(len(w['t']), w['exptime'] / 86400.) for w in W])
        ex_groups = np.unique(exps)

        def mod(dt, dP, k, s, sel=None):
            tc = T0e + nn * Pe + dt + (nn - nref) * dP
            m = np.ones_like(tt)
            for ex in ex_groups:
                g = exps == ex
                if sel is not None:
                    g &= sel
                if g.any():
                    m[g] = model.flux(tt[g] - tc[g], 0.0, k, s, ex)
            return m

        chi0 = float(np.sum(((ff - 1) / ee) ** 2))
        # coarse scan of dt with fixed shape
        grid = np.linspace(-scn, scn, max(61, int(2 * scn / (dur / 15)) + 1))
        chis = np.array([np.sum(((ff - mod(g, 0, 1, 1)) / ee) ** 2) for g in grid])
        g0 = grid[np.argmin(chis)]
        out['scan_dchi2'] = chi0 - float(chis.min())

        def resid(p):
            return (ff - mod(p[0], p[1], p[2], p[3])) / ee
        nspan = nn.max() - nn.min()
        p0 = [g0, 0.0, 1.0, 1.0]
        try:
            if nspan < 2:
                fit = least_squares(lambda p: resid([p[0], 0.0, p[1], p[2]]), [g0, 1.0, 1.0],
                                    bounds=([-scn * 1.5, 0.05, 0.3], [scn * 1.5, 5, 3]), x_scale=[dur / 20, 0.1, 0.1], diff_step=1e-3)
                x = [fit.x[0], 0.0, fit.x[1], fit.x[2]]; J = fit.jac; idx = [0, None, 1, 2]
            else:
                sp = float(max(nspan, 1))
                fit = least_squares(lambda p: resid([p[0], p[1] / sp, p[2], p[3]]), [g0, 0.0, 1.0, 1.0],
                                    bounds=([-scn * 1.5, -0.01 * P * sp, 0.05, 0.3], [scn * 1.5, 0.01 * P * sp, 5, 3]),
                                    x_scale=[dur / 20, dur / 20, 0.1, 0.1], diff_step=1e-3)
                x = [fit.x[0], fit.x[1] / sp, fit.x[2], fit.x[3]]; J = fit.jac.copy(); J[:, 1] *= sp; idx = [0, 1, 2, 3]
            chi = float(np.sum(fit.fun ** 2)); dof = max(len(ff) - J.shape[1], 1)
            red = chi / dof
            cov = np.linalg.pinv(J.T @ J) * max(red, 1.0)
            errs = [np.sqrt(cov[i, i]) if i is not None else 0.0 for i in idx]
            out['glob'] = dict(dt=x[0] + acc[0], dP=x[1] + acc[1], k=x[2], s=x[3], e_dt=errs[0], e_dP=errs[1], e_k=errs[2], e_s=errs[3],
                               chi2=chi, dchi2=chi0 - chi, redchi=red, npts=len(ff))
        except Exception as ex:
            out['glob_err'] = repr(ex)
            return out
        if it == 0:
            acc = [x[0], x[1]]
            T0e = T0 + x[0] - nref * x[1]; Pe = P + x[1]; scn = max(0.75 * dur, 0.05)
    k, s = x[2], x[3]
    # null test at phase 0.5 (shape fixed, dt only)
    try:
        Wn = windows(lcs, T0e + 0.5 * Pe, Pe, dur, halfw, nref)
        if Wn:
            t2 = np.concatenate([w['t'] for w in Wn]); f2 = np.concatenate([w['f'] for w in Wn]); e2 = np.concatenate([w['e'] for w in Wn])
            n2 = np.concatenate([np.full(len(w['t']), w['n']) for w in Wn])
            def m2(dt):
                return model.flux(t2 - (T0e + 0.5 * Pe + n2 * Pe + dt), 0.0, k, s, None)
            c0 = np.sum(((f2 - 1) / e2) ** 2)
            cs = [np.sum(((f2 - m2(g)) / e2) ** 2) for g in grid]
            out['null_dchi2'] = float(c0 - min(cs))
    except Exception:
        pass
    # residual-based beta (red noise) on out-of-transit binned at duration scale
    # per-sector and per-transit fits with shape fixed
    def fit_subset(sel, guess, wide=0.0):
        def rr(p):
            tc = T0e + nn[sel] * Pe + p[0] + (nn[sel] - nref) * x[1]
            m = np.ones(sel.sum())
            for ex in ex_groups:
                g = exps[sel] == ex
                if g.any():
                    m[g] = model.flux(tt[sel][g] - tc[g], 0.0, k, s, ex)
            return (ff[sel] - m) / ee[sel]
        c0 = float(np.sum(((ff[sel] - 1) / ee[sel]) ** 2))
        w_ = wide if wide else 0.6 * dur
        xx, ee_, ch, nd = fit1d(rr, guess - w_, guess + w_, dur / 20)
        return xx, ee_, c0 - ch, ch / max(nd - 1, 1)
    secs = np.concatenate([np.full(len(w['t']), w['sector']) for w in W])
    out['per_sector'] = []
    for sc in np.unique(secs):
        sel = secs == sc
        try:
            d, e, dc, rc = fit_subset(sel, x[0] + 0.0, wide=scan)
            nmid = float(np.median(nn[sel]))
            out['per_sector'].append(dict(sector=int(sc), n_mid=nmid, ntr=int(len(np.unique(nn[sel]))), dt=d, e=e,
                                          dchi2=dc, redchi=rc, tc_bkjd=T0e + nmid * Pe + d + (nmid - nref) * x[1]))
        except Exception:
            pass
    out['per_transit'] = []
    if out['glob']['dchi2'] > 25 * len(W):
        for n in np.unique(nn):
            sel = nn == n
            try:
                sc_ = secs[sel][0]
                gs = [p['dt'] for p in out['per_sector'] if p['sector'] == sc_]
                d, e, dc, rc = fit_subset(sel, gs[0] if gs else x[0])
                if dc > 16:
                    out['per_transit'].append(dict(n=int(n), dt_lin=d, e=e, dchi2=dc, redchi=rc,
                                                   tc_bkjd=T0e + n * Pe + d + (n - nref) * x[1]))
            except Exception:
                pass
    return out


def main():
    tg, shard, nshard, od = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    os.makedirs(od, exist_ok=True)
    rows = list(csv.DictReader(open(tg)))
    rows = rows[shard::nshard]
    fn = os.path.join(od, f'res_{shard}.jsonl')
    done = set()
    if os.path.exists(fn):
        done = {json.loads(l)['koi'] for l in open(fn)}
    with open(fn, 'a') as fo:
        for r in rows:
            if r['kepoi_name'] in done:
                continue
            t0 = time.time()
            try:
                o = run_target(r)
            except Exception:
                o = dict(koi=r['kepoi_name'], error=traceback.format_exc()[-800:])
            o['sec'] = round(time.time() - t0, 1)
            fo.write(json.dumps(o, default=float) + '\n'); fo.flush()
            g = o.get('glob', {})
            print(r['kepoi_name'], len(o.get('sectors', [])), o.get('nwin'), round(g.get('dchi2', 0)), o['sec'], flush=True)


if __name__ == '__main__':
    main()
