"""Deep check of selected KOIs: own Kepler transit times + TESS times on one footing, O-C fits, plots.
usage: python -I deep.py targets.csv koi_list(comma) outdir [wide_scan_days]
"""
import csv, json, os, sys, time, warnings
import numpy as np
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ttv_fit as T
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def kepler_lcs(kepid):
    import lightkurve as lk
    for a in range(3):
        try:
            sr = lk.search_lightcurve(f'KIC {int(kepid)}', mission='Kepler', exptime=1800, author='Kepler')
            break
        except Exception:
            time.sleep(10)
    else:
        return []
    out = []
    for i in range(len(sr)):
        try:
            lc = sr[i].download(quality_bitmask='default')
            t = np.asarray(lc.time.value, float); f = np.asarray(lc.flux.value, float); e = np.asarray(lc.flux_err.value, float)
            m = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
            t, f, e = t[m], f[m], e[m]
            med = np.median(f)
            # store as BTJD so that ttv_fit.windows() converts consistently
            out.append(dict(sector=1000 + int(lc.meta.get('QUARTER', i)), author='Kepler', exptime=1765.5,
                            t=t - (T.TBJD - T.KBJD), f=f / med, e=e / med))
        except Exception:
            continue
    return out


def per_transit(W, model, T0, P, dur, k, s, guess_fn, wide):
    res = []
    for w in W:
        ex = w['exptime'] / 86400.
        def rr(p):
            return (w['f'] - model.flux(w['t'], T0 + w['n'] * P + p[0], k, s, ex)) / w['e']
        c0 = float(np.sum(((w['f'] - 1) / w['e']) ** 2))
        g = guess_fn(w)
        lg = np.arange(g - wide, g + wide + 1e-9, dur / 20)
        cs = np.array([np.sum(rr([x]) ** 2) for x in lg])
        g1 = lg[int(np.argmin(cs))]
        ft = least_squares(rr, [g1], x_scale=[dur / 30])
        ch = float(np.sum(ft.fun ** 2)); dof = max(len(w['t']) - 1, 1)
        cv = np.linalg.pinv(ft.jac.T @ ft.jac) * max(ch / dof, 1.0)
        # chi2-scan error (handles non-Gaussian): half-width where chi2 rises by 1 (scaled)
        res.append(dict(n=int(w['n']), sector=int(w['sector']), tc=float(T0 + w['n'] * P + ft.x[0]),
                        e=float(np.sqrt(cv[0, 0])), dchi2=c0 - ch, redchi=ch / dof, npts=len(w['t'])))
    return res


def linfit(n, t, e, quad=False):
    A = np.vstack([np.ones_like(n), n] + ([n ** 2] if quad else [])).T
    w = 1 / e
    c, *_ = np.linalg.lstsq(A * w[:, None], t * w, rcond=None)
    cov = np.linalg.inv((A * w[:, None]).T @ (A * w[:, None]))
    r = t - A @ c
    return c, cov, float(np.sum((r / e) ** 2))


def main():
    tg, kl, od = sys.argv[1], sys.argv[2].split(','), sys.argv[3]
    wide_over = float(sys.argv[4]) if len(sys.argv) > 4 else 0
    os.makedirs(od, exist_ok=True)
    rows = {r['kepoi_name']: r for r in csv.DictReader(open(tg))}
    for koi in kl:
        r = rows[koi]
        t0 = time.time()
        P = T.f(r['koi_period']); T0 = T.f(r['koi_time0bk']); dur = T.f(r['koi_duration']) / 24
        rp = T.f(r['koi_ror']); a = T.f(r['koi_dor']); b = T.f(r['koi_impact'])
        if not np.isfinite(rp) or rp <= 0:
            rp = np.sqrt(max(T.f(r['koi_depth']), 50) * 1e-6)
        b = 0.3 if not np.isfinite(b) else min(b, 1 + rp - 0.01)
        if not np.isfinite(a) or a < 1.2:
            a = P / (np.pi * dur)
        model = T.Model(rp, a, b, (0.40, 0.25), P)
        out = dict(koi=koi, name=r['kepler_name'], P=P, T0=T0)
        # ---- Kepler: own times
        klc = kepler_lcs(r['kepid'])
        out['kepler_quarters'] = len(klc)
        hw = min(0.5 * dur + max(1.5 * dur, 0.15) + 0.1, 0.48 * P)
        Wk = T.windows(klc, T0, P, dur, hw, 0)
        # fit Kepler shape (k, s) globally with linear ephemeris
        tt = np.concatenate([w['t'] for w in Wk]); ff = np.concatenate([w['f'] for w in Wk]); ee = np.concatenate([w['e'] for w in Wk])
        nn = np.concatenate([np.full(len(w['t']), w['n']) for w in Wk])
        ttb = tt  # windows() returns BKJD times
        def rk(p):
            return (ff - model.flux(ttb, T0 + nn * P + p[0] + nn * p[1], p[2], p[3], 1765.5 / 86400)) / ee
        fk = least_squares(rk, [0, 0, 1, 1], x_scale=[dur / 30, dur / 3000, 0.05, 0.05])
        kk, ss = fk.x[2], fk.x[3]
        out['kepler_shape'] = dict(k=kk, s=ss, dt=fk.x[0], dP=fk.x[1])
        ktr = per_transit(Wk, model, T0, P, dur, kk, ss, lambda w: fk.x[0] + w['n'] * fk.x[1], max(0.5 * dur, 0.05))
        ktr = [x for x in ktr if x['dchi2'] > 9 and x['e'] < dur]
        # ---- TESS
        tl, st = T.get_lcs(T.f(r['ra']), T.f(r['dec']))
        out['tess_sectors'] = [(l['sector'], l['author'], l['exptime']) for l in tl]
        nk = np.array([x['n'] for x in ktr], float); tk = np.array([x['tc'] for x in ktr]); ek = np.array([x['e'] for x in ktr])
        # robust Kepler ephemeris (clip 5 sigma)
        m = np.ones(len(nk), bool)
        for it in range(3):
            c, cov, chi = linfit(nk[m], tk[m], ek[m])
            res_ = tk - (c[0] + c[1] * nk)
            m = np.abs(res_ / ek) < 5
        ck, covk, chik = linfit(nk[m], tk[m], ek[m])
        out['kepler_ephem'] = dict(T0=ck[0], P=ck[1], eT0=float(np.sqrt(covk[0, 0])), eP=float(np.sqrt(covk[1, 1])),
                                   cov01=float(covk[0, 1]), chi2=chik, ntr=int(m.sum()), nclip=int((~m).sum()))
        # TESS windows around Kepler-own ephemeris propagated, wide scan
        tmid = np.median(np.concatenate([l['t'] for l in tl])) + T.TBJD - T.KBJD if tl else np.nan
        ttr = []
        if tl:
            nref = int(round((tmid - ck[0]) / ck[1]))
            sprop = np.sqrt(covk[0, 0] + nref ** 2 * covk[1, 1] + 2 * nref * covk[0, 1])
            wide = wide_over if wide_over > 0 else min(max(8 * sprop, 1.5 * dur, 0.15), 0.25 * P, 1.2)
            hw2 = min(0.5 * dur + wide + max(1.0 * dur, 0.1), 0.48 * P)
            # first: global offset to recentre
            Wt = T.windows(tl, ck[0], ck[1], dur, hw2, nref)
            if Wt:
                t2 = np.concatenate([w['t'] for w in Wt]); f2 = np.concatenate([w['f'] for w in Wt]); e2 = np.concatenate([w['e'] for w in Wt])
                n2 = np.concatenate([np.full(len(w['t']), w['n']) for w in Wt]); x2 = np.concatenate([np.full(len(w['t']), w['exptime'] / 86400.) for w in Wt])
                grid = np.arange(-wide, wide + 1e-9, dur / 20)
                def chi_at(g):
                    mm = np.ones_like(t2)
                    for ex in np.unique(x2):
                        q = x2 == ex
                        mm[q] = model.flux(t2[q], ck[0] + n2[q] * ck[1] + g, kk, ss, ex)
                    return np.sum(((f2 - mm) / e2) ** 2)
                cs = np.array([chi_at(g) for g in grid])
                g0 = grid[int(np.argmin(cs))]
                out['tess_scan'] = dict(grid=grid.tolist(), dchi2=(np.sum(((f2 - 1) / e2) ** 2) - cs).tolist())
                # recentre windows on g0 and per-transit fit
                Wt = T.windows(tl, ck[0] + g0, ck[1], dur, hw2, nref)
                ttr = per_transit(Wt, model, ck[0], ck[1], dur, kk, ss, lambda w: g0, max(0.6 * dur, 0.04))
                # per-sector stacked times
                secs = {}
                for w in Wt:
                    secs.setdefault(w['sector'], []).append(w)
                out['tess_sector_times'] = []
                for sc, ws in secs.items():
                    ts = np.concatenate([w['t'] for w in ws]); fs = np.concatenate([w['f'] for w in ws]); es = np.concatenate([w['e'] for w in ws])
                    ns = np.concatenate([np.full(len(w['t']), w['n']) for w in ws]); ex = ws[0]['exptime'] / 86400.
                    def rs(p):
                        return (fs - model.flux(ts, ck[0] + ns * ck[1] + p[0], kk, ss, ex)) / es
                    lg = np.arange(g0 - 0.6 * dur, g0 + 0.6 * dur, dur / 30)
                    g1 = lg[int(np.argmin([np.sum(rs([x]) ** 2) for x in lg]))]
                    fsx = least_squares(rs, [g1], x_scale=[dur / 30])
                    ch = float(np.sum(fsx.fun ** 2)); cv = np.linalg.pinv(fsx.jac.T @ fsx.jac) * max(ch / max(len(ts) - 1, 1), 1)
                    nmid = float(np.mean([w['n'] for w in ws]))
                    out['tess_sector_times'].append(dict(sector=int(sc), n=nmid, oc=float(fsx.x[0]), e=float(np.sqrt(cv[0, 0])),
                                                         dchi2=float(np.sum(((fs - 1) / es) ** 2) - ch), ntr=len(ws)))
                # folded data for plot
                ph = t2 - (ck[0] + n2 * ck[1] + g0)
                out['_fold'] = (ph, f2)
        out['kepler_times'] = ktr
        out['tess_times'] = [x for x in ttr]
        # ---- O-C analysis relative to own Kepler ephemeris
        def oc(x):
            return x['tc'] - (ck[0] + x['n'] * ck[1])
        sel_t = [x for x in ttr if x['dchi2'] > 16]
        if out.get('tess_sector_times'):
            ts_ = [x for x in out['tess_sector_times'] if x['dchi2'] > 16]
            n_all = np.concatenate([nk[m], [x['n'] for x in ts_]]); t_all = np.concatenate([tk[m], [ck[0] + x['n'] * ck[1] + x['oc'] for x in ts_]])
            e_all = np.concatenate([ek[m], [x['e'] for x in ts_]])
            if len(ts_) >= 1:
                c1, cv1, ch1 = linfit(n_all, t_all, e_all)
                c2, cv2, ch2 = linfit(n_all, t_all, e_all, quad=True)
                out['combined'] = dict(lin=dict(T0=c1[0], P=c1[1], eT0=float(np.sqrt(cv1[0, 0])), eP=float(np.sqrt(cv1[1, 1])), chi2=ch1),
                                       quad=dict(c=c2.tolist(), e=np.sqrt(np.diag(cv2)).tolist(), chi2=ch2), N=len(n_all),
                                       tess_oc_mean=float(np.average([x['oc'] for x in ts_], weights=[1 / x['e'] ** 2 for x in ts_])),
                                       tess_oc_err=float(1 / np.sqrt(np.sum([1 / x['e'] ** 2 for x in ts_]))),
                                       sprop=float(sprop))
                # Pdot from quadratic: t = c0 + c1 n + c2 n^2 -> dP/dn = 2 c2 ; Pdot = 2 c2 / P
                out['combined']['Pdot_ms_per_yr'] = float(2 * c2[2] / c2[1] * 86400e3 * 365.25)
                out['combined']['ePdot_ms_per_yr'] = float(2 * np.sqrt(cv2[2, 2]) / c2[1] * 86400e3 * 365.25)
        # ---- plot
        try:
            fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
            okc = [oc(x) * 1440 for x in ktr]
            ax[0].errorbar([x['n'] for x in ktr], okc, [x['e'] * 1440 for x in ktr], fmt='.', ms=3, color='k', alpha=.6, label='Kepler (own)')
            if ttr:
                ax[0].errorbar([x['n'] for x in sel_t], [oc(x) * 1440 for x in sel_t], [x['e'] * 1440 for x in sel_t], fmt='.', color='C1', alpha=.6, label='TESS per-transit')
            for x in out.get('tess_sector_times', []):
                if x['dchi2'] > 16:
                    ax[0].errorbar(x['n'], x['oc'] * 1440, x['e'] * 1440, fmt='s', color='C3', ms=5)
            ax[0].set_xlabel('epoch'); ax[0].set_ylabel('O-C vs own Kepler ephem [min]'); ax[0].legend(fontsize=7)
            ax[0].set_title(f"{koi} {r['kepler_name']} P={P:.5f}")
            if out.get('tess_scan'):
                ax[1].plot(np.array(out['tess_scan']['grid']) * 1440, out['tess_scan']['dchi2'], 'k-')
                ax[1].set_xlabel('TESS global offset [min]'); ax[1].set_ylabel('dchi2')
            if out.get('_fold'):
                ph, fl = out['_fold']
                o = np.argsort(ph)
                ax[2].plot(ph * 24, fl, ',', color='0.6')
                bw = dur / 12
                bins = np.arange(ph.min(), ph.max(), bw)
                idx = np.digitize(ph, bins)
                bm = [np.median(fl[idx == i]) if (idx == i).sum() > 3 else np.nan for i in range(1, len(bins))]
                ax[2].plot((bins[:-1] + bw / 2) * 24, bm, 'r.-')
                xm = np.linspace(ph.min(), ph.max(), 2000)
                ax[2].plot(xm * 24, model.flux(xm, 0, kk, ss, None), 'b-', lw=1)
                lo = np.nanpercentile(fl, 0.5); ax[2].set_ylim(min(lo, 1 - 1.6 * (rp * kk) ** 2), 1 + 0.5 * (1 - lo) + 1e-4)
                ax[2].set_xlabel('hours from best TESS time'); ax[2].set_title('TESS folded (Kepler-shape model)')
            fig.tight_layout(); fig.savefig(os.path.join(od, f'{koi}.png'), dpi=80); plt.close(fig)
        except Exception as ex:
            out['plot_err'] = repr(ex)
        out.pop('_fold', None)
        out['sec'] = round(time.time() - t0, 1)
        with open(os.path.join(od, f'{koi}.json'), 'w') as fo:
            json.dump(out, fo, default=float)
        print(koi, out['sec'], out.get('combined', {}).get('Pdot_ms_per_yr'), flush=True)


if __name__ == '__main__':
    main()
