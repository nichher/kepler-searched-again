#!/usr/bin/env python3
"""Null signal templates (NST; Robnik & Seljak 2025, PNAS 122, doi:10.1073/pnas.2513927122) on the search's
own fold inputs: a star-specific false-alarm probability for one detection.

Each NST is the periodic template with transit j moved by delta_j(P) = (-1)^j [(1-u_j) a + u_j b] tauK(P)
(paper Eq. 2: a = 2, b = (Pmin/2)/tauK(Pmin), Pmin = 2 d, u_j ~ U(0,1) fixed per template, tauK the
central-transit duration of a circular orbit for the star's mean density). The real light curve is
refolded with each NST exactly as the search folds it (nst_fold.c mirrors src/kfold.c: same period grid,
lags, rounding, minSes, MES = sum corr / sqrt(sum norm^2)), and the NST statistic is the maximum MES over the
same trial durations, periods and phases. The detection and other known signals are masked first (as
kr_search masks a detection between passes, and as the paper removes candidates before the NST search).

The NST search covers a window: periods within +-W (default 1%) of the detection's period, the trial durations
within a factor dur_factor of its duration (0 = all), every phase. From N templates (default 1000):
  * FAP_local = (1 + #{NST max >= MES}) / (N + 1): the period known in advance (no look-elsewhere), and its
    GEV-tail version (generalised extreme value fit to the N window maxima).
  * FAP_star: the paper maximises each NST over the whole search (all periods, durations, phases). That is
    ~7e10 (period, phase) templates per star, beyond CPU budgets, so the whole search is treated as
    R = templates(all) / templates(window) independent windows: FAP_star = 1 - (1 - S_w(MES))^R, S_w the GEV
    tail of the window maxima. tests: noise stars' own strongest detections get uniform FAP_star (validation).
  * FAP_survey: the paper's multiplicity penalty (log N_stars added to the null's log B ~ MES^2 / 2), i.e.
    1 - (1 - S_w(sqrt(MES^2 - 2 ln N_stars)))^R; and the plain 1 - (1 - FAP_star)^N_stars.
Bootstrap (resampling the N maxima) gives 16-84% ranges for the GEV-based numbers.

Usage:
  nst.py run CONFIG.json            # resumable: one npz per chunk of templates in the config's out dir
  nst.py summary CONFIG.json        # -> out/summary.json (and prints it)
CONFIG keys: dump (fold-input dir from dump_star.sh), out, P (d), epoch (MJD), dur (h), masks ([[P, epoch,
dur], ...] other signals), rho (g/cm3), n_nst (1000), chunk (25), seed, window (0.01), dur_factor (0),
n_stars (survey size, 200038), mask_self (true), find_epoch (false: the detection is the periodic maximum
in the window), mes_override."""
import ctypes, glob, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KF_ONE = float(1 << 40)
G = 6.674e-11


def lib():
    so = os.environ.get('NST_SO') or os.path.join(HERE, 'nst_fold.so')
    src = os.path.join(HERE, 'nst_fold.c')
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        if os.system(f'gcc -O3 -march=native -fopenmp -shared -fPIC {src} -o {so}') != 0:
            raise SystemExit('cannot build nst_fold.so')
    L = ctypes.CDLL(so)
    f = L.nst_fold
    P = np.ctypeslib.ndpointer
    f.argtypes = [P(np.float32), P(np.float32), ctypes.c_int32, P(np.int64), ctypes.c_int32, ctypes.c_int64,
                  ctypes.c_int32, P(np.float64), ctypes.c_void_p, ctypes.c_int32, ctypes.c_int32,
                  ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p,
                  ctypes.c_void_p, ctypes.c_void_p]
    f.restype = ctypes.c_int
    return f


def to_q(x):
    return np.int64(np.round(np.asarray(x, dtype=np.float64) * KF_ONE)) if np.ndim(x) == 0 else \
        np.round(np.asarray(x, dtype=np.float64) * KF_ONE).astype(np.int64)


def read_meta(d):
    m = {}
    for line in open(os.path.join(d, 'meta.txt')):
        f = line.split()
        if len(f) >= 2:
            try: m[f[0]] = float(f[1])
            except ValueError: pass
    return m


def grid(dur_h, cph, cpd, n_lc, n_sr, rho=0.95, sr=3, minp_d=0.5, duty=0.16, maxp_d=0):
    """kr_search.cu grid() with DR25 parameters (compute_search_periods.m): periods in samples, step."""
    dur_cad = dur_h * cph * sr
    minP = max((dur_h / 24.0) / duty, minp_d) * cpd * sr
    maxP_d = min(((dur_h / 24.0) / 0.01696) ** 3, (math.ceil(n_lc / 2.0) - 1.0) / cpd)
    if maxp_d > 0: maxP_d = min(maxP_d, maxp_d)      # KR_MAX_PERIOD (KBonus sources)
    maxP = maxP_d * cpd * sr
    maxSep = 4.0 * (1.0 - rho) * dur_cad
    step = min((1.0 - rho) * dur_cad, 1.0)
    p, P = [], minP
    while P <= maxP:
        p.append(P)
        nT = math.ceil(n_sr / P); dP = min(maxSep / nT, 1.0)
        P = math.ceil(P) if (dP == 1.0 and P < math.ceil(P)) else P + dP
    return np.array(p), step


def tauk_days(P_d, rho_cgs):
    """central-transit duration of a circular orbit (paper: tauK = (3P / (pi^2 G rho))^(1/3))"""
    return (3 * P_d * 86400 / (math.pi ** 2 * G * rho_cgs * 1000.0)) ** (1 / 3) / 86400


class Star:
    def __init__(self, cfg):
        self.cfg = cfg
        d = cfg['dump']
        m = read_meta(d)
        self.m = m
        self.cph, self.cpd, self.n = m['cph'], m['cpd'], int(m['ncad'])
        self.nsr = 3 * self.n
        self.t0, self.t0s = m['t0mjd'], m.get('t0start_mjd', m['t0mjd'] - 0.5 / m['cpd'])
        self.minses = int(m.get('minses', 3)); self.rho_grid = m.get('rho', 0.95)
        self.durs = np.fromfile(os.path.join(d, 'durations.f64'))
        self.maxp_d = 0.0
        ev = os.path.join(d, 'nst_env.txt')
        if os.path.exists(ev):
            for line in open(ev):
                if line.startswith('max_period_d'): self.maxp_d = float(line.split()[1])
        self.orig = np.array([self.t0 if (round(x * self.cph) % 2) else self.t0s for x in self.durs])
        self.c, self.nn = [], []
        for k in range(len(self.durs)):
            fc, fn = os.path.join(d, f'd{k + 1:02d}_corr.f32'), os.path.join(d, f'd{k + 1:02d}_norm.f32')
            if os.path.exists(fc):
                self.c.append(np.fromfile(fc, dtype=np.float32)); self.nn.append(np.fromfile(fn, dtype=np.float32))
            else:
                self.c.append(None); self.nn.append(None)

    def masked(self, signals):
        """copies of the fold inputs with each signal [P_d, epoch_mjd, dur_h] masked as kr_search's
        mask_detection (samples whose pulse centre is strictly within (1.5 D + d)/2 of a transit centre)"""
        cs, ns = [], []
        for k, dk in enumerate(self.durs):
            if self.c[k] is None: cs.append(None); ns.append(None); continue
            c, nn = self.c[k].copy(), self.nn[k].copy()
            for (P, E, D) in signals:
                pc = P * self.cpd * 3
                half = 0.5 * (1.5 * D + dk) * self.cph * 3
                c0 = (E - self.orig[k]) * self.cpd * 3
                c0 = c0 - math.ceil((c0 + half) / pc) * pc
                cc = c0
                while cc < self.nsr + half:
                    a = int(math.floor(cc - half)) + 1; b = int(math.ceil(cc + half)) - 1
                    a = max(a, 0); b = min(b, self.nsr - 1)
                    if b >= a: c[a:b + 1] = 0; nn[a:b + 1] = 0
                    cc += pc
            cs.append(c); ns.append(nn)
        return cs, ns


def plan(star, cfg):
    """per duration: grid, step and the window periods; template counts (window, whole search)"""
    P0 = cfg['P'] * star.cpd * 3; W = cfg.get('window', 0.01)
    fac = cfg.get('dur_factor', 0)          # 0: every trial duration; else durations within [dur/fac, dur*fac]
    out, tot_all, tot_win = [], 0.0, 0.0
    for k, dk in enumerate(star.durs):
        if star.c[k] is None: out.append(None); continue
        per, step = grid(dk, star.cph, star.cpd, star.n, star.nsr, star.rho_grid, maxp_d=star.maxp_d)
        if len(per) == 0: out.append(None); continue
        nph = np.ceil(per / step)
        tot_all += nph.sum()
        use = fac <= 0 or (cfg['dur'] / fac <= dk <= cfg['dur'] * fac)
        win = np.flatnonzero((per >= P0 * (1 - W)) & (per <= P0 * (1 + W))) if use else np.zeros(0, np.int64)
        tot_win += nph[win].sum()
        out.append(dict(per=per, step=step, win=win))
    return out, tot_all, tot_win


def plan_strata(star, cfg):
    """K windows (+-W) at log-spaced periods over the whole search, every trial duration; for stratum k the
    ratio R_k = templates(all durations, periods in the stratum's log-range) / templates(window k)"""
    K = cfg.get('strata', 0); W = cfg.get('window', 0.01)
    lo, hi = math.log(cfg.get('strata_pmin', 0.5)), math.log(cfg.get('strata_pmax', 730.0))
    edges = np.linspace(lo, hi, K + 1); cen = np.exp(0.5 * (edges[1:] + edges[:-1]))
    sampd = star.cpd * 3
    out, Tall, Twin = [], np.zeros(K), np.zeros(K)
    for k, dk in enumerate(star.durs):
        if star.c[k] is None: out.append(None); continue
        per, step = grid(dk, star.cph, star.cpd, star.n, star.nsr, star.rho_grid, maxp_d=star.maxp_d)
        if len(per) == 0: out.append(None); continue
        nph = np.ceil(per / step); lp = np.log(per / sampd)
        sk = np.clip(np.searchsorted(edges, lp) - 1, 0, K - 1)
        Tall += np.bincount(sk, weights=nph, minlength=K)
        wins = []
        for i in range(K):
            P0 = cen[i] * sampd
            w = np.flatnonzero((per >= P0 * (1 - W)) & (per <= P0 * (1 + W)))
            Twin[i] += nph[w].sum(); wins.append(w)
        out.append(dict(per=per, step=step, wins=wins))
    return out, cen, Tall, Twin


def run_strata(cfg, fold, star, cs, ns, a, b, rho):
    K, Ns, ch = cfg.get('strata', 0), cfg.get('strata_nst', 200), cfg.get('chunk', 25)
    if K <= 0 or Ns <= 0: return
    outd = cfg['out']
    pl, cen, Tall, Twin = plan_strata(star, cfg)
    sampd = star.cpd * 3
    json.dump(dict(centers_d=cen.tolist(), T_all=Tall.tolist(), T_win=Twin.tolist()),
              open(os.path.join(outd, 'strata.json'), 'w'), indent=1)
    pmin = min(p['per'][np.concatenate(p['wins'])].min() for p in pl if p is not None and len(np.concatenate(p['wins'])))
    maxj = int(star.nsr / pmin) + 4
    for ci in range((Ns + ch - 1) // ch):
        fn = os.path.join(outd, f'strata_{ci:04d}.npz')
        if os.path.exists(fn): continue
        t1 = time.time(); nt = min(ch, Ns - ci * ch)
        u = np.random.default_rng([cfg.get('seed', 1), 99991, ci]).uniform(0, 1, size=(nt, maxj))
        smax = np.full((nt, K), -np.inf)
        for k, p in enumerate(pl):
            if p is None: continue
            idx = np.unique(np.concatenate(p['wins'])).astype(np.int64)
            if len(idx) == 0: continue
            per = p['per'][idx]; tk = tauk_days(per / sampd, rho) * sampd
            mx = np.zeros(nt * len(idx), np.float32)
            rc = fold(cs[k], ns[k], star.nsr, to_q(per), len(per), to_q(p['step']), star.minses,
                      np.ascontiguousarray(tk), u.ctypes.data, nt, maxj, a, b, 0, None, None, mx.ctypes.data, None)
            assert rc == 0, 'nst_fold failed (strata)'
            mx = mx.reshape(nt, len(idx))
            for i, w in enumerate(p['wins']):
                if len(w): smax[:, i] = np.maximum(smax[:, i], mx[:, np.searchsorted(idx, w)].max(1))
        np.savez(fn + '.tmp.npz', smax=smax); os.replace(fn + '.tmp.npz', fn)
        print(f'strata chunk {ci + 1}/{(Ns + ch - 1) // ch} {nt} NSTs x {K} windows {time.time() - t1:.1f} s', flush=True)


def run(cfg):
    fold = lib()
    star = Star(cfg)
    outd = cfg['out']; os.makedirs(outd, exist_ok=True)
    N, ch = cfg.get('n_nst', 1000), cfg.get('chunk', 25)
    pl, T_all, T_win = plan(star, cfg)
    cand = [cfg['P'], cfg['epoch'], cfg['dur']]
    others = [list(x) for x in cfg.get('masks', [])]
    rho = cfg['rho']
    a = 2.0
    b = (2.0 / 2) / tauk_days(2.0, rho)
    sampd = star.cpd * 3
    maxj = int(star.nsr / (cfg['P'] * (1 - cfg.get('window', 0.01)) * sampd)) + 4
    # periodic statistic: other signals masked, the detection itself not
    pfile = os.path.join(outd, 'periodic.json')
    if not os.path.exists(pfile):
        cs, ns = star.masked(others)
        best = dict(mes=-1)
        perw = {}
        for k, p in enumerate(pl):
            if p is None or len(p['win']) == 0: continue
            per = p['per'][p['win']]
            mx = np.zeros(len(per), np.float32); lg = np.zeros(len(per), np.int64)
            rc = fold(cs[k], ns[k], star.nsr, to_q(per), len(per), to_q(p['step']), star.minses,
                      np.zeros(len(per)), None, 0, maxj, 0.0, 0.0, 1, mx.ctypes.data, lg.ctypes.data, None, None)
            assert rc == 0
            i = int(np.argmax(mx))
            perw[f'{star.durs[k]:.2f}'] = float(mx[i])
            if mx[i] > best['mes'] or (mx[i] == best['mes'] and star.durs[k] > best.get('dur', 0)):
                best = dict(mes=float(mx[i]), dur=float(star.durs[k]), P=float(per[i] / sampd),
                            epoch=float(star.orig[k] + (lg[i] / KF_ONE / 3) / star.cpd))
        json.dump(dict(best=best, per_duration=perw, T_all=T_all, T_win=T_win, R=T_all / T_win,
                       a=a, b=b, tauk_h=tauk_days(cfg['P'], rho) * 24, window=cfg.get('window', 0.01), dur_factor=cfg.get('dur_factor', 0)),
                  open(pfile, 'w'), indent=1)
        print('periodic', json.load(open(pfile))['best'], flush=True)
    if cfg.get('find_epoch'):          # the detection is the periodic maximum in the window (noise tests)
        bb = json.load(open(pfile))['best']; cand = [bb['P'], bb['epoch'], bb['dur']]
    sig = others + ([cand] if cfg.get('mask_self', True) else [])
    cs, ns = star.masked(sig)
    tk = {}
    for k, p in enumerate(pl):
        if p is None: continue
        tk[k] = tauk_days(p['per'] / sampd, rho) * sampd
    nch = (N + ch - 1) // ch
    for ci in range(nch):
        fn = os.path.join(outd, f'chunk_{ci:04d}.npz')
        if os.path.exists(fn): continue
        t1 = time.time()
        nt = min(ch, N - ci * ch)
        rng = np.random.default_rng([cfg.get('seed', 1), ci])
        u = rng.uniform(0, 1, size=(nt, maxj))
        wmax = np.full(nt, -np.inf); wdur = np.zeros(nt); wper = np.zeros(nt)
        for k, p in enumerate(pl):
            if p is None or len(p['win']) == 0: continue
            idx = p['win']; per = p['per'][idx]
            mx = np.zeros(nt * len(idx), np.float32)
            rc = fold(cs[k], ns[k], star.nsr, to_q(per), len(per), to_q(p['step']), star.minses,
                      np.ascontiguousarray(tk[k][idx]), u.ctypes.data, nt, maxj, a, b, 0, None, None,
                      mx.ctypes.data, None)
            assert rc == 0, 'nst_fold failed'
            mx = mx.reshape(nt, len(idx))
            j = mx.argmax(1); vm = mx[np.arange(nt), j]
            upd = vm > wmax
            wmax = np.where(upd, vm, wmax); wdur = np.where(upd, star.durs[k], wdur)
            wper = np.where(upd, per[j] / sampd, wper)
        np.savez(fn + '.tmp.npz', wmax=wmax, wdur=wdur, wper=wper)
        os.replace(fn + '.tmp.npz', fn)
        print(f'chunk {ci + 1}/{nch} {nt} NSTs {time.time() - t1:.1f} s  window max med {np.median(wmax):.2f}', flush=True)
    run_strata(cfg, fold, star, cs, ns, a, b, rho)


CPH, CPD, NCAD = 2.0391251008976989, 48.939002421544778, 71427     # Kepler Q1-Q17 (every KIC star's dump)
DURS = (1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5, 9.0, 10.5, 12.0, 12.5, 15.0)


def trial_counts(P, dur, window, dur_factor, centers=None, maxp_d=0.0, ncad=NCAD, cph=CPH, cpd=CPD, durs=DURS):
    """independent-trial weights of the search: a (period, lag) template counts step / pulse width (the lag grid
    oversamples the duration by pulse width / step; the period grid oversamples equally for every duration).
    Returns R_eff = trials(all) / trials(window) and, for strata centres, the per-stratum R_eff_k (all durations)."""
    nsr = 3 * ncad; sampd = cpd * 3
    tot = 0.0; win = 0.0
    K = len(centers) if centers is not None else 0
    if K:
        lc = np.log(np.asarray(centers)); half = 0.5 * (lc[1] - lc[0]) if K > 1 else 1.0
        edges = np.concatenate([lc - half, [lc[-1] + half]])
        Tk, Wk = np.zeros(K), np.zeros(K)
    for d in durs:
        per, step = grid(d, cph, cpd, ncad, nsr, maxp_d=maxp_d)
        if len(per) == 0: continue
        wt = np.ceil(per / step) * step / (d * cph * 3)
        tot += wt.sum()
        if dur_factor <= 0 or dur / dur_factor <= d <= dur * dur_factor:
            m = (per >= P * sampd * (1 - window)) & (per <= P * sampd * (1 + window)); win += wt[m].sum()
        if K:
            lp = np.log(per / sampd); sk = np.clip(np.searchsorted(edges, lp) - 1, 0, K - 1)
            Tk += np.bincount(sk, weights=wt, minlength=K)
            for i in range(K):
                m = (per >= centers[i] * sampd * (1 - window)) & (per <= centers[i] * sampd * (1 + window)); Wk[i] += wt[m].sum()
    out = dict(R_eff=tot / win if win > 0 else float('nan'))
    if K: out['R_eff_k'] = (Tk / np.maximum(Wk, 1e-300)).tolist()
    return out


def gev_fit(data):
    from scipy.stats import genextreme
    c, loc, sc = genextreme.fit(data)
    return c, loc, sc


def gev_sf(x, par):
    from scipy.stats import genextreme
    return float(genextreme.sf(x, *par))


def faps(mes, w, R, ns, par):
    """local / per-star (look-elsewhere: R windows) / survey FAPs from the window NST maxima w"""
    N = len(w)
    k = int((w >= mes).sum())
    s_loc = gev_sf(mes, par)
    star = 1 - (1 - s_loc) ** R if s_loc > 1e-12 else s_loc * R
    xs = math.sqrt(max(mes ** 2 - 2 * math.log(ns), 0.0))
    s_xs = gev_sf(xs, par); s_xs_emp = float((w >= xs).mean())
    return dict(fap_local=(1 + k) / (N + 1), fap_local_count=k, fap_local_gev=s_loc,
                fap_star=star, fap_star_emp=(1 - (1 - k / N) ** R) if k else None,
                survey_paper_x=xs, fap_survey_paper=1 - (1 - s_xs) ** R, fap_survey_paper_emp=1 - (1 - s_xs_emp) ** R,
                fap_survey=(1 - (1 - star) ** ns) if star > 1e-12 else star * ns)


def strata_global(cfg, shape0=False):
    """whole-search NST maximum from the strata: F(x) = prod_k F_k(x)^R_k, F_k a GEV fitted to stratum k's maxima"""
    outd = cfg['out']
    fs = sorted(glob.glob(os.path.join(outd, 'strata_*.npz')))
    if not fs or not os.path.exists(os.path.join(outd, 'strata.json')): return None
    meta = json.load(open(os.path.join(outd, 'strata.json')))
    sm = np.concatenate([np.load(f)['smax'] for f in fs])
    Tall, Twin = np.array(meta['T_all']), np.array(meta['T_win'])
    Reff = trial_counts(1.0, 1.0, cfg.get('window', 0.01), 0, centers=meta['centers_d'], maxp_d=cfg.get('_maxp', 0.0))['R_eff_k']
    from scipy.stats import genextreme
    comps = []
    for i in range(sm.shape[1]):
        v = sm[:, i]; v = v[np.isfinite(v)]
        if Twin[i] <= 0 or Tall[i] <= 0 or len(v) < 20: continue
        p = genextreme.fit(v, f0=0) if shape0 else genextreme.fit(v)
        comps.append((p, Reff[i], float(np.median(v)), meta['centers_d'][i]))
    def S(x):
        lf = sum(R * genextreme.logcdf(x, *p) for p, R, _, _ in comps)
        return float(-np.expm1(lf))
    grid_x = np.linspace(3, 15, 1201); sv = np.array([S(x) for x in grid_x])
    med = float(grid_x[np.argmin(np.abs(sv - 0.5))])
    info = dict(n=int(sm.shape[0]), median=med, strata=[dict(P_d=c, R=float(R), median=m) for _, R, m, c in comps])
    return S, info


def summary(cfg, quiet=False):
    outd = cfg['out']
    per = json.load(open(os.path.join(outd, 'periodic.json')))
    ch = sorted(glob.glob(os.path.join(outd, 'chunk_*.npz')))
    w = np.concatenate([np.load(f)['wmax'] for f in ch]).astype(np.float64)
    w = w[np.isfinite(w)]
    mes = cfg.get('mes_override') or per['best']['mes']
    ns = cfg.get('n_stars', 200038)
    maxp = 0.0
    ev = os.path.join(cfg['dump'], 'nst_env.txt') if cfg.get('dump') else ''
    if ev and os.path.exists(ev):
        maxp = float(open(ev).read().split()[1])
    tc = trial_counts(cfg['P'], cfg['dur'] if not cfg.get('find_epoch') else cfg['dur'], per.get('window', 0.01),
                      per.get('dur_factor', 0) or 0, maxp_d=maxp)
    R = tc['R_eff']
    par = gev_fit(w)
    out = dict(kic=cfg.get('kic'), label=cfg.get('label'), n_nst=len(w), mes=mes, periodic=per['best'], R=R,
               R_templates=per['R'],
               window=per.get('window'), dur_factor=per.get('dur_factor'), survey_n_stars=ns,
               nst_window_quantiles={str(q): float(np.quantile(w, q)) for q in (0.5, 0.9, 0.99)},
               gev=dict(c=float(par[0]), loc=float(par[1]), scale=float(par[2])))
    out.update(faps(mes, w, R, ns, par))
    s71 = gev_sf(7.1, par); out['S_R_7p1'] = 1 - (1 - s71) ** R if s71 > 1e-12 else s71 * R
    # Gumbel tail (GEV shape fixed at 0, the limit for maxima of Gaussian-like noise; steadier than a free shape)
    from scipy.stats import gumbel_r
    gp = gumbel_r.fit(w); gpar = (0.0, gp[0], gp[1])
    fg = faps(mes, w, R, ns, gpar)
    out.update(gumbel=dict(loc=float(gp[0]), scale=float(gp[1])), fap_local_gumbel=fg['fap_local_gev'],
               fap_star_gumbel=fg['fap_star'], fap_survey_paper_gumbel=fg['fap_survey_paper'], fap_survey_gumbel=fg['fap_survey'])
    s71g = gev_sf(7.1, gpar); out['S_R_7p1_gumbel'] = 1 - (1 - s71g) ** R if s71g > 1e-12 else s71g * R
    cfg = dict(cfg, _maxp=maxp)
    sgg = strata_global(cfg, shape0=True)
    if sgg:
        Sg, infog = sgg
        xs = math.sqrt(max(mes ** 2 - 2 * math.log(ns), 0.0))
        out.update(fap_star_strata_gumbel=Sg(mes), fap_survey_paper_strata_gumbel=Sg(xs), S_strata_7p1_gumbel=Sg(7.1),
                   full_nst_median_strata_gumbel=infog['median'])
    sg = strata_global(cfg)
    if sg:
        S, info = sg
        xs = math.sqrt(max(mes ** 2 - 2 * math.log(ns), 0.0))
        fs = S(mes)
        out.update(strata=info, fap_star_strata=fs, fap_survey_paper_strata=S(xs), S_strata_7p1=S(7.1),
                   fap_survey_strata=(1 - (1 - fs) ** ns) if fs > 1e-12 else fs * ns,
                   full_nst_median_strata=info['median'])
    # bootstrap spread of the GEV-extrapolated numbers
    rng = np.random.default_rng(7); bs = []
    for _ in range(cfg.get('n_boot', 100)):
        ww = rng.choice(w, len(w)); bs.append(faps(mes, ww, R, ns, gev_fit(ww)))
    for key in ('fap_local_gev', 'fap_star', 'fap_survey_paper', 'fap_survey'):
        if not bs: break
        v = np.array([b[key] for b in bs], float)
        out[key + '_p16_p84'] = [float(np.quantile(v, 0.16)), float(np.quantile(v, 0.84))]
    json.dump(out, open(os.path.join(outd, 'summary.json'), 'w'), indent=1)
    if not quiet: print(json.dumps(out, indent=1))
    return out


if __name__ == '__main__':
    cfg = json.load(open(sys.argv[2]))
    {'run': run, 'summary': summary}[sys.argv[1]](cfg)
