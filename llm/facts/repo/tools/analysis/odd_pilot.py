#!/usr/bin/env python3
"""Odd-transit pilot driver. One JSON line per (star, mode, flip[, injection]).

  odd_pilot.py ttv   --list L --cache C --out O.jsonl [--invert] [--known all_known_signals.csv]
  odd_pilot.py inj   --list L --cache C --out O.jsonl --n N --seed S
  odd_pilot.py cbp   --list L --cache C --out O.jsonl [--invert] --known all_known_signals.csv
  odd_pilot.py comet --list L --cache C --out O.jsonl [--invert] [--known ...]

ttv: quasi-periodic (QATS) spectra 2-300 d, consecutive spacings within +-max(1.5 % P, duration),
     durations 1.5-12 h; per duration a z-spectrum (QATS MES against the running median / MAD of the
     star's own spectrum over +-0.15 dex in period), so stars and periods are comparable. For known
     KOI periods also the strictly periodic fold MES (the baseline).
inj: box transits with sinusoidal timing wobbles injected into quiet stars; strictly periodic fold
     MES at the true period vs the QATS z near the true period.
cbp: eclipses of the binary found by folding at the EB period and masked (+ padding), then single
     events and a QATS spectrum 10-500 d with +-5 % spacing tolerance.
comet: matched filter with an exocomet profile (sharp ingress, exponential egress, tau 0.1-1 d) and
     with its mirror image; events ranked by comet SES, with asymmetry = comet SES - mirror SES.
     For known short periods also per-transit depth scatter (chi2/dof) and the post-egress deficit
     of the fold (disintegrating-planet tails).
"""
import argparse, csv, json, math, os, sys, random
from multiprocessing import Pool
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import odd_transits as ot  # noqa: E402

CAD = ot.CAD
TTV_DURS = [1.5, 2.5, 3.5, 5.0, 7.0, 9.0, 12.0]
CBP_DURS = [3.0, 5.0, 7.0, 10.0, 14.0]
# Comet-tail decay times. Longer tails (0.5, 1 d) were tried after review: their 4-8 d templates overlap the 3-day
# running-median trend and pick up starspot variability (22 of 60 quiet stars gave a lopsided dip at SES >= 15,
# and KIC 3542116's published dips fell in rank), so they are left out.
TAUS = [0.1, 0.25]


def load_known(path):
    known = {}
    eb = {}
    if not path:
        return known, eb
    for r in csv.DictReader(open(path)):
        try:
            k = int(r['kic']); p = float(r['period_d'])
        except ValueError:
            continue
        if r['source'] == 'KOI':
            known.setdefault(k, []).append((r['label'], r['disposition'], p,
                                            float(r['epoch_bkjd'] or 'nan'), float(r['duration_h'] or 'nan')))
        if r['source'] == 'EB_Kirk2016' or (r['source'] == 'KOI' and r['disposition'] == 'FALSE POSITIVE'):
            eb.setdefault(k, []).append(p)
    return known, eb


def zspec(P, m, halfdex=0.15):
    P = np.asarray(P); m = np.asarray(m)
    lp = np.log10(P)
    z = np.full(m.size, np.nan)
    for i in range(m.size):
        w = np.abs(lp - lp[i]) <= halfdex
        if w.sum() < 8:
            continue
        x = m[w]; med = np.median(x); mad = 1.4826 * np.median(np.abs(x - med))
        if mad > 0:
            z[i] = (m[i] - med) / mad
    return z


def prep(kic, cache, invert, window, mask_fn=None, inject=None):
    t, f = ot.load(kic, cache, invert=invert)
    if inject is not None:
        f = f * inject(t)
    tg, fg = ot.to_grid(t, f)
    mask = mask_fn(tg, fg) if mask_fn else None
    r = ot.detrend(tg, fg, window, mask=mask, clip_sign=-1 if invert else 1)
    return tg, r, mask


def spectrum_summary(sp, keep_top=5):
    P = [x[0] for x in sp]; m = [x[1] for x in sp]; n = [x[2] for x in sp]
    z = zspec(P, m)
    order = np.argsort(np.where(np.isfinite(z), -z, np.inf))
    top = []
    for i in order[:keep_top]:
        if np.isfinite(z[i]):
            top.append({'P': round(P[i], 4), 'mes': round(m[i], 2), 'z': round(float(z[i]), 2), 'n': n[i]})
    return P, m, z, top


def near(P, z, p0, tol):
    best = -np.inf
    for p, zz in zip(P, z):
        if np.isfinite(zz) and abs(p - p0) <= tol:
            best = max(best, zz)
    return best


# ---------------------------------------------------------------- ttv
def run_ttv(args_tuple):
    kic, cache, invert, known = args_tuple
    try:
        tg, r, _ = prep(kic, cache, invert, 2.0)
    except Exception as e:
        return {'kic': kic, 'mode': 'ttv', 'invert': invert, 'error': repr(e)}
    res = {'kic': kic, 'mode': 'ttv', 'invert': invert, 'durs': {}}
    kp = [(lab, disp, p) for lab, disp, p, *_ in known.get(kic, []) if 2 <= p <= 300]
    kres = {lab: {'P': p, 'disp': disp, 'fold_mes': -1e9, 'qats_z': -1e9, 'qats_mes': -1e9} for lab, disp, p in kp}
    best = {'z': -np.inf}
    for dh in TTV_DURS:
        nd = max(1, int(round(dh / 24 / CAD)))
        s, _ = ot.ses(r, np.ones(nd))
        valid = np.isfinite(s)
        sp = ot.qats_spectrum(s, valid, 2.0, 300.0, 0.015, nd * CAD)
        P, m, z, top = spectrum_summary(sp)
        res['durs'][str(dh)] = top
        if top and top[0]['z'] > best['z']:
            best = dict(top[0], dur_h=dh)
        for lab, disp, p in kp:
            tol = max(0.02 * p, nd * CAD)
            zq = near(P, z, p, tol)
            mq = max([mm for pp, mm in zip(P, m) if abs(pp - p) <= tol] or [-1e9])
            fm = ot.fold_mes(s, valid, p, dur_d=nd * CAD)[0]
            k = kres[lab]
            k['fold_mes'] = max(k['fold_mes'], round(fm, 2))
            if zq > k['qats_z']:
                k['qats_z'] = round(float(zq), 2); k['qats_mes'] = round(mq, 2); k['qats_dur_h'] = dh
    res['best'] = best
    res['known'] = kres
    return res


# ---------------------------------------------------------------- injections
def run_inj(a):
    kic, cache, P, dh, mes_target, amp_dur, pttv_n, phase, seed = a
    rng = np.random.default_rng(seed)
    try:
        tg, r0, _ = prep(kic, cache, False, 2.0)
    except Exception as e:
        return {'kic': kic, 'mode': 'inj', 'error': repr(e)}
    nd = max(1, int(round(dh / 24 / CAD)))
    D = nd * CAD
    _, dep0 = ot.ses(r0, np.ones(nd))
    sig_box = 1.4826 * np.nanmedian(np.abs(dep0 - np.nanmedian(dep0)))
    t_lo, t_hi = tg[0], tg[-1]
    t0 = t_lo + rng.uniform(0, P)
    ntr = int((t_hi - t0) / P) + 1
    n = np.arange(ntr)
    A = amp_dur * D
    tt = t0 + n * P + A * np.sin(2 * np.pi * n / pttv_n + phase)
    # expected number of transits with data
    have = np.isfinite(r0)
    idx = np.clip(np.round((tt - t_lo) / CAD).astype(int), 0, tg.size - 1)
    nwith = int(have[idx].sum())
    depth = mes_target * sig_box / math.sqrt(max(nwith, 1))

    def inject(t):
        m = np.ones_like(t)
        j = np.searchsorted(tt, t)
        for jj in (j - 1, j):
            ok = (jj >= 0) & (jj < tt.size)
            c = np.where(ok, tt[np.clip(jj, 0, tt.size - 1)], np.inf)
            m[np.abs(t - c) <= D / 2] = 1 - depth
        return m
    tg, r, _ = prep(kic, cache, False, 2.0, inject=inject)
    s, _ = ot.ses(r, np.ones(nd))
    valid = np.isfinite(s)
    fm = ot.fold_mes(s, valid, P, dur_d=D)[0]
    sp = ot.qats_spectrum(s, valid, 2.0, 300.0, 0.015, D)
    Ps, m, z, top = spectrum_summary(sp)
    zq = near(Ps, z, P, max(0.02 * P, D))
    return {'kic': kic, 'mode': 'inj', 'P': P, 'dur_h': dh, 'mes_target': mes_target, 'amp_dur': amp_dur,
            'amp_h': round(A * 24, 2), 'pttv_n': pttv_n, 'depth_ppm': round(depth * 1e6, 1), 'n_with': nwith,
            'fold_mes': round(fm, 2), 'qats_z': round(float(zq), 2), 'top': top[:2]}


def run_inj2(a):
    """Planted timing-wobble planets (or none, mes_target 0, for the null) scored by four methods on the
    same light curve, each as a z-score against its own spectrum over P/1.3..1.3P (+-0.1 dex):
    lin  strictly periodic fold; tol1 / tol3  fold with each transit free within +-1 / +-3 durations;
    qats  quasi-periodic chain with consecutive spacings within +-max(D/2, 0.2 % P)."""
    kic, cache, P, dh, mes_target, amp_dur, pttv_n, phase, seed, invert = a
    rng = np.random.default_rng(seed)
    try:
        tg, r0, _ = prep(kic, cache, invert, 2.0)
    except Exception as e:
        return {'kic': kic, 'mode': 'inj2', 'error': repr(e)}
    nd = max(1, int(round(dh / 24 / CAD)))
    D = nd * CAD
    _, dep0 = ot.ses(r0, np.ones(nd))
    sig_box = 1.4826 * np.nanmedian(np.abs(dep0 - np.nanmedian(dep0)))
    t0 = tg[0] + rng.uniform(0, P)
    n = np.arange(int((tg[-1] - t0) / P) + 1)
    A = amp_dur * D
    tt = t0 + n * P + A * np.sin(2 * np.pi * n / pttv_n + phase)
    have = np.isfinite(r0)
    idx = np.clip(np.round((tt - tg[0]) / CAD).astype(int), 0, tg.size - 1)
    nwith = int(have[idx].sum())
    depth = mes_target * sig_box / math.sqrt(max(nwith, 1))
    r = r0
    if mes_target > 0:
        def inject(t):
            m = np.ones_like(t)
            j = np.searchsorted(tt, t)
            for jj in (j - 1, j):
                ok = (jj >= 0) & (jj < tt.size)
                c = np.where(ok, tt[np.clip(jj, 0, tt.size - 1)], np.inf)
                m[np.abs(t - c) <= D / 2] = 1 - depth
            return m
        tg, r, _ = prep(kic, cache, invert, 2.0, inject=inject)
    s, _ = ot.ses(r, np.ones(nd))
    valid = np.isfinite(s)
    lo, hi = P / 1.3, P * 1.3
    tol = max(0.01 * P, D)
    out = {'kic': kic, 'mode': 'inj2', 'invert': invert, 'P': P, 'dur_h': dh, 'mes_target': mes_target,
           'amp_dur': amp_dur, 'amp_h': round(A * 24, 2), 'pttv_n': pttv_n, 'depth_ppm': round(depth * 1e6, 1),
           'n_with': nwith}
    for name, k in (('lin', 0), ('tol1', nd), ('tol3', 3 * nd)):
        Ps, M = ot.fold_spectrum(s, valid, lo, hi, max(D, 2 * k * CAD), tol_cad=k)
        z = zspec(Ps, M, halfdex=0.1)
        w = np.abs(Ps - P) <= tol + k * CAD
        out[name + '_z'] = round(float(np.nanmax(z[w])), 2) if w.any() else None
        out[name + '_mes'] = round(float(np.max(M[w])), 2) if w.any() else None
    sp = ot.qats_spectrum(s, valid, lo, hi, 0.002, D / 2)
    Pq = [x[0] for x in sp]; mq = [x[1] for x in sp]
    zq = zspec(Pq, mq, halfdex=0.1)
    out['qats_z'] = round(float(near(Pq, zq, P, tol)), 2)
    return out


# ---------------------------------------------------------------- circumbinary
def eclipse_mask_fn(p_eb, invert=False):
    def fn(tg, fg):
        # eclipses are found on the un-flipped curve, so the flipped control masks the same cadences
        r = ot.detrend(tg, 2.0 - fg if invert else fg, 3.0)
        ok = np.isfinite(r)
        nb = max(50, int(p_eb / CAD))
        nb = min(nb, 4000)
        ph = ((tg - tg[0]) / p_eb) % 1.0
        b = np.minimum((ph * nb).astype(int), nb - 1)
        med = np.full(nb, np.nan)
        for i in range(nb):
            x = r[ok & (b == i)]
            if x.size >= 3:
                med[i] = np.median(x)
        g = np.isfinite(med)
        s = 1.4826 * np.median(np.abs(med[g] - np.median(med[g])))
        ecl = g & (med < -5 * s)
        # also catch shallow broad secondary: 3-bin smoothed
        sm = np.convolve(np.where(g, med, 0), np.ones(3) / 3, mode='same')
        ecl |= g & (sm < -6 * s / math.sqrt(3))
        # pad each eclipse phase by max(0.15 d, 30 % of its width)
        pad_bins = max(1, int(math.ceil(0.15 / (p_eb / nb))))
        e = ecl.copy()
        idx = np.flatnonzero(ecl)
        for i in idx:
            for d in range(-pad_bins, pad_bins + 1):
                e[(i + d) % nb] = True
        # widen by 30 % of each run's length
        out = e.copy()
        runs = np.flatnonzero(np.diff(np.concatenate([[0], e.astype(int), [0]])))
        for a, c in zip(runs[::2], runs[1::2]):
            w = int(math.ceil(0.3 * (c - a)))
            for d in range(a - w, c + w):
                out[d % nb] = True
        return out[b]
    return fn


def edge_mask(r, edge_d=0.5, gap_d=0.25):
    """True within edge_d days of the start or end of a continuous data segment (gaps > gap_d split
    segments): the running-median trend is least reliable there."""
    v = np.isfinite(r)
    e = np.zeros(r.size, bool)
    idx = np.flatnonzero(v)
    if idx.size == 0:
        return e
    br = np.flatnonzero(np.diff(idx) > gap_d / CAD)
    ne = int(edge_d / CAD)
    for seg in np.split(idx, br + 1):
        e[seg[0]: seg[0] + ne] = True
        e[max(seg[-1] - ne, 0): seg[-1] + 1] = True
    return e


def events(s_by_dur, tg, min_sep=1.0, k=15, edge=None):
    """Merge per-duration SES series into a list of separate events (best duration each); events
    whose centre is in `edge` are skipped (reported in the count only)."""
    stack = np.vstack([np.where(np.isfinite(s), s, -np.inf) for s in s_by_dur.values()])
    if edge is not None:
        stack[:, edge] = -np.inf
    durs = list(s_by_dur.keys())
    smax = stack.max(axis=0); arg = stack.argmax(axis=0)
    order = np.argsort(-smax)
    taken = []
    sep = int(min_sep / CAD)
    blocked = np.zeros(smax.size, bool)
    for i in order:
        if not np.isfinite(smax[i]) or len(taken) >= k:
            break
        if blocked[i]:
            continue
        taken.append({'t': round(float(tg[i]), 3), 'ses': round(float(smax[i]), 2), 'dur_h': durs[arg[i]]})
        blocked[max(0, i - sep): i + sep + 1] = True
    return taken


def run_cbp(a):
    kic, cache, invert, p_eb, truth = a
    try:
        tg, r, mask = prep(kic, cache, invert, 2.5, mask_fn=eclipse_mask_fn(p_eb, invert))
    except Exception as e:
        return {'kic': kic, 'mode': 'cbp', 'invert': invert, 'error': repr(e)}
    masked_frac = float(np.mean(mask)) if mask is not None else 0.0
    sdur = {}
    for dh in CBP_DURS:
        nd = max(1, int(round(dh / 24 / CAD)))
        s, _ = ot.ses(r, np.ones(nd))
        sdur[dh] = s
    ev = events(sdur, tg, edge=edge_mask(r))
    # QATS on the max-over-durations SES (circumbinary durations change from transit to transit)
    smax = np.nanmax(np.vstack([np.where(np.isfinite(s), s, np.nan) for s in sdur.values()]), axis=0)
    valid = np.isfinite(smax)
    pmin = max(10.0, 3.0 * p_eb)
    sp = ot.qats_spectrum(smax, valid, pmin, 500.0, 0.05, 0.5)
    P, m, z, top = spectrum_summary(sp, keep_top=5)
    chain = []
    if sp and top:
        b = min(sp, key=lambda x: abs(x[0] - top[0]['P']))
        chain = [round(float(tg[c]), 2) for c in b[3] if valid[c] and smax[c] > 3]
    out = {'kic': kic, 'mode': 'cbp', 'invert': invert, 'p_eb': p_eb, 'masked_frac': round(masked_frac, 3),
           'events': ev, 'qats_top': top, 'qats_chain_strong': chain}
    if truth:
        tt = np.array(truth)
        hits = []
        for e in ev:
            d = np.min(np.abs(tt - e['t'])) if tt.size else 99
            hits.append(bool(d <= 0.5))
        out['event_is_truth'] = hits
        # truth transits that fell in data (not masked/gap) and their SES
        tin = []
        for t in tt:
            i = int(round((t - tg[0]) / CAD))
            if 0 <= i < smax.size:
                lo, hi = max(0, i - 12), min(smax.size, i + 13)
                w = smax[lo:hi]
                tin.append(round(float(np.nanmax(w)), 2) if np.isfinite(w).any() else None)
            else:
                tin.append(None)
        out['truth_ses'] = tin
    return out


# ---------------------------------------------------------------- comets / disintegrating
def run_comet(a):
    kic, cache, invert, kp = a
    try:
        tg, r, _ = prep(kic, cache, invert, 3.0)
    except Exception as e:
        return {'kic': kic, 'mode': 'comet', 'invert': invert, 'error': repr(e)}
    sc, sm = {}, {}
    for tau in TAUS:
        k = ot.comet_kernel(tau)
        # centre the kernel so its reported time is the ingress: pad on the left with zeros
        kk = np.concatenate([np.zeros(k.size), k])
        sc[tau], _ = ot.ses(r, kk)
        sm[tau], _ = ot.ses(r, kk[::-1])
    ev = events(sc, tg, min_sep=2.0, k=15, edge=edge_mask(r))
    for e in ev:
        i = int(round((e['t'] - tg[0]) / CAD))
        e['mirror_ses'] = round(float(np.nanmax([sm[tau][i] for tau in TAUS])), 2)
        e['asym'] = round(e['ses'] - e['mirror_ses'], 2)
        e['tau_d'] = e.pop('dur_h')
    out = {'kic': kic, 'mode': 'comet', 'invert': invert, 'events': ev}
    # disintegrating-planet metrics at known short periods
    dis = []
    for lab, disp, p, ep, dur_h in kp:
        if not (p < 5 and np.isfinite(ep)):
            continue
        D = max(dur_h / 24, 0.04) if np.isfinite(dur_h) else 0.06
        ph = ((tg - ep + 0.5 * p) % p) - 0.5 * p
        ok = np.isfinite(r)
        ep_n = np.round((tg - ep) / p).astype(int)
        intr = ok & (np.abs(ph) <= D / 2)
        oot = ok & (np.abs(ph) > D) & (np.abs(ph) < 3 * D)
        sig = 1.4826 * np.median(np.abs(r[oot] - np.median(r[oot])))
        deps, errs = [], []
        for e_ in np.unique(ep_n[intr]):
            w = intr & (ep_n == e_)
            if w.sum() >= max(2, int(0.6 * D / CAD)):
                deps.append(-np.mean(r[w])); errs.append(sig / math.sqrt(w.sum()))
        deps = np.array(deps); errs = np.array(errs)
        if deps.size < 10:
            continue
        mu = np.average(deps, weights=1 / errs**2)
        chi2 = float(np.sum(((deps - mu) / errs) ** 2) / (deps.size - 1))
        pre = ok & (ph > -2.5 * D) & (ph < -1.0 * D)
        post = ok & (ph > 1.0 * D) & (ph < 2.5 * D)
        dpost = float(np.mean(r[pre]) - np.mean(r[post]))   # >0: post-egress deficit (tail)
        epost = sig * math.sqrt(1 / pre.sum() + 1 / post.sum())
        dis.append({'label': lab, 'P': p, 'depth_ppm': round(mu * 1e6, 1), 'n': int(deps.size),
                    'depth_chi2dof': round(chi2, 2), 'post_deficit_ppm': round(dpost * 1e6, 1),
                    'post_deficit_sig': round(dpost / epost, 2)})
    out['disint'] = dis
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['ttv', 'inj', 'inj2', 'cbp', 'comet'])
    ap.add_argument('--list', required=True); ap.add_argument('--cache', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--invert', action='store_true')
    ap.add_argument('--known'); ap.add_argument('--truth')
    ap.add_argument('--n', type=int, default=200); ap.add_argument('--seed', type=int, default=20261216)
    ap.add_argument('--procs', type=int, default=4)
    a = ap.parse_args()
    kics = [int(x) for x in open(a.list).read().split()]
    known, eb = load_known(a.known)
    if a.mode == 'ttv':
        jobs = [(k, a.cache, a.invert, known) for k in kics]; fn = run_ttv
    elif a.mode == 'inj':
        rng = random.Random(a.seed)
        jobs = []
        for i in range(a.n):
            jobs.append((rng.choice(kics), a.cache, rng.choice([6.0, 15.0, 40.0, 90.0]),
                         rng.choice([2.5, 5.0]), rng.choice([7.0, 9.0, 12.0, 16.0]),
                         rng.choice([0.0, 1.0, 3.0, 6.0]), rng.choice([10, 25, 60]),
                         rng.uniform(0, 2 * math.pi), a.seed * 1000 + i))
        fn = run_inj
    elif a.mode == 'inj2':
        rng = random.Random(a.seed)
        jobs = []
        for i in range(a.n):
            null = i % 3 == 0                      # one in three: nothing planted (half of those flipped)
            jobs.append((rng.choice(kics), a.cache, rng.choice([6.0, 15.0, 40.0, 90.0]), rng.choice([2.5, 5.0]),
                         0.0 if null else rng.choice([8.0, 10.0, 14.0, 20.0]),
                         rng.choice([0.0, 1.0, 2.0, 4.0]), rng.choice([10, 25, 60]),
                         rng.uniform(0, 2 * math.pi), a.seed * 1000 + i, null and (i % 2 == 1)))
        fn = run_inj2
    elif a.mode == 'cbp':
        truth = {}
        if a.truth:
            for r in csv.DictReader(open(a.truth)):
                if r['kind'] in ('primary', 'secondary'):
                    truth.setdefault(int(r['kic']), []).append(float(r['time_bkjd']))
        jobs = []
        for k in kics:
            ps = [p for p in eb.get(k, []) if p > 0.3]
            if not ps:
                print(f'{k}: no EB period, skipped', file=sys.stderr); continue
            jobs.append((k, a.cache, a.invert, min(ps, key=lambda p: abs(p - np.median(ps))), sorted(set(truth.get(k, [])))))
        fn = run_cbp
    else:
        jobs = [(k, a.cache, a.invert, known.get(k, [])) for k in kics]; fn = run_comet
    with Pool(a.procs) as pool, open(a.out, 'a') as fo:
        for res in pool.imap_unordered(fn, jobs):
            fo.write(json.dumps(res) + '\n'); fo.flush()
            print(res.get('kic'), res.get('error', 'ok'), file=sys.stderr, flush=True)


if __name__ == '__main__':
    main()
