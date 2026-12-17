        n = np.round((ser.t - t0) / P)
        var = prior.get('sig_t', 0.0) ** 2 + (n * prior.get('sig_P', 0.0)) ** 2 + 2 * n * prior.get('cov_tp', 0.0)
        cut = np.abs(ser.t - (t0 + n * P)) < kk * np.sqrt(np.maximum(var, 0.0)) + dur
        sn = Series(ser.t[~cut], ser.r[~cut], ser.sec[~cut])
        for _ in range(n_null):
            u = rng.uniform(sep, P - sep)
            dn, en, kn = stack(sn, Pg, tg + u, dur, noise, cad, period=P)
            if not (kn > 0).any():
                continue
            nulls.append((dn, en))
            d0, e0, k0 = stack(sn, [P], [t0 + u], dur, noise, cad, period=P)
            if k0[0] > 0:
                z.append(d0[0] / e0[0])
    z = np.array(z)
    infl = max(1.0, robust_std(z)) if z.size >= 20 else 1.0
    out['error_inflation'] = float(infl); out['n_null_used'] = len(nulls); out['phase_lost'] = lost
    e = e * infl
    ew = e[has]
    e_typ = float(np.exp(np.sum(w[has] * np.log(ew)) / max(np.sum(w[has]), 1e-300))) if has.any() else np.inf
    out['e_typ'] = e_typ
    out['snr_exp'] = float(deff / e_typ) if np.isfinite(e_typ) else 0.0
    out['lbf'] = log_bf(d, e, w, deff) if has.any() else 0.0
    i = int(np.argmax(np.where(has, d / e, -np.inf))) if has.any() else 0
    out['best'] = dict(P=float(Pg[i]), t=float(tg[i]), depth=float(d[i]) if has.any() else float('nan'),
                       err=float(e[i]), n=int(k[i]))
    # depth averaged over the prior (posterior-weighted with free depth would favour noise peaks)
    if has.any():
        ww = w[has] / e[has] ** 2
        out['depth_prior_mean'] = float(np.sum(ww * d[has]) / ww.sum())
        out['depth_prior_err'] = float(1 / math.sqrt(np.sum(w[has] / np.sum(w[has]) / e[has] ** 2)))
    else:
        out['depth_prior_mean'] = out['depth_prior_err'] = float('nan')
    out['depth_ratio'] = out['best']['depth'] / deff if deff > 0 else float('nan')
    # limit on the processed depth, converted to a true (Kepler-scale) depth
    out['depth_limit'] = depth_limit(d, e, w) / att if has.any() else float('nan')
    nl = np.array([log_bf(dn, en * infl, w, deff) for dn, en in nulls])
    out['null_lbf'] = nl.tolist()
    out['null_exceed'] = int(np.sum(nl >= out['lbf']))
    out['fap'] = float((1 + out['null_exceed']) / (1 + len(nl))) if len(nl) else float('nan')
    inj = [0.0 if r is None else (log_bf(r[0], r[1] * infl, w, deff) if (r[2] > 0).any() else 0.0) for r in runs]
    out['inj_lbf'] = inj
    out['inj_rec'] = float(np.mean(np.array(inj) >= LN100)) if inj else float('nan')
    out['label'], out['note'] = verdict(out)
    return out


def _ranges(Ps, m, max_n=200):
    """Contiguous runs of trial periods where m is True, as [lo, hi] pairs (at most max_n, the longest kept)."""
    m = np.asarray(m, bool)
    if not m.any():
        return []
    d = np.diff(np.concatenate([[0], m.astype(int), [0]]))
    a, b = np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1
    if len(a) > max_n:
        keep = np.sort(np.argsort(b - a)[::-1][:max_n]); a, b = a[keep], b[keep]
    return [[round(float(Ps[i]), 3), round(float(Ps[j]), 3)] for i, j in zip(a, b)]


def analyse_single(ser, kser, t1, dur, depth, pmin, pmax, noise, cad, ksig, kdepth=None):
    """Single-transit candidate: per trial period, Kepler exclusion and TESS Bayes factor."""
    nmax_t = max(1.0, (ser.t.max() - t1) / pmin) if ser.t.size else 1.0
    step = dur / 4 / nmax_t
    Ps = np.arange(pmin, pmax, step)
    res = np.zeros(len(Ps), int)   # 0 open, 1 Kepler-excluded, 2 TESS-excluded, 3 TESS-supported
    # Kepler: a period is excluded when Kepler measured another predicted time and found it at least 5 sigma
    # shallower than the event (a measurement, not just coverage, so a real second dip keeps the period open)
    kex = np.zeros(len(Ps), bool)
    cad_k = 29.4244 / 1440
    kd = depth if kdepth is None else kdepth
    for c in range(1, int((kser.t.max() - kser.t.min()) / pmin) + 2):
        for sgn in (1, -1):
            tc = t1 + sgn * c * Ps
            d, k, no, _, _, q = measure(kser, tc, dur)
            with np.errstate(invalid='ignore'):
                e = ksig * np.sqrt(q)
                kex |= (k >= 0.5 * dur / cad_k) & (no >= 10) & np.isfinite(d) & ((kd - d) / e >= 5)
    lbf = np.zeros(len(Ps)); n_cov = np.zeros(len(Ps), int)
    if ser.t.size:
        chunk = 20000
        for j in range(0, len(Ps), chunk):
            d, e, k = stack(ser, Ps[j:j + chunk], np.full(len(Ps[j:j + chunk]), t1), dur, noise, cad)
            with np.errstate(invalid='ignore', divide='ignore'):
                lbf[j:j + chunk] = np.where(k > 0, (2 * d * depth - depth ** 2) / (2 * e ** 2), 0.0)
            n_cov[j:j + chunk] = k
    res[kex] = 1
    res[(~kex) & (lbf <= -LN100)] = 2
    res[(~kex) & (lbf >= LN100)] = 3
    allowed = ~kex
    frac = lambda m: float(m.sum() / max(allowed.sum(), 1))  # noqa: E731
    out = dict(n_trial=int(len(Ps)), frac_kepler_excluded=float(kex.mean()), frac_tess_excluded=frac(res == 2),
               frac_tess_supported=frac(res == 3), frac_tess_covered=frac(allowed & (n_cov > 0)),
               supported_periods=[round(float(p), 3) for p in Ps[res == 3][:50]],
               supported_ranges=_ranges(Ps, res == 3), excluded_ranges=_ranges(Ps, res == 2, max_n=400))
    if out['frac_tess_supported'] > 0:
        out['label'], out['note'] = 'mixed', f"TESS dips at {int((res == 3).sum())} trial periods; look by eye"
    elif out['frac_tess_excluded'] > 0.05:
        out['label'], out['note'] = "can't test", f"TESS rules out {out['frac_tess_excluded']:.0%} of the allowed periods"
    else:
        out['label'], out['note'] = "can't test", (f"TESS covers {out['frac_tess_covered']:.0%} of allowed periods but "
                                                   f"excludes {out['frac_tess_excluded']:.1%}")
    return out, Ps, res, lbf


# ------------------------------------------------------------------ detrending
def running_median(t, f, use, w, step=None):
    """Local trend: on a coarse grid, a quadratic fitted to f[use] within +-w/2 (one 4-sigma clip), evaluated at
    the grid point and interpolated. A quadratic, not a median, so curved variability is followed across
    protected windows instead of leaving a bump there (a median of the window edges is biased by the
    curvature exactly where the transits are)."""
    step = step or max(w / 10, 0.02)
    g = np.arange(t.min(), t.max() + step, step)
    tu, fu = t[use], f[use]
    a = np.searchsorted(tu, g - w / 2); b = np.searchsorted(tu, g + w / 2)
    m = np.full(len(g), np.nan)
    for i, (x, y) in enumerate(zip(a, b)):
        if y - x < 10:
            continue
        dt = (tu[x:y] - g[i]) / w; ff = fu[x:y]
        left, right = np.sum(dt < 0), np.sum(dt > 0)
        deg = 2 if min(left, right) >= 5 else (1 if min(left, right) >= 2 else 0)
        keep = np.ones(len(dt), bool)
