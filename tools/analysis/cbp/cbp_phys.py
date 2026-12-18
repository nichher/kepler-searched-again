"""Physics-based circumbinary transit-train search (v3, Phase 2), run inside cbp_search.run_star (CBP_PHYS=1).

A circumbinary planet does not transit at a fixed period: at each planet conjunction it crosses the moving
primary (and secondary), so the transit times and durations shift with the binary phase, and a slow planet can
cross the same star more than once per conjunction (Kostov et al. 2013, 2016; Martin & Fabrycky 2021). The
search here is a CB-BLS-style stack (Ofir 2008; Windemuth et al. 2019, simplified):

Geometry (coplanar, prograde, circular, edge-on; lengths in units of the binary separation a_b, so the planet
and stellar masses cancel): primary at x1 = -a1 sin(theta_b), secondary x2 = +a2 sin(theta_b),
theta_b = 2 pi (t - t_pe) / P_b, a1 = q/(1+q), a2 = 1/(1+q); planet moving linearly through conjunction,
x_p = v_p (t - t_c), v_p = 2 pi (P_p/P_b)^(2/3) / P_p. A transit across star i is a contiguous run of
|x_p - x_i| < R_i. From the folded binary light curve (cbp_search.binary_model / eclipse_windows):
R1 + R2 = pi x primary-eclipse width (phase), surface-brightness ratio J = secondary/primary eclipse depth,
mass ratio q = J^(1/2.4) (main sequence: J = (T2/T1)^4 ~ q^2.4), R2/R1 = q^0.8. q is searched over
Q_FACTORS x the estimate.

Statistic: the box SNR of cbp_search.snr_grid (per width, local robust scale) at each predicted transit, with the
box width nearest 0.85 x the predicted crossing time (mean chord), maximised within +-TAU cadences and then
re-standardised per width (median, MAD: the maximum shifts the noise up), capped at ZCAP; boxes deeper than 5 %
or overlapping a padded eclipse window are left out. Each transit's expected signal e = depth_i x sqrt(box cadences)
(depth_1 = 1, depth_2 = J); train S = sum(e z) / sqrt(sum e^2) over all predicted transits with data
(matched filter: S ~ N(0, 1) per trial for white SNRs). Per planet period, every conjunction phase is tried
(step DT); periods from max(PMIN_FAC x P_b, PMIN_D) to the data span, spaced so that the predicted times drift
by <= DT over the span. Requires >= 2 predicted transits with data, in >= 2 conjunctions. The same is run on the
flipped light curve; the S threshold comes from the flipped control (cbp_physgroup.py), per planet-period bin
(PBINS). Besides the whole train, the trains restricted to the first or the second half of the data are scored
(segment 1/2: a precessing, slightly misaligned planet transits in part of the mission only)."""
import os
import numpy as np
import numba

TAU = 6                 # cadences: SNR maximised within +-TAU of the predicted centre (absorbs the approximations)
DT = 0.12               # d: conjunction-time grid and period spacing (drift over the span)
PMIN_FAC = 4.0
PMIN_D = 10.0
Q_FACTORS = (0.6, 1.0, 1.6)
CHORD = 0.85
LMAX = 400              # longest crossing considered, cadences
MAX_DEPTH = 0.05        # boxes deeper than 5 % are eclipse residuals (as cbp_select.MAX_DEPTH): left out
ZCAP = 8.0              # per-transit SNR cap, so one or two outliers (eclipse residuals) cannot make a train
PBINS = ((0, 100), (100, 300), (300, 700), (700, 1e9))   # planet-period bins: best train and threshold per bin


def geometry(med, nb, wins, t0_phase=0.0):
    """(rsum, J, q) from the folded binary model: primary = window containing phase 0 (else the deepest)."""
    base = float(np.median(med))
    ws = []
    for a, b in wins:
        idx = np.arange(int(np.floor(a * nb)), int(np.ceil(b * nb))) % nb
        dep = (base - float(np.min(med[idx]))) / base if idx.size else 0.0
        c = np.mod(0.5 * (a + b), 1.0)
        ws.append((dep, b - a, min(c, 1 - c)))
    if not ws:
        return None
    pri = min(ws, key=lambda w: w[2]) if min(w[2] for w in ws) < 0.05 else max(ws)
    rest = [w for w in ws if w is not pri]
    J = max(w[0] for w in rest) / pri[0] if rest and pri[0] > 0 else 0.03
    J = float(min(max(J, 0.01), 1.0))
    q = float(min(max(J ** (1 / 2.4), 0.08), 1.0))
    rsum = float(min(max(np.pi * pri[1], 0.02), 0.8))
    return rsum, J, q


def star_params(rsum, J, q):
    r2r1 = q ** 0.8
    R1 = rsum / (1 + r2r1)
    return q / (1 + q), R1, 1 / (1 + q), rsum - R1, J


@numba.njit
def conj_scores(tc, vp, a1, R1, a2, R2, J, Pb, tpe, tg0, cad, Z, wl, lmap):
    """For each conjunction time tc[j]: sum e z, sum e^2 and the number of predicted transits with data.
    Star positions are tabulated once on a cadence grid (times rounded to the nearest cadence)."""
    n = tc.size
    s = np.zeros(n); w = np.zeros(n); nt = np.zeros(n, np.int32)
    nW, ng = Z.shape
    Hm = (max(a1, a2) + max(R1, R2)) / vp
    m0 = int(Hm / cad) + 2
    x0 = tc[0] - m0 * cad
    nx = int((tc[-1] - tc[0]) / cad) + 2 * m0 + 4
    X1 = np.empty(nx); X2 = np.empty(nx)
    for g in range(nx):
        ph = 2 * np.pi * (x0 + g * cad - tpe) / Pb
        X1[g] = -a1 * np.sin(ph); X2[g] = a2 * np.sin(ph)
    for j in range(n):
        gj = int(round((tc[j] - x0) / cad))
        for st in range(2):
            if st == 0:
                a, R, dep = a1, R1, 1.0
            else:
                a, R, dep = a2, R2, J
            if dep <= 0.0:
                continue
            m = int((a + R) / vp / cad) + 1
            run = 0
            k0 = 0
            for k in range(-m, m + 2):
                inside = False
                if k <= m:
                    xs = X1[gj + k] if st == 0 else X2[gj + k]
                    inside = abs(vp * k * cad - xs) < R
                if inside:
                    if run == 0:
                        k0 = k
                    run += 1
                elif run > 0:
                    L = run if run < LMAX else LMAX - 1
                    wi = lmap[L]
                    cen = tc[j] + 0.5 * (k0 + k - 1) * cad
                    gi = int(round((cen - tg0) / cad))
                    if gi >= 0 and gi < ng:
                        z = Z[wi, gi]
                        if not np.isnan(z):
                            e = dep * np.sqrt(wl[wi])
                            s[j] += e * z
                            w[j] += e * e
                            nt[j] += 1
                    run = 0
    return s, w, nt


@numba.njit
def fold_best(s, w, nt, tc0, dt, periods, imid):
    """Best (S, P, t_first, segment) over periods x conjunction phases (all periods given lie in one PBINS bin).
    Segment 0 = the whole train, 1 = conjunctions before the middle of the data (index imid), 2 = after: a
    slightly misaligned planet's orbit precesses, so it can transit in one part of the mission only (Kepler-413)."""
    n = s.size
    bS, bP, bT, bG = -1e9, 0.0, 0.0, 0
    for P in periods:
        nph = int(P / dt) + 1
        for j in range(nph):
            sa = 0.0; wa = 0.0; ta = 0; ca = 0
            sb = 0.0; wb = 0.0; tb = 0; cb = 0
            t = j * dt
            while True:
                i = int(round(t / dt))
                if i >= n:
                    break
                if nt[i] > 0:
                    if i < imid:
                        sa += s[i]; wa += w[i]; ta += nt[i]; ca += 1
                    else:
                        sb += s[i]; wb += w[i]; tb += nt[i]; cb += 1
                t += P
            if ca + cb >= 2 and ta + tb >= 2 and wa + wb > 0:
                S = (sa + sb) / np.sqrt(wa + wb)
                if S > bS:
                    bS, bP, bT, bG = S, P, tc0 + j * dt, 0
            if ca >= 2 and ta >= 2 and wa > 0:
                S = sa / np.sqrt(wa)
                if S > bS:
                    bS, bP, bT, bG = S, P, tc0 + j * dt, 1
            if cb >= 2 and tb >= 2 and wb > 0:
                S = sb / np.sqrt(wb)
                if S > bS:
                    bS, bP, bT, bG = S, P, tc0 + j * dt, 2
    return bS, bP, bT, bG


def centred(tgrid, G, widths, padw, P_b, t0):
    """Matrix Z[width, cadence] of SNR at box centres, NaN where invalid or overlapping a padded eclipse window,
    then max-filtered over +-TAU cadences."""
    from scipy.ndimage import maximum_filter1d
    from_cad = 0.0204336
    n = tgrid.size
    Z = np.full((len(widths), n), np.nan)
    ph = np.mod((tgrid - t0) / P_b, 1.0)
    for i, w in enumerate(widths):
        if w not in G:
            continue
        snr = G[w][0]
        c = np.full(n, np.nan)
        off = (w - 1) // 2
        v = np.where(np.isfinite(snr) & (np.abs(np.nan_to_num(G[w][1])) <= MAX_DEPTH), np.minimum(snr, ZCAP), np.nan)
        c[off:off + v.size] = v
        hw = w * from_cad / 2 / P_b
        bad = np.zeros(n, bool)
        for a, b in padw:
            for k in (-2, -1, 0, 1, 2):
                bad |= (ph > a - hw + k) & (ph < b + hw + k)
        c[bad] = np.nan
        x = np.where(np.isnan(c), -1e9, c)
        x = maximum_filter1d(x, 2 * TAU + 1, mode='constant', cval=-1e9)
        x = np.where(x < -1e8, np.nan, x)
        f = np.isfinite(x)
        if f.sum() > 100:      # the max over +-TAU shifts the noise up: re-standardise each width (median, MAD)
            m = np.median(x[f]); sc = 1.4826 * np.median(np.abs(x[f] - m))
            if sc > 0:
                x = np.minimum((x - m) / sc, ZCAP)
        Z[i] = x
    return Z


def search(tgrid, Gs, Gl, widths_s, widths_l, P_b, t0, med, nb, wins, padw, tag=''):
    """Gs/Gl: snr_grid dicts for the short and long widths (their own detrendings). Returns a dict or None."""
    geo = geometry(med, nb, wins)
    if geo is None:
        return None
    rsum, J, q0 = geo
    widths = list(widths_s) + list(widths_l)
    G = dict(Gs); G.update(Gl)
    Z = centred(tgrid, G, widths, padw, P_b, t0)
    cad = 0.0204336
    wl = np.array(widths, float)
    lmap = np.zeros(LMAX, np.int64)
    for L in range(LMAX):
        lmap[L] = int(np.argmin(np.abs(wl - max(CHORD * L, wl[0]))))
    span0, span1 = float(tgrid[0]), float(tgrid[-1])
    T = span1 - span0
    pmin = max(PMIN_FAC * P_b, PMIN_D)
    if pmin >= T:
        return None
    # period grid: drift <= DT over the span
    periods = [pmin]
    while periods[-1] < T:
        periods.append(periods[-1] * (1 + DT / T))
    periods = np.array(periods)
    tc = np.arange(span0 - 0.5 * pmin, span1 + 0.5, DT)      # conjunction times (a train starts before the data)
    best = [(-1e9, 0.0, 0.0, 0.0, 0.0, 0) for _ in PBINS]
    imid = int(round((0.5 * (span0 + span1) - tc[0]) / DT))
    for qf in Q_FACTORS:
        q = min(max(q0 * qf, 0.05), 1.0)
        a1, R1, a2, R2, Jx = star_params(rsum, J, q)
        # blocks of periods sharing one conjunction table: the crossing offsets scale as P^(1/3); blocks do not
        # straddle a PBINS edge
        i = 0
        while i < periods.size:
            P = periods[i]
            bi = next(k for k, (lo, hi) in enumerate(PBINS) if lo <= P < hi)
            vp = 2 * np.pi * (P / P_b) ** (2 / 3) / P
            H = (max(a1, a2) + max(R1, R2)) / vp
            rel = 3 * DT / max(H, DT)                         # dP/P keeping the offset change <= DT
            j = np.searchsorted(periods, min(P * (1 + rel), PBINS[bi][1] * (1 - 1e-12)), side='right')
            j = max(j, i + 1)
            Pc = float(np.sqrt(periods[i] * periods[j - 1]))
            vpc = 2 * np.pi * (Pc / P_b) ** (2 / 3) / Pc
            s, w, nt = conj_scores(tc, vpc, a1, R1, a2, R2, Jx, P_b, t0, span0, cad, Z, wl, lmap)
            S, Pb_, Tb, sg = fold_best(s, w, nt, float(tc[0]), DT, periods[i:j], imid)
            if S > best[bi][0]:
                best[bi] = (S, Pb_, Tb, q, vpc, sg)
            i = j
    if os.environ.get('CBP_PHYS_DUMP'):
        np.savez_compressed(os.environ['CBP_PHYS_DUMP'] + f'{tag}.npz', Z=Z, tg0=span0, P_b=P_b, t0=t0,
                            rsum=rsum, J=J, q0=q0, widths=wl, padw=np.array(padw))
    out = []
    tmid = 0.5 * (span0 + span1)
    for bi, (S, Pp, Tp, q, vpc, sg) in enumerate(best):
        if S <= -1e8:
            continue
        a1, R1, a2, R2, Jx = star_params(rsum, J, q)
        tr = predict(Tp, Pp, vpc, a1, R1, a2, R2, Jx, P_b, t0, span1)
        tr = [x for x in tr if sg == 0 or (sg == 1 and x[0] < tmid + 3) or (sg == 2 and x[0] >= tmid - 3)]
        zs = []
        for tcen, L, star in tr:
            wi = lmap[min(int(round(L / cad)), LMAX - 1)]
            gi = int(round((tcen - span0) / cad))
            z = Z[wi, gi] if 0 <= gi < Z.shape[1] else np.nan
            zs.append((round(tcen, 3), round(L * 24, 1), star, None if np.isnan(z) else round(float(z), 2)))
        out.append(dict(pbin=bi, seg=sg, S=round(float(S), 3), Pp=round(float(Pp), 3), Tp=round(float(Tp), 3), q=round(q, 3),
                        rsum=round(rsum, 4), J=round(J, 4), transits=zs))
    return out


def predict(Tp, Pp, vp, a1, R1, a2, R2, J, P_b, t0, tend, cad=0.0204336):
    """Predicted transits (centre, duration d, star 1/2) for conjunctions Tp + k Pp <= tend + margin."""
    out = []
    t = Tp
    while t <= tend + 5:
        for st, (a, R, sg, dep) in enumerate(((a1, R1, -1.0, 1.0), (a2, R2, 1.0, J))):
            if dep <= 0:
                continue
            H = (a + R) / vp
            u = np.arange(-H, H + cad, cad)
            xs = sg * a * np.sin(2 * np.pi * (t + u - t0) / P_b)
            ins = np.abs(vp * u - xs) < R
            d = np.diff(np.concatenate([[0], ins.astype(int), [0]]))
            for a0, b0 in zip(np.where(d == 1)[0], np.where(d == -1)[0]):
                out.append((float(t + 0.5 * (u[a0] + u[b0 - 1])), float((b0 - a0) * cad), st + 1))
        t += Pp
    return out
