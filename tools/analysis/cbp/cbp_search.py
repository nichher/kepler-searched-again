"""Circumbinary-planet (CBP) transit pilot: remove a Kepler eclipsing binary's eclipses, detrend the residuals
and search them for individual transit-like dips with a box matched filter. Circumbinary transits are not
strictly periodic, so each event is kept on its own; grouping into candidate planets is done afterwards
(cbp_group.py).

Per star:
  1. PDCSAP, SAP_QUALITY == 0, each quarter divided by its median.
  2. Binary model: the light curve folded on the catalogue period and median-binned (~30 min bins); the
     flux is divided by it (removes ellipsoidal/reflection/eclipse shape).
  3. Eclipse windows: bins where the folded model sits significantly below 1; each window is widened by
     max(0.5 x its width, ETV_PAD_H hours) on both sides to absorb eclipse timing variations and masked.
  4. Shared glitches: v2 removed every shared-glitch interval (data/cbp/glitch_intervals.csv, 15 % of the time,
     13 of the 45 published transits of Kepler-47/-413/-1647). v3 removes the strong intervals (n_stars / background
     >= 3; 185 d) and, inside the weaker ones, the 'active' cadences where many stars dip together
     (data/cbp/glitch_profile.csv from cbp_glitch_profile.py); events overlapping any interval are flagged in_glitch. SAP_QUALITY 16 (reaction-wheel zero crossing) is kept.
  5. Biweight detrend (wotan, 1.5 d window) of what is left.
  6. Box filter on the regular long-cadence grid for several durations; each width's significance is
     depth / (1.4826 x MAD of all box depths at that width), so red noise sets its own scale.
  7. Local maxima above SNR_MIN, merged across widths (highest SNR within +-0.5 d kept).
  The same is run on the flipped residuals (2 - f) as the false-alarm control.

Usage: cbp_search.py SAMPLE.csv LCDIR GLITCH.csv OUT.csv [nproc]
SAMPLE.csv columns: kic, period, bjd0 (BJD - 2400000), ... Output: one row per event (both signs).
"""
import csv, os, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor

CAD = 0.0204336            # Kepler long cadence, days
WIDTHS = [4, 6, 8, 12, 16, 24, 36]   # cadences: 2 h .. 18 h
SNR_MIN = 3.5               # event floor (v3: was 5.0); single-event thresholds (thr.json) are far above it, but the
                            # string/timing searches stack weak events, so they need the 3.5-5 ones
QUAL_OK = (0, 16)          # SAP_QUALITY values kept: 0, and 16 alone (reaction-wheel zero crossing; flux unaffected)
GLITCH_MODE = os.environ.get('CBP_GLITCH', 'active')   # 'active' (v3), 'mask' (v2: drop every glitch interval), 'none'
ACT_LO = 0.03              # 'active': >= 3 % of stars below -2.5 sigma at that cadence (median over cadences 1.9 %)
ACT_PAD = 2                # cadences
GLITCH_STRENGTH = 3.0      # 'active' also masks whole shared-glitch intervals with n_stars / background >= this: full5
                           # (no interval masked) showed 5x the flipped false-alarm rate per day in those (185 d), 2-3x
                           # in the weaker ones (22 d, kept; Kepler-413's transit at BKJD 1386.57 is in one)
ETV_PAD_H = 3.0
ECL_CORE_PAD_H = 0.5
DETREND_WINS = (1.0, 1.5, 2.5, 3.0)   # v2: an event must survive several detrendings
DETREND_WIN = 1.5                # main detrending for boxes < LONG_W cadences
DETREND_WIN_LONG = 2.5           # main detrending for boxes >= LONG_W cadences (a 1.5-d window eats 12-18 h dips)
LONG_W = 24                      # 12 h
FLARE_SIG = 3.0
PHYS = bool(os.environ.get('CBP_PHYS'))


_PHM = []


def _phys():
    if _PHM:
        return _PHM[0]
    import importlib.util as _u
    sp = _u.spec_from_file_location('cbp_phys', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cbp_phys.py'))
    m = _u.module_from_spec(sp); sp.loader.exec_module(m)
    _PHM.append(m)
    return m


def load_mask(path):
    iv = sorted((float(r['start_bkjd']), float(r['end_bkjd'])) for r in csv.DictReader(open(path)))
    return np.array([a for a, b in iv]), np.array([b for a, b in iv])


def load_active(path):
    """Active shared-glitch cadences (v3): from cbp_glitch_profile.py's per-cadence fractions of stars more than
    2.5 sigma below / above their detrended baseline, a cadence is active when frac_lo >= ACT_LO and
    frac_lo >= 2 x frac_hi + 0.005 (many stars dip together, and not just a noisy cadence). Returns intervals
    (start, end) of active cadences padded by ACT_PAD cadences, as load_mask."""
    if not path or not os.path.exists(path):
        return np.zeros(0), np.zeros(0)
    a = np.loadtxt(path, delimiter=',', skiprows=1)
    t, lo, hi = a[:, 0], a[:, 3], a[:, 4]
    act = (lo >= ACT_LO) & (lo >= 2 * hi + 0.005)
    iv = []
    for x in t[act]:
        s0, e0 = x - (ACT_PAD + 0.5) * CAD, x + (ACT_PAD + 0.5) * CAD
        if iv and s0 <= iv[-1][1]:
            iv[-1][1] = e0
        else:
            iv.append([s0, e0])
    return np.array([u for u, v in iv]), np.array([v for u, v in iv])


def in_intervals(t, st, en):
    k = np.searchsorted(st, t, side='right') - 1
    ok = k >= 0
    out = np.zeros(t.size, bool)
    out[ok] = t[ok] <= en[k[ok]]
    return out


def binary_model(t, f, P, t0):
    nb = max(64, int(round(P * 48)))            # 30 min bins
    ph = np.mod((t - t0) / P, 1.0)
    b = np.minimum((ph * nb).astype(int), nb - 1)
    order = np.argsort(b, kind='stable')
    bs, fs = b[order], f[order]
    edges = np.searchsorted(bs, np.arange(nb + 1))
    med = np.full(nb, np.nan)
    cnt = np.diff(edges)
    for i in range(nb):
        if cnt[i] >= 3:
            med[i] = np.median(fs[edges[i]:edges[i + 1]])
    good = np.isfinite(med)
    if good.sum() < nb // 4:
        return None
    # fill empty bins circularly
    idx = np.arange(nb)
    med = np.interp(idx, idx[good], med[good], period=nb)
    return med, nb, cnt, ph, b


def eclipse_windows(med, nb, cnt, f_resid_sigma, P, k_sig=0.5):
    """Bins significantly below the out-of-eclipse level -> list of (phase_start, phase_end) windows."""
    base = np.median(med)
    s = f_resid_sigma / np.sqrt(np.maximum(cnt, 1))
    low = (base - med) > np.maximum(5 * s, k_sig * f_resid_sigma)
    # contiguous runs, circular
    if not low.any():
        return []
    if low.all():
        return [(0.0, 1.0)]
    d = np.diff(np.concatenate([[0], low.astype(int), [0]]))
    starts, ends = np.where(d == 1)[0], np.where(d == -1)[0]
    wins = [(a / nb, b / nb) for a, b in zip(starts, ends)]
    if len(wins) > 1 and low[0] and low[-1]:           # run wraps through phase 0
        a0, b0 = wins.pop(0)
        a1, b1 = wins.pop(-1)
        wins.append((a1, b0 + 1.0))
    return wins


def pad_windows(wins, P, frac=0.5, hours=ETV_PAD_H):
    return [(a - max(frac * (b - a), hours / 24.0 / P), b + max(frac * (b - a), hours / 24.0 / P)) for a, b in wins]


def template(med, nb):
    def f(ph):
        x = np.mod(ph, 1.0) * nb - 0.5
        i0 = np.floor(x).astype(int)
        w = x - i0
        return med[i0 % nb] * (1 - w) + med[(i0 + 1) % nb] * w
    return f


def etv_divide(t, f, P, t0, wins, tm):
    """v2 eclipse handling: each individual eclipse is aligned to the folded template by a time shift
    (eclipse timing variations), the flux is divided by the shifted template, and only the eclipse core
    plus ECL_CORE_PAD_H is masked. Returns divided flux, mask, and a list of fitted shifts (days)."""
    r = f / tm((t - t0) / P)
    m = np.zeros(t.size, bool)
    shifts = []
    for a, b in wins:
        wd = (b - a) * P
        S = max(0.5 * wd, ETV_PAD_H / 24.0)
        n0 = int(np.floor((t[0] - t0) / P)) - 1
        n1 = int(np.ceil((t[-1] - t0) / P)) + 1
        for n in range(n0, n1 + 1):
            lo, hi = t0 + (n + a) * P - S, t0 + (n + b) * P + S
            i, j = np.searchsorted(t, lo), np.searchsorted(t, hi)
            if j - i < 5:
                m[i:j] = True          # too few points to fit: mask this epoch's padded window
                continue
            tt, ff = t[i:j], f[i:j]
            ds = np.arange(-S, S + 1e-9, 2.0 / 1440)
            chi = ((ff[None, :] - tm((tt[None, :] - ds[:, None] - t0) / P)) ** 2).sum(1)
            kb = int(np.argmin(chi))
            bd = float(ds[kb])
            r[i:j] = ff / tm((tt - bd - t0) / P)
            if kb == 0 or kb == ds.size - 1:
                m[i:j] = True          # best shift sits on the search boundary: the alignment is not trusted
                shifts.append(round(float(bd), 5))
                continue
            pp = max(ECL_CORE_PAD_H / 24.0 / P, 0.25 * (b - a))
            core = np.mod((tt - bd - t0) / P - (a - pp), 1.0) <= (b - a) + 2 * pp
            m[i:j] |= core
            shifts.append(round(float(bd), 5))
    return r, m, shifts


def in_windows(ph, wins):
    m = np.zeros(ph.size, bool)
    for a, b in wins:
        for k in (-1, 0, 1):
            m |= (ph >= a + k) & (ph < b + k)
    return m


def box_overlaps_windows(tc, hw, t0, P, wins):
    """True if the box [tc - hw, tc + hw] (days) overlaps any phase window (a, b) (a may be < 0, b > 1, as from
    pad_windows) on the circle of binary phase. Exact interval test: a window narrower than the box, lying
    between the box's start, centre and end, still counts."""
    w = 2.0 * hw / P
    if w >= 1.0:
        return bool(wins)
    p0 = float(np.mod((tc - hw - t0) / P, 1.0))          # box start phase; box = [p0, p0 + w]
    for a, b in wins:
        if b - a >= 1.0:
            return True
        for k in (-2, -1, 0, 1, 2):                      # windows may extend below 0 / above 1
            if p0 < b + k and p0 + w > a + k:
                return True
    return False


def snr_grid(t, f, sign, widths=None):
    """Box filter on the regular long-cadence grid. Returns (tgrid, {w: (snr, depth, cover)}) with arrays indexed by
    the box START cadence (box centre = tgrid[k] + (w - 1) x CAD / 2). Each width's significance is
    (depth - local median) / (1.4826 x local MAD of box depths), computed in ~30 d chunks; -inf where the box is
    under-covered or the chunk has too few boxes."""
    x = (1.0 - f) * sign                       # positive = dip in the searched sense
    i = np.round((t - t[0]) / CAD).astype(int)
    n = i[-1] + 1
    g = np.zeros(n); v = np.zeros(n)
    g[i] = x; v[i] = 1.0
    cg = np.concatenate([[0], np.cumsum(g)]); cv = np.concatenate([[0], np.cumsum(v)])
    tgrid = t[0] + np.arange(n) * CAD
    out = {}
    for w in (widths or WIDTHS):
        if n <= w:
            continue
        s = cg[w:] - cg[:-w]; c = cv[w:] - cv[:-w]
        ok = c >= 0.75 * w
        d = np.full(s.size, np.nan); d[ok] = s[ok] / c[ok]
        if ok.sum() < 50:
            continue
        # local zero point and scale in ~30 d chunks so a noisy stretch does not dominate
        snr = np.full(s.size, -np.inf)
        CH = 1470
        for a in range(0, s.size, CH):
            sl = slice(max(0, a - CH // 2), min(s.size, a + CH + CH // 2))
            dd = d[sl][ok[sl]]
            if dd.size < 3 * w + 20:
                continue
            m0 = np.median(dd)
            sc = 1.4826 * np.median(np.abs(dd - m0))
            if not sc > 0:
                continue
            seg = slice(a, min(s.size, a + CH))
            oo = ok[seg]
            tmp = np.full(oo.size, -np.inf)
            tmp[oo] = (d[seg][oo] - m0) / sc
            snr[seg] = tmp
        out[w] = (snr, d, c / w)
    return tgrid, out


def box_events(t, f, gaps_t, sign, widths=None, grid=None):
    """f detrended (1 = baseline). sign=+1 searches dips, -1 searches the flipped curve. grid: a precomputed
    snr_grid(t, f, sign, widths) result."""
    tgrid, G = grid if grid is not None else snr_grid(t, f, sign, widths)
    found = []
    for w in (widths or WIDTHS):
        if w not in G:
            continue
        snr, d, cw = G[w]
        # local maxima above threshold, separated by >= w
        cand = np.where(snr >= SNR_MIN)[0]
        for k in cand:
            lo, hi = max(0, k - w), min(snr.size, k + w + 1)
            if snr[k] < np.max(snr[lo:hi]):
                continue
            tc = tgrid[k] + (w - 1) * CAD / 2
            found.append((tc, w * CAD * 24, d[k], snr[k], cw[k]))
    # merge across widths: keep highest SNR within +-0.5 d
    found.sort(key=lambda r: -r[3])
    keep = []
    for r in found:
        if all(abs(r[0] - q[0]) > 0.5 for q in keep):
            keep.append(r)
    out = []
    for tc, dur_h, depth, snr, frac in keep:
        edge = np.min(np.abs(gaps_t - tc)) if gaps_t.size else 99.0
        out.append(dict(t=round(tc, 4), dur_h=round(dur_h, 2), depth_ppm=round(depth * 1e6, 1),
                        snr=round(float(snr), 2), cover=round(float(frac), 2), gap_dist_d=round(float(edge), 2)))
    return out


FLARE_LONG_AMP = 5.0     # long flares (>= 4 cadences): peak above this x sigma ...
FLARE_SHORT_AMP = 6.0    # short flares (2-3 cadences): peak above this x sigma


def clip_flares(fl):
    """Flares (positive, fast rise, slow decay) are astrophysical and one-sided, so they must not set the
    false-alarm scale of the flipped control. A flare here is a run of >= 2 consecutive cadences above
    FLARE_SIG x robust sigma that is either
      * >= 4 cadences long, peaking (> FLARE_LONG_AMP sigma) in the first quarter of the run and decayed below
        half the peak by its last cadence, or
      * 2-3 cadences long and peaking above FLARE_SHORT_AMP sigma (too short to resolve the rise and decay;
        the 3-point median that follows the detrending leaves such runs at full height, and they fill the
        shortest flipped boxes).
    The run plus 1 cadence before and 4 after is set to the baseline. Longer symmetric bumps are left alone, so
    the control keeps the red noise that also produces false dips; the status line reports the count of the
    same pattern on the mirrored (dip) side (mirror=) as a bias check."""
    out = fl.copy()
    sg = 1.4826 * np.median(np.abs(fl - np.median(fl)))
    if not sg > 0:
        return out, 0
    hi = (fl - 1.0) > FLARE_SIG * sg
    d = np.diff(np.concatenate([[0], hi.astype(int), [0]]))
    n = 0
    for a, b in zip(np.where(d == 1)[0], np.where(d == -1)[0]):
        L = b - a
        if L < 2:
            continue
        pk = int(np.argmax(fl[a:b]))
        amp = fl[a + pk] - 1.0
        long_flare = (L >= 4 and pk <= 0.25 * (L - 1) and amp > FLARE_LONG_AMP * sg
                      and fl[b - 1] - 1.0 < 0.5 * amp)
        short_flare = L <= 3 and amp > FLARE_SHORT_AMP * sg
        if long_flare or short_flare:
            out[max(0, a - 1):min(fl.size, b + 4)] = 1.0
            n += 1
    return out, n


def inject_phys(t, f, P, t0, kic, rng):
    """Injection with physical circumbinary timing (v3): a coplanar planet's transits across both stars from
    cbp_phys.predict, with the star's own geometry estimate perturbed (q x U(0.6, 1.6) log, R1 + R2 x U(0.8, 1.25)),
    impact parameter U(0, 0.8) (shorter chords), planet period P_b x U(4.5, 12) (log, >= 10 d), each transit
    shifted by N(0, 0.05 d) (eccentricity, mutual inclination), primary depth log-uniform 300-3000 ppm (secondary
    x J, each x U(0.9, 1.1)); with probability 0.3 the planet transits in one half of the mission only (a
    precessing, misaligned orbit, like Kepler-413). Box-shaped transits. Modifies f in place; returns truth rows."""
    PH = _phys()
    bm = binary_model(t, f, P, t0)
    if bm is None:
        return []
    med, nb, cnt, ph, b = bm
    r = f / med[b]
    sig = 1.4826 * np.median(np.abs(r - np.median(r)))
    for k_sig in (0.5, 1.0, 2.0, 4.0):
        wins = eclipse_windows(med, nb, cnt, sig, P, k_sig)
        if in_windows(ph, pad_windows(wins, P)).mean() <= 0.25 and len(wins) <= 4:
            break
    geo = PH.geometry(med, nb, wins)
    if geo is None:
        return []
    rsum, J, q0 = geo
    q = float(min(max(q0 * np.exp(rng.uniform(np.log(0.6), np.log(1.6))), 0.05), 1.0))
    rs = rsum * float(rng.uniform(0.8, 1.25))
    a1, R1, a2, R2, Jx = PH.star_params(rs, J, q)
    chord = float(np.sqrt(1 - rng.uniform(0, 0.8) ** 2))
    Pp = max(10.0, P * float(np.exp(rng.uniform(np.log(4.5), np.log(12.0)))))
    Tp = t[0] + float(rng.uniform(0, Pp))
    vp = 2 * np.pi * (Pp / P) ** (2 / 3) / Pp
    tr = PH.predict(Tp, Pp, vp, a1, R1 * chord, a2, R2 * chord, Jx, P, t0, t[-1])
    half = int(rng.integers(1, 3)) if rng.uniform() < 0.3 else 0
    mid = 0.5 * (t[0] + t[-1])
    dep0 = float(np.exp(rng.uniform(np.log(300e-6), np.log(3000e-6))))
    out = []
    for c, L, st in tr:
        c += float(rng.normal(0, 0.05))
        if c < t[0] - 1 or c > t[-1] + 1 or (half == 1 and c >= mid) or (half == 2 and c < mid):
            continue
        dep = dep0 * (1.0 if st == 1 else Jx) * float(rng.uniform(0.9, 1.1))
        if dep < 30e-6:
            continue
        f[np.abs(t - c) < L / 2] *= (1 - dep)
        out.append(dict(t=round(c, 4), dur_h=round(L * 24, 2), depth_ppm=round(dep * 1e6, 1), snr=0, cover=0,
                        gap_dist_d=0, kind='inj', phase=round(float(np.mod((c - t0) / P, 1.0)), 4), kic=kic,
                        note=f'Pp={Pp:.2f};q={q:.3f};star={st};half={half};dep0={dep0 * 1e6:.0f}'))
    return out


def merge_events(found):
    found = sorted(found, key=lambda e: -e['snr'])
    keep = []
    for e in found:
        if all(abs(e['t'] - q['t']) > 0.5 for q in keep):
            keep.append(e)
    return keep


def run_star(args):
    row, lcdir, mask, prof = args
    from wotan import flatten
    kic = int(row['kic']); P = float(row['period']); t0 = float(row['bjd0']) - 54833.0
    p = os.path.join(lcdir, f'{kic}.npz')
    if not os.path.exists(p):
        return kic, 'no-lc', []
    z = np.load(p)
    t, f, q, qu = z['time'], z['pdc'], z['qual'], z['quarter']
    ok = np.isfinite(t) & np.isfinite(f) & np.isin(q, QUAL_OK) & (qu > 0)      # Q0 (10 d commissioning) dropped
    t, f, qu = t[ok], f[ok], qu[ok]
    if t.size < 2000:
        return kic, 'short', []
    for qq in np.unique(qu):
        m = qu == qq
        f[m] = f[m] / np.median(f[m])
    o = np.argsort(t); t, f, qu = t[o], f[o], qu[o]
    inj = []
    if os.environ.get('CBP_INJ') and os.environ.get('CBP_INJ_KIND') == 'phys':
        inj = inject_phys(t, f, P, t0, kic, np.random.default_rng(kic + 1000 * int(os.environ['CBP_INJ'])))
    elif os.environ.get('CBP_INJ'):
        # injection test, CBP-like: one string of transits per star with planet period
        # Pp = max(40 d, U(3, 10) x P_bin), each transit shifted by U(-0.2, 0.2) x P_bin (capped at 2 d),
        # string depth log-uniform 300-3000 ppm (each transit x U(0.8, 1.2)), duration U(4, 12) h
        # (each x U(0.7, 1.3)); seeded by KIC so runs are reproducible
        rng = np.random.default_rng(kic + 1000 * int(os.environ['CBP_INJ']))
        Pp = max(40.0, float(rng.uniform(3, 10)) * P)
        dep0 = float(np.exp(rng.uniform(np.log(300e-6), np.log(3000e-6))))
        dur0 = float(rng.uniform(4, 12))
        jit = min(0.2 * P, 2.0)
        tc = t[0] + float(rng.uniform(0, Pp))
        while tc < t[-1]:
            tci = tc + float(rng.uniform(-jit, jit))
            dep = dep0 * float(rng.uniform(0.8, 1.2))
            dur = dur0 * float(rng.uniform(0.7, 1.3)) / 24
            f[np.abs(t - tci) < dur / 2] *= (1 - dep)
            inj.append(dict(t=round(tci, 4), dur_h=round(dur * 24, 2), depth_ppm=round(dep * 1e6, 1), snr=0,
                            cover=0, gap_dist_d=0, kind='inj', phase=round(float(np.mod((tci - t0) / P, 1.0)), 4),
                            kic=kic, note=f'Pp={Pp:.2f}'))
            tc += Pp
    bm = binary_model(t, f, P, t0)
    if bm is None:
        return kic, 'fold-fail', []
    med, nb, cnt, ph, b = bm
    r = f / med[b]
    sig = 1.4826 * np.median(np.abs(r - np.median(r)))
    # raise the eclipse threshold for spotted/variable binaries until the windows stay reasonable
    for k_sig in (0.5, 1.0, 2.0, 4.0):
        wins = eclipse_windows(med, nb, cnt, sig, P, k_sig)
        if in_windows(ph, pad_windows(wins, P)).mean() <= 0.25 and len(wins) <= 4:
            break
    gl = in_intervals(t, *mask) if GLITCH_MODE == 'mask' else in_intervals(t, *prof) if GLITCH_MODE == 'active' \
        else np.zeros(t.size, bool)
    if os.environ.get('CBP_V1'):
        ecl = in_windows(ph, pad_windows(wins, P)); shifts = []
    else:
        r, ecl, shifts = etv_divide(t, f, P, t0, wins, template(med, nb))
    keep = ~ecl & ~gl
    ecl_frac = float(ecl.mean())
    if keep.sum() < 2000 or ecl_frac > 0.5:
        return kic, f'eclipse-mask {ecl_frac:.2f}', []
    t1, r1 = t[keep], r[keep]
    from scipy.ndimage import median_filter
    fls = {}
    for wl in DETREND_WINS:
        fl = flatten(t1, r1, method='biweight', window_length=wl, edge_cutoff=0.0, break_tolerance=0.5)
        # 3-point running median: removes single-cadence spikes of either sign (all boxes are >= 4 cadences)
        fls[wl] = fl
    good = np.ones(t1.size, bool)
    for fl in fls.values():
        good &= np.isfinite(fl)
    t1 = t1[good]
    fls = {k: median_filter(v[good], size=3, mode='nearest') for k, v in fls.items()}
    nglc = int(gl.sum())
    fl = fls[DETREND_WIN]
    dt = np.diff(t1)
    gaps_t = np.concatenate([t1[:-1][dt > 0.5], t1[1:][dt > 0.5]])
    padw = pad_windows(wins, P)
    SHORT = [w for w in WIDTHS if w < LONG_W]; LONG = [w for w in WIDTHS if w >= LONG_W]
    ev = []
    nflare = nmirror = 0
    for sign, lab in ((1, 'dip'), (-1, 'flip')):
        if sign < 0:      # flipped control: flares clipped first (same cadences in every detrending)
            cl, nflare = clip_flares(fls[DETREND_WIN])
            nmirror = clip_flares(2.0 - fls[DETREND_WIN])[1]
            fmask = cl != fls[DETREND_WIN]
            use = {k: np.where(fmask, 1.0, v) for k, v in fls.items()}
        else:
            use = fls
        allw = {wl: box_events(t1, use[wl], gaps_t, sign) for wl in DETREND_WINS}
        gs = snr_grid(t1, use[DETREND_WIN], sign, SHORT)
        gl_ = snr_grid(t1, use[DETREND_WIN_LONG], sign, LONG)
        main = merge_events(box_events(t1, use[DETREND_WIN], gaps_t, sign, SHORT, grid=gs)
                            + box_events(t1, use[DETREND_WIN_LONG], gaps_t, sign, LONG, grid=gl_))
        if PHYS and not (os.environ.get('CBP_INJ') and sign < 0):     # injection passes: dips only
            # v3 physics-based transit-train search (cbp_phys.py) on the same box SNRs; one row per sign
            # and planet-period bin (kind pdip / pflip): t = first conjunction, snr = train S, dur_h = period-bin
            # index (cbp_phys.PBINS), note = Pp, q and the predicted transits (time:duration h:star:z)
            for ph_ in (_phys().search(gs[0], gs[1], gl_[1], SHORT, LONG, P, t0, med, nb, wins, padw,
                                               tag=f'{kic}_{lab}') or []):
                trs = '|'.join(f"{a}:{b}:{c}:{'' if d is None else d}" for a, b, c, d in ph_['transits'])
                ev.append(dict(t=ph_['Tp'], dur_h=ph_['pbin'], depth_ppm=0, snr=ph_['S'], cover=1, gap_dist_d=99, kic=kic,
                               kind='p' + lab, phase=0, n_detrend=0, in_pad=0, in_glitch=0,
                               note=f"Pp={ph_['Pp']};seg={ph_['seg']};q={ph_['q']};rsum={ph_['rsum']};J={ph_['J']};tr={trs}"))
        for e in main:
            # n_detrend: how many detrendings find the event within 0.3 d with at least half the SNR.
            # Boxes >= 12 h: main 2.5 d, compared with 1.5 and 3.0 d; shorter: main 1.5 d, compared with
            # 1.0 and 2.5 d (the main one always counts).
            oth = (1.5, 3.0) if e['dur_h'] >= LONG_W * CAD * 24 - 0.01 else (1.0, 2.5)
            nd = 1 + sum(1 for wl in oth if any(abs(o['t'] - e['t']) <= 0.3 and o['snr'] >= 0.5 * e['snr']
                                                for o in allw[wl]))
            # in_pad: the box interval overlaps a padded eclipse window (exact circular-interval test on the
            # unshifted phase; the pad covers the ETV
            # search range), where template-division residuals (ETV, apsidal motion, depth changes) can
            # leave one-sided dips; cbp_group drops these
            ip = int(box_overlaps_windows(e['t'], e['dur_h'] / 48.0, t0, P, padw))
            hw = e['dur_h'] / 48.0
            ig = int(bool(np.any((mask[0] < e['t'] + hw) & (mask[1] > e['t'] - hw))))
            e.update(kic=kic, kind=lab, phase=round(float(np.mod((e['t'] - t0) / P, 1.0)), 4), n_detrend=nd,
                     in_pad=ip, in_glitch=ig)
            ev.append(e)
    for e in inj:
        e['masked'] = int(np.min(np.abs(t1 - e['t'])) > 0.1)   # injected into masked or absent data
        e['cover'] = e.pop('masked')
    ev += inj
    noise = 1.4826 * np.median(np.abs(fl - np.median(fl)))
    etv = float(np.std(shifts) * 1440) if len(shifts) > 3 else 0.0
    return kic, f'ok n={t1.size} ecl={ecl_frac:.3f} nwin={len(wins)} rms={noise*1e6:.0f} etv_rms_min={etv:.1f} flares={nflare} mirror={nmirror} glitch_masked={nglc}', ev


def main():
    sample, lcdir, maskf, outf = sys.argv[1:5]
    nproc = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    mask = load_mask(maskf)
    prof = load_active(os.path.join(os.path.dirname(maskf), 'glitch_profile.csv'))
    if GLITCH_MODE == 'active':      # plus the strong shared-glitch intervals (n_stars / background >= GLITCH_STRENGTH)
        strong = [(float(r['start_bkjd']), float(r['end_bkjd'])) for r in csv.DictReader(open(maskf))
                  if int(r['n_stars']) / float(r['background']) >= GLITCH_STRENGTH]
        iv = sorted([(a, b) for a, b in zip(*prof)] + strong)
        mg = []
        for a, b in iv:
            if mg and a <= mg[-1][1]:
                mg[-1][1] = max(mg[-1][1], b)
            else:
                mg.append([a, b])
        prof = (np.array([a for a, b in mg]), np.array([b for a, b in mg]))
    rows = list(csv.DictReader(open(sample)))
    fields = ['kic', 'kind', 't', 'phase', 'dur_h', 'depth_ppm', 'snr', 'cover', 'gap_dist_d', 'n_detrend', 'in_pad', 'in_glitch', 'note']
    stat = open(outf.replace('.csv', '_status.txt'), 'w')
    with open(outf, 'w', newline='') as fo, ProcessPoolExecutor(nproc) as ex:
        w = csv.DictWriter(fo, fieldnames=fields)
        w.writeheader()
        for kic, st, ev in ex.map(run_star, [(r, lcdir, mask, prof) for r in rows]):
            print(kic, st, len(ev), file=stat, flush=True)
            for e in ev:
                w.writerow({k: e.get(k, '') for k in fields})
            fo.flush()


if __name__ == '__main__':
    main()
