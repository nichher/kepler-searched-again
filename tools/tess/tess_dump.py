#!/usr/bin/env python3
"""TESS FFI front end for tools/kr_search.cu: one TIC star, all its FFI light-curve files (one per sector,
QLP or TESS-SPOC HLSP) -> a dump directory in the format of tools/k2/k2_dump.py, so the Kepler search runs
unchanged on multi-year TESS data.

What replaces NASA's quarter stitching for TESS:
  * flux: QLP DET_FLUX (KSPSAP_FLUX in older files; already detrended by QLP) or TESS-SPOC PDCSAP_FLUX;
    cadences with QUALITY != 0 dropped (QLP and SPOC flag momentum dumps, scattered light, coarse pointing),
    normalized to fractional flux per sector;
  * ramps: TESS_TRIM_D days (default 0.25) dropped after the start of each sector and after every gap
    > 0.5 d (orbit starts, data downlinks, momentum-dump recoveries);
  * slow trends: k2_dump's clipped median baseline (TESS_KNOT_D-day bins, default 1.5) per sector;
  * cadence: 30 min (S1-26), 10 min (S27-55) and 200 s (S56+) FFIs are all averaged onto ONE grid of
    Kepler long cadences (29.4244 min) starting at BTJD 1325.0, shared by every star; each sector is its
    own whitening segment ("quarter" label), so the 3x-9x lower noise of binned fast-cadence sectors is
    handled by the per-segment whitening, as Kepler's per-quarter noise is;
  * positive outliers (> 5 robust sigma) marked as in k2_dump; gaps and inter-sector cadences filled with
    zero-weight white noise (fillidx), label -1 between sectors.
TESS_BIN_MIN (default 29.424394): grid step in minutes; 58.85 or 117.7 bin 2x / 4x coarser for a cheap
long-period pass (the fold costs ~ cadences^2, as the period-grid density grows with the cadence count).
Controls: TESS_INVERT=1 flips the flux (false-alarm runs); TESS_INJ="P_d t0_btjd depth_frac dur_h" adds a
box-shaped (limb-darkening-free) transit to the raw flux of every sector BEFORE detrending, so recovery
measures what the detrending and the search together lose.

Usage: tess_dump.py OUTDIR TIC file1.fits [file2.fits ...]
       tess_dump.py --batch < jobs   (one "OUTDIR TIC FILE [FILE ...]" per line)
Prints one line: "tessdump <tic> nsec <k> ncad <n> good <g> cdpp_ppm <x> span_d <d> ok"."""
import os
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "k2"))
from k2_dump import DR25_DURS, POS_SIG, baseline, robust_cdpp, robust_sigma  # noqa: E402

CAD_D = float(os.environ.get("TESS_BIN_MIN", "29.424394")) / 1440.0   # grid step (default Kepler long cadence), days
CPD = 1.0 / CAD_D
CPH = CPD / 24.0
FLUXCOL = os.environ.get("TESS_FLUX", "det").lower()      # det (QLP DET/KSPSAP, or SPOC PDCSAP) | sap
HP_D = float(os.environ.get("TESS_HP_D", "0"))             # >0: own per-orbit high-pass, running-median window (d)
RED_FAC = float(os.environ.get("TESS_RED_FAC", "0"))       # >0: drop 0.5 d stretches with rms > RED_FAC x median
TRIM_END_D = float(os.environ.get("TESS_TRIM_END_D", "0"))  # >0: also trim before gaps/sector end (d)
MIN_FILL = float(os.environ.get("TESS_MIN_FILL", "0"))      # >0: drop bins with < MIN_FILL x median count
EXC_EDGE_D = float(os.environ.get("TESS_EXC_EDGE_D", "1.0"))  # excursion mask: runs this close to an orbit edge cut to it
GRID0 = 1325.0                     # BTJD origin of the shared grid (Sector 1 starts at 1325.3)
BTJD_TO_MJD = 2457000.0 - 2400000.5


def hp_baseline(t, f, win_d, bin_d=1.0 / 24):
    """Transit-preserving high-pass baseline of one orbit segment: medians in bin_d bins, a running median of
    those over win_d, interpolated; 4 rounds, each excluding points below -2.5 or above +4 robust sigma of the
    residual (dips are excluded early, so a transit does not pull the baseline down), the exclusion widened by
    1.5 h each side so a transit's ingress/egress goes with it."""
    keep = np.ones(len(t), bool)
    base = np.full(len(t), np.median(f))
    for _ in range(4):
        e = np.arange(t[0], t[-1] + bin_d, bin_d)
        idx = np.clip(np.digitize(t, e) - 1, 0, len(e) - 2)
        bx, by = [], []
        for b in np.unique(idx[keep]):
            m = keep & (idx == b)
            if m.sum() >= 2:
                bx.append(t[m].mean())
                by.append(np.median(f[m]))
        if len(bx) < 3:
            return base
        bx, by = np.array(bx), np.array(by)
        lo = np.searchsorted(bx, bx - 0.5 * win_d)
        hi = np.searchsorted(bx, bx + 0.5 * win_d, side="right")
        sm = np.array([np.median(by[a:b]) for a, b in zip(lo, hi)])
        base = np.interp(t, bx, sm)
        r = f - base
        s = robust_sigma(r[keep])
        if not np.isfinite(s) or s == 0:
            break
        bad = (r < -2.5 * s) | (r > 4 * s)
        if bad.any():   # widen each excluded point by 1.5 h
            tb = t[bad]
            j = np.searchsorted(tb, t)
            dl = np.abs(t - tb[np.clip(j - 1, 0, len(tb) - 1)])
            dr = np.abs(tb[np.clip(j, 0, len(tb) - 1)] - t)
            bad = np.minimum(dl, dr) < 1.5 / 24
        keep = ~bad
        if keep.sum() < 20:
            break
    return base


def red_mask(t, r, win_d=0.5, fac=2.5):
    """True where the point-to-point scatter of the residual in a win_d window exceeds fac x the segment's median
    (scattered light, pointing jitter: noisy stretches that make single-event false alarms). Point-to-point
    differences are used so that a transit itself (a smooth dip) does not raise its window's scatter."""
    e = np.arange(t[0], t[-1] + win_d, win_d)
    idx = np.clip(np.digitize(t, e) - 1, 0, len(e) - 2)
    rms = np.full(len(e) - 1, np.nan)
    for b in np.unique(idx):
        m = np.where(idx == b)[0]
        if len(m) >= 6:
            rms[b] = robust_sigma(np.diff(r[m]))
    ref = np.nanmedian(rms)
    if not np.isfinite(ref) or ref == 0:
        return np.zeros(len(t), bool)
    badb = ~(rms <= fac * ref)          # NaN (too few points) counts as bad
    return badb[idx]


def excursion_mask(t, r, nsig=4.0, maxlen_d=0.75, edge_d=1.0, pad_d=0.25):
    """Sign-symmetric mask of systematics the high-pass cannot follow (SAP scattered light, edge ramps): runs of
    same-sign points beyond nsig robust sigma (gaps < 1 h bridged) that last longer than maxlen_d (longer than
    any trial transit) are cut with pad_d each side; runs starting or ending within edge_d of the segment's
    start or end are cut through to that edge. Symmetric in sign, so flipped controls stay a fair test."""
    sg = robust_sigma(r)
    bad = np.zeros(len(t), bool)
    if not np.isfinite(sg) or sg == 0:
        return bad
    for sgn in (1, -1):
        x = np.where(sgn * r > nsig * sg)[0]
        if len(x) == 0:
            continue
        br = np.where(np.diff(t[x]) > 1.0 / 24)[0]
        for a, b in zip(np.concatenate([[0], br + 1]), np.concatenate([br, [len(x) - 1]])):
            ta, tb = t[x[a]], t[x[b]]
            if tb - ta > maxlen_d:
                bad |= (t > ta - pad_d) & (t < tb + pad_d)
            if ta - t[0] < edge_d:
                bad |= t < tb + pad_d
            if t[-1] - tb < edge_d:
                bad |= t > ta - pad_d
    return bad


def read_sector(path, trim_d, inj, invert):
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        names = d.columns.names
        order = ("SAP_FLUX",) if FLUXCOL == "sap" else ("DET_FLUX", "KSPSAP_FLUX", "PDCSAP_FLUX")
        col = next((c for c in order if c in names), None)
        if col is None:
            return None
        sector = h[0].header.get("SECTOR")
        tic = h[0].header.get("TICID") or h[0].header.get("OBJECT")
        t = np.asarray(d["TIME"], float)
        f = np.asarray(d[col], float)
        q = np.asarray(d["QUALITY"], np.int64)
    g = np.isfinite(t) & np.isfinite(f) & (q == 0) & (f > 0 if col == "PDCSAP_FLUX" else np.isfinite(f))
    if g.sum() < 50:
        return None
    t, f = t[g], f[g]
    med = np.median(f)
    if col in ("PDCSAP_FLUX", "SAP_FLUX") or med > 0.5:      # QLP detrended flux is ~1; SAP/SPOC in e-/s
        f = f / med - 1.0
    else:
        f = f - med
    if inj is not None:
        P, t0, dep, dur_h = inj
        ph = np.abs(((t - t0 + 0.5 * P) % P) - 0.5 * P)
        f = f - dep * (ph < dur_h / 48.0)
    keep = np.ones(len(t), bool)
    starts = np.concatenate([[t[0]], t[1:][np.diff(t) > 0.5]])
    for s0 in starts:
        keep &= ~((t >= s0) & (t < s0 + trim_d))
    if TRIM_END_D > 0:      # also before every gap > 0.5 d and the sector end (end-of-orbit ramps)
        for e0 in np.concatenate([t[:-1][np.diff(t) > 0.5], [t[-1]]]):
            keep &= ~((t <= e0) & (t > e0 - TRIM_END_D))
    t, f = t[keep], f[keep]
    if len(t) < 50:
        return None
    if invert:
        f = -f
    if HP_D > 0:
        # own detrending, per orbit segment (split at gaps > 0.5 d): transit-preserving running-median high-pass,
        # then drop red-noise stretches. QLP's DET/KSPSAP spline (0.5 d knots) cuts long transits to ~20% depth.
        seg = np.concatenate([[0], np.cumsum(np.diff(t) > 0.5)])
        r = np.zeros(len(t))
        ok = np.ones(len(t), bool)
        for s in np.unique(seg):
            m = seg == s
            if m.sum() < 30:
                ok[m] = False
                continue
            r[m] = f[m] - hp_baseline(t[m], f[m], HP_D)
            if RED_FAC > 0:
                bm = excursion_mask(t[m], r[m], edge_d=EXC_EDGE_D)
                ok[m] = ~bm
                mi = np.where(m)[0][~bm]
                if len(mi) >= 30:
                    ok[mi] = ~red_mask(t[mi], r[mi], 0.5, RED_FAC)
        t, f = t[ok], r[ok]
        if len(t) < 50:
            return None
    return dict(t=t, f=f, sector=sector, tic=tic, col=col, hp=HP_D > 0)


def run(argv):
    out, tic = argv[0], int(argv[1])
    files = argv[2:]
    trim_d = float(os.environ.get("TESS_TRIM_D", "0.25"))
    knot_d = float(os.environ.get("TESS_KNOT_D", "1.5"))
    durs = [float(x) for x in os.environ.get("TESS_DURATIONS", ",".join(map(str, DR25_DURS))).split(",")]
    invert = os.environ.get("TESS_INVERT", "0") == "1"
    inj = os.environ.get("TESS_INJ", "").split()
    inj = tuple(map(float, inj)) if len(inj) == 4 else None
    secs = []
    for fn in files:
        try:
            s = read_sector(fn, trim_d, inj, invert)
        except (OSError, KeyError, ValueError):
            s = None
        if s is not None:
            secs.append(s)
    if not secs:
        print(f"tessdump {tic} - fail no-usable-sectors")
        return 1
    secs.sort(key=lambda s: s["t"][0])
    # bin each sector onto the shared Kepler-cadence grid, after its own baseline removal
    bins = []
    for s in secs:
        r = s["f"] if s["hp"] else s["f"] - baseline(s["t"], s["f"], knot_d)
        idx = np.floor((s["t"] - GRID0) / CAD_D).astype(np.int64)
        u, inv = np.unique(idx, return_inverse=True)
        sm = np.bincount(inv, weights=r)
        ct = np.bincount(inv)
        if MIN_FILL > 0:    # drop bins holding < MIN_FILL x the sector's typical count (partial edge bins are noisy)
            full = ct >= MIN_FILL * np.median(ct)
            u, sm, ct = u[full], sm[full], ct[full]
        bins.append((u, sm / ct))
    i0 = min(b[0][0] for b in bins)
    i1 = max(b[0][-1] for b in bins)
    n = int(i1 - i0 + 1)
    flux = np.zeros(n)
    lab = np.full(n, -1.0)
    isgood = np.zeros(n, bool)
    noise = np.zeros(n)
    cols = []
    for qi, ((u, v), s) in enumerate(zip(bins, secs), start=1):
        c = u - i0
        free = ~isgood[c]                          # overlapping sectors (rare): first one wins
        c, v = c[free], v[free]
        if len(c) < 20:
            continue
        sg = robust_sigma(v)
        lab[c[0]:c[-1] + 1] = qi
        flux[c] = v
        isgood[c] = True
        noise[c[0]:c[-1] + 1] = sg
        cols.append(f"s{s['sector']}:{robust_cdpp(v) * 1e6:.0f}")
    posout = []
    for qi in range(1, len(secs) + 1):
        m = (lab == qi) & isgood
        if m.sum() < 5:
            continue
        sg = robust_sigma(flux[m])
        posout.extend(np.where(m & (flux > POS_SIG * sg))[0].tolist())
    posout = np.array(sorted(posout), dtype=int)
    out_ind = np.zeros(n)
    out_ind[posout] = 1
    fill = np.where(~isgood)[0]
    rng = np.random.default_rng(tic % (2**32))
    sig = np.where(noise[fill] > 0, noise[fill], np.median(noise[noise > 0]))
    flux[fill] = rng.normal(0.0, 1.0, len(fill)) * sig
    if not np.all(np.isfinite(flux)):
        print(f"tessdump {tic} - fail nonfinite")
        return 1
    os.makedirs(out, exist_ok=True)

    def w(name, x):
        np.asarray(x, dtype="<f8").tofile(os.path.join(out, name))

    w("flux.f64", flux)
    w("qlabel.f64", lab)
    w("outind.f64", out_ind)
    w("outfill.f64", np.zeros(len(posout)))
    w("posout.f64", posout + 1)
    w("gapidx.f64", [])
    w("fillidx.f64", fill + 1)
    w("outidx.f64", [])
    w("discidx.f64", [])
    w("deemph0.f64", np.ones(n))
    w("durations.f64", durs)
    t_mid0 = GRID0 + (i0 + 0.5) * CAD_D + BTJD_TO_MJD     # MJD of cadence 0's centre
    cd = robust_cdpp(flux[isgood]) * 1e6
    with open(os.path.join(out, "meta.txt"), "w") as fh:
        fh.write(f"kic {tic}\nncad {n}\nsr 3\ncph {CPH:.17g}\ncpd {CPD:.17g}\nt0mjd {t_mid0:.10f}\n")
        fh.write("minses 3\nrho 0.94999999999999996\n")
        fh.write(f"t0start_mjd {t_mid0 - 0.5 / CPD:.10f}\n")
        fh.write("tweak_cad 12\nsafemode_days 2\nmax_ar_order 25\nmax_corr_win_x 5\n")
        fh.write("dropout_thr 1000000\ntransit_thr 7.0999999999999996\nvar_win_x 7\nzero_cross 0\n")
        fh.write(f"disc_shape 0 1\nrmscdpp1 {cd:.10g}\n")
        fh.write(f"campaign 0\nngood {int(isgood.sum())}\nnfiles {len(secs)}\nflux {','.join(cols)}\n")
    print(f"tessdump {tic} nsec {len(secs)} ncad {n} good {int(isgood.sum())} cdpp_ppm {cd:.1f} "
          f"span_d {n * CAD_D:.0f} ok")
    return 0


def main():
    if sys.argv[1:] == ["--batch"]:
        for line in sys.stdin:
            a = line.split()
            if len(a) < 3:
                continue
            try:
                run(a)
            except Exception as e:  # one bad star must not stop the worker
                print(f"tessdump {a[1]} - fail exception {type(e).__name__}: {str(e)[:120]}")
            sys.stdout.flush()
        return 0
    if len(sys.argv) < 4:
        print(__doc__, file=sys.stderr)
        return 2
    return run(sys.argv[1:])


if __name__ == "__main__":
    sys.exit(main())
