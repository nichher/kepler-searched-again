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
GRID0 = 1325.0                      # BTJD origin of the shared grid (Sector 1 starts at 1325.3)
BTJD_TO_MJD = 2457000.0 - 2400000.5


def read_sector(path, trim_d, inj, invert):
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        names = d.columns.names
        col = next((c for c in ("DET_FLUX", "KSPSAP_FLUX", "PDCSAP_FLUX") if c in names), None)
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
    if col == "PDCSAP_FLUX" or med > 0.5:      # QLP detrended flux is ~1; SPOC is in e-/s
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
    t, f = t[keep], f[keep]
    if len(t) < 50:
        return None
    if invert:
        f = -f
    return dict(t=t, f=f, sector=sector, tic=tic, col=col)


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
        r = s["f"] - baseline(s["t"], s["f"], knot_d)
        idx = np.floor((s["t"] - GRID0) / CAD_D).astype(np.int64)
        u, inv = np.unique(idx, return_inverse=True)
        sm = np.bincount(inv, weights=r)
        ct = np.bincount(inv)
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
