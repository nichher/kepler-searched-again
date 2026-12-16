"""End-to-end check of KR_INJ_MES injections against the MES the search itself achieves.

Synthetic Kepler files (several quarters, gaps, SAP_QUALITY anomaly flags, white or red noise plus
stellar variability) -> tools/export_tps.py with KR_INJECT_RANDOM=1 KR_INJ_MES (depth set by
tools/inj_depth.py) -> a stitched dump -> kr_search (CPU fold, period window around the injection) ->
  * the search's own MES of the best detection in that window (tce line): what the search achieves,
    measured by its fold, independent of inj_depth.py's estimate (the target MES);
  * kr_search's injmes line: exp (the injected signal through the star's whitening) and meas (MES at the
    injected ephemeris).
The front end is NASA's quarter stitching (tests/octave/pilot/stitch_dump.m) when KR_E2E_NASA=1 and the
NASA code, Octave and build/prefold_shims are there (CI), else a simple stand-in (per-quarter median
normalisation, gaps filled linearly, filled cadences de-emphasised), which leaves out NASA's harmonic
removal, outlier fills and edge detrending.
Needs build/kr_search_cpu (make kr_search_cpu). Run: python3 tests/py/test_inj_mes_e2e.py"""
import os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'tools'))
from inj_depth import CADENCE_D, ANOMALY_BITS  # noqa: E402

EXPORT = os.path.join(ROOT, 'tools', 'export_tps.py')
KRS = os.environ.get('KR_SEARCH_CPU', os.path.join(ROOT, 'build', 'kr_search_cpu'))
DR25_DURS = [1.5, 2, 2.5, 3, 3.5, 4.5, 5, 6, 7.5, 9, 10.5, 12, 12.5, 15]
C0 = 1105
BKJD2MJD = 2454833.0 - 2400000.5
QLEN = 4300                       # cadences per synthetic quarter (~88 d)
NQ = 4


def make_fits(d, kic, seed, red):
    """NQ quarters with a 1-day downlink gap mid-quarter (earth point flagged, bit 8, on the cadences
    before it), scattered manual-exclude (128) and attitude-tweak (1) flags, an argabrightening spike
    flagged 16, white noise, and with red=True AR(1) noise (~5 h correlation) and spot modulation."""
    from astropy.io import fits
    rng = np.random.default_rng(seed)
    for q in range(1, NQ + 1):
        a = C0 + (q - 1) * (QLEN + 60)
        cad = np.arange(a, a + QLEN)
        time = 130.0 + (cad - C0) * CADENCE_D
        white = 120e-6 * rng.standard_normal(cad.size)
        if red:
            e = 90e-6 * rng.standard_normal(cad.size); x = np.zeros(cad.size)
            for i in range(1, cad.size):
                x[i] = 0.9 * x[i - 1] + e[i]           # tau ~ 10 cadences, rms ~ 200 ppm
            spot = 1.5e-3 * np.sin(2 * np.pi * time / 9.3 + q) + 4e-4 * np.sin(2 * np.pi * time / 4.65)
            rel = white + x + spot
        else:
            rel = white
        flux = 3e4 * (1 + rel) * (1 + 2e-3 * q)
        err = np.full(cad.size, 3e4 * 120e-6)
        qual = np.zeros(cad.size, np.int32)
        g = slice(QLEN // 2, QLEN // 2 + 49)             # downlink: no data
        time[g] = np.nan; flux[g] = np.nan
        qual[QLEN // 2 - 3:QLEN // 2] |= 8
        qual[rng.choice(cad.size, 40, replace=False)] |= 128
        qual[rng.choice(cad.size, 10, replace=False)] |= 1
        k = rng.integers(100, cad.size - 100)
        qual[k:k + 3] |= 16; flux[k:k + 3] *= 1.01         # flagged brightening: gapped downstream
        cols = [fits.Column('CADENCENO', 'J', array=cad), fits.Column('TIME', 'D', array=time),
                fits.Column('PDCSAP_FLUX', 'E', array=flux.astype(np.float32)),
                fits.Column('PDCSAP_FLUX_ERR', 'E', array=err.astype(np.float32)),
                fits.Column('SAP_QUALITY', 'J', array=qual)]
        h0 = fits.PrimaryHDU(); h0.header['QUARTER'] = q; h0.header['KEPLERID'] = kic
        fits.HDUList([h0, fits.BinTableHDU.from_columns(cols)]).writeto(f'{d}/kplr{kic:09d}-q{q}_llc.fits')
    return C0 + NQ * (QLEN + 60) - 61


def stand_in_stitch(table, dump, kic):
    """Stand-in for stitch_dump.m: per quarter flux / median - 1 over the cadences TPS keeps, those it
    gaps (target gaps and data-anomaly flags) filled linearly plus white noise of the quarter's
    point-to-point scatter (TPS's fills carry noise too; a noiseless fill would give the whitener zero
    noise there) and listed as fills (de-emphasised)."""
    rng = np.random.default_rng(kic)
    T = np.loadtxt(table)
    n = T.shape[0]
    flux, tg, q, qual = T[:, 4], T[:, 6] != 0, T[:, 8].astype(int), T[:, 9].astype(np.int64)
    gap = tg | ((qual & ANOMALY_BITS) != 0)
    out = np.zeros(n); lab = np.full(n, -1.0)
    for k, qq in enumerate(np.unique(q[q >= 0]), start=1):
        idx = np.flatnonzero(q == qq)
        good = idx[~gap[idx]]
        m = np.median(flux[good])
        x = flux[good] / m - 1
        p2p = 1.4826 * np.median(np.abs(np.diff(x))) / np.sqrt(2)
        out[idx] = np.interp(idx, good, x)
        bad = idx[gap[idx]]
        out[bad] += p2p * rng.standard_normal(bad.size)
        lab[idx] = k
    os.makedirs(dump, exist_ok=True)
    w = lambda name, x: np.asarray(x, '<f8').tofile(os.path.join(dump, name))  # noqa: E731
    fill = np.flatnonzero(gap & (q >= 0)) + 1.0
    w('flux.f64', out); w('qlabel.f64', lab); w('outind.f64', np.zeros(n)); w('outfill.f64', [])
    w('posout.f64', []); w('gapidx.f64', []); w('fillidx.f64', fill); w('outidx.f64', []); w('discidx.f64', [])
    w('deemph0.f64', np.ones(n)); w('durations.f64', DR25_DURS)
    cph = 60 / 29.4243814
    with open(os.path.join(dump, 'meta.txt'), 'w') as f:
        f.write(f'kic {kic}\nncad {n}\nsr 3\ncph {cph:.17g}\ncpd {24 * cph:.17g}\nt0mjd {T[0, 2]:.10f}\n'
                f'minses 3\nrho 0.95\nt0start_mjd {T[0, 1]:.10f}\ntweak_cad 12\nsafemode_days 2\n'
                f'max_ar_order 25\nmax_corr_win_x 5\ndropout_thr 1000000\ntransit_thr 7.1\nvar_win_x 7\n'
                f'zero_cross 0\ndisc_shape 0 1\n')


def nasa_stitch(table, dump, kic):
    r = subprocess.run(['octave-cli', '-q', '--eval',
                        f"addpath('{ROOT}/tests/octave/pilot'); stitch_dump('{table}', {kic}, '{dump}');"],
                       cwd=ROOT, capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0 and os.path.exists(os.path.join(dump, 'meta.txt')), r.stdout[-2000:] + r.stderr[-2000:]


def nasa_available():
    kp = os.environ.get('KEPLER_PIPELINE', os.path.join(ROOT, 'third_party', 'kepler-pipeline'))
    return (os.environ.get('KR_E2E_NASA') == '1' and os.path.isdir(kp)
            and os.path.isdir(os.path.join(ROOT, 'build', 'prefold_shims'))
            and subprocess.run(['which', 'octave-cli'], capture_output=True).returncode == 0)


def one_star(d, kic, seed, red, mes_range, nasa=False):
    """-> dict(target, depth, P, dur, tce (search MES in the window), exp, meas)."""
    end = make_fits(d, kic, seed, red)
    table = os.path.join(d, 'table.txt')
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    env.update(KR_INJECT_RANDOM='1', KR_INJ_MES=mes_range, KR_INJ_PMIN='1.5', KR_INJ_PMAX='20')
    r = subprocess.run([sys.executable, EXPORT, d, table, str(C0), str(end), str(kic)], env=env,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    inj = open(table + '.inject').read().split()
    P, t0, dep, dur, target = (float(x) for x in inj[2:7])
    dump = os.path.join(d, 'dump')
    (nasa_stitch if nasa else stand_in_stitch)(table, dump, kic)
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    env.update(KR_INJ_FILE=table + '.inject', KR_GPU_LOCK_DIR='none', KR_PASSES='1',
               KR_MIN_PERIOD=f'{0.98 * P:.6f}', KR_MAX_PERIOD=f'{1.02 * P:.6f}', OMP_NUM_THREADS='2')
    r = subprocess.run([KRS, dump, '1e-6'], env=env, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr
    tce = [l.split() for l in r.stdout.splitlines() if l.startswith('tce ')]
    im = [l.split() for l in r.stdout.splitlines() if l.startswith('injmes ')]
    assert tce and im, r.stdout[-1500:] + r.stderr
    t = tce[0]
    ph = (float(t[6]) - t0) / P
    on = abs(float(t[5]) / P - 1) < 0.005 and abs(ph - round(ph)) * P < max(dur / 48, 0.05)
    return dict(target=target, depth=dep, P=P, dur=dur, tce=float(t[4]) if on else np.nan,
                exp=float(im[0][7]), meas=float(im[0][11]))


def run_set(red, seeds, mes_range='9,11', nasa=False):
    rows = []
    for s in seeds:
        with tempfile.TemporaryDirectory() as d:
            rows.append(one_star(d, 7000000 + s, s, red, mes_range, nasa))
    return rows


def summary(rows, label):
    g = lambda k: np.array([r[k] for r in rows])  # noqa: E731
    tgt, tce, exp, meas = g('target'), g('tce'), g('exp'), g('meas')
    with np.errstate(all='ignore'):
        print(f'{label}: n={len(rows)} found {np.isfinite(tce).sum()}  median tce/target {np.nanmedian(tce / tgt):.3f}'
              f'  exp/target {np.median(exp / tgt):.3f}  meas/exp {np.median(meas / exp):.3f}'
              f'  tce/exp {np.nanmedian(tce / exp):.3f}')
    for r in rows:
        print('   P %6.2f dur %5.2f target %6.2f depth %7.1f  tce %6.2f exp %6.2f meas %6.2f' %
              (r['P'], r['dur'], r['target'], r['depth'], r['tce'], r['exp'], r['meas']))
    return tgt, tce, exp, meas


def _check(rows, label, band):
    """band: allowed range of each median ratio. Measured on these seeds (stand-in stitching, MES 9-11):
    white exp/target ~0.99, red ~1.01-1.06; meas/exp and tce/exp 0.93-1.0. meas/exp sits below 1 because
    the whitener's moving noise estimate includes the transits and their in-transit noise (a dip made
    deeper by noise also raises the local noise estimate): about -1 in MES at MES 13, ~0 at MES 8 here.
    That loss is part of what completeness measures, so exp stays the label."""
    tgt, tce, exp, meas = summary(rows, label)
    assert np.isfinite(tce).all(), 'an injection was not found at its period and epoch'
    lo, hi = band
    for name, r in (('exp/target', exp / tgt), ('meas/exp', meas / exp), ('tce/exp', tce / exp),
                    ('tce/target', tce / tgt)):
        assert lo < np.median(r) < hi, (name, float(np.median(r)))


def test_white_noise_end_to_end():
    _check(run_set(False, range(1, 9)), 'white', (0.88, 1.1))


def test_red_noise_end_to_end():
    # AR(1) noise (~5 h) and spot modulation: TPS's whitening, not the box estimate, is what the search uses
    _check(run_set(True, range(11, 19)), 'red', (0.88, 1.12))


def test_nasa_stitching_end_to_end():
    if not nasa_available():
        print('skip test_nasa_stitching_end_to_end (set KR_E2E_NASA=1 with NASA code, Octave, make prefold-shims)')
        return
    _check(run_set(True, range(21, 24), nasa=True), 'red, NASA stitching', (0.8, 1.2))


if __name__ == '__main__':
    if not os.path.exists(KRS):
        sys.exit(f'{KRS} missing: make kr_search_cpu')
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn(); print('ok  ', name)
            except Exception as e:  # noqa: BLE001
                fails += 1; print('FAIL', name, repr(e))
    sys.exit(1 if fails else 0)
