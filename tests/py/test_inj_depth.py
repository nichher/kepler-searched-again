"""tools/inj_depth.py and the KR_INJECT* paths of tools/export_tps.py.
Run: python3 -m pytest tests/py/test_inj_depth.py   or   python3 tests/py/test_inj_depth.py"""
import hashlib, os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, '..', '..', 'tools')
sys.path.insert(0, TOOLS)
from inj_depth import (target_depth_ppm, expected_mes, transit_shape, search_valid, binned_scatter,  # noqa: E402
                       parse_range, duration_cadences, event_terms, quarter_scatter, CADENCE_D, ANOMALY_BITS)

EXPORT = os.path.join(TOOLS, 'export_tps.py')
EXPORT_BEFORE = os.path.join(HERE, 'fixtures', 'export_tps_before_d794b07.py')   # d794b07^, unchanged copy
INJ_VARS = ('KR_INJECT', 'KR_INJECT_RANDOM', 'KR_INJ_MES', 'KR_INJ_PMIN', 'KR_INJ_PMAX', 'KR_INVERT',
            'KR_CLIP_SINGLE')


def box_stat(signal, valid, tmjd, P, t0, dur_h, sigma1):
    """Independent check: white-noise box statistic of a known signal (fractional dip) over all
    valid cadences within the nominal duration, with the true per-cadence sigma."""
    ph = ((tmjd - t0) / P + 0.5) % 1.0 - 0.5
    box = valid & (np.abs(ph * P) <= dur_h / 48)
    return signal[box].sum() / (sigma1 * np.sqrt(box.sum()))


def white_lc(seed, nq=4, nper=4400, sigma=300e-6):
    rng = np.random.default_rng(seed)
    t = 55000 + np.arange(nq * nper) * CADENCE_D
    qtr = np.repeat(np.arange(nq), nper)
    flux = 1e4 * (1 + sigma * rng.standard_normal(t.size))
    return t, qtr, flux


def test_white_noise_depth_gives_target_for_injected_trapezoid():
    sigma = 300e-6
    for seed, (P, dur) in enumerate([(10.0, 4.0), (0.37, 1.0), (3.3, 1.7), (25.0, 8.0)]):
        t, qtr, flux = white_lc(10 + seed, sigma=sigma)
        valid = np.isfinite(flux)
        t0 = t[0] + 0.31 * P
        dep = target_depth_ppm(flux, qtr, t, P, t0, dur, 7.0)
        sig = dep * 1e-6 * transit_shape(t, P, t0, dur)
        got = box_stat(sig, valid, t, P, t0, dur, sigma)
        assert abs(got / 7.0 - 1) < 0.08, (P, dur, got)   # noise of the scatter estimate only


def centre_stat(signal, valid, tmjd, P, t0, dur_h, sigma1):
    """Independent check of the event rule: an event counts when the cadence nearest its centre is valid;
    it brings its full noise term (nd cadences) and the signal of its valid cadences strictly inside the
    duration."""
    nd = duration_cadences(dur_h)
    num, nev = 0.0, 0
    for e in range(int(np.ceil((tmjd[0] - t0) / P)) - 1, int((tmjd[-1] - t0) / P) + 2):
        tc = t0 + e * P
        c = int(np.argmin(np.abs(tmjd - tc)))
        if abs(tmjd[c] - tc) > CADENCE_D or not valid[c]:
            continue
        sel = valid & (np.abs(tmjd - tc) < dur_h / 48)
        num += signal[sel].sum(); nev += 1
    return num / (sigma1 * np.sqrt(nd * nev))


def test_partial_events_keep_their_full_noise_term():
    sigma = 300e-6
    t, qtr, flux = white_lc(3, sigma=sigma)
    P, t0, dur = 5.0, 55001.3, 6.0
    ph = ((t - t0) / P + 0.5) % 1.0 - 0.5
    ev = np.round((t - t0) / P).astype(int)
    # every second event loses its first ~40% (centre kept): it keeps its noise term, loses that signal
    cut = (ev % 2 == 0) & (ph * P < -0.1 * dur / 24) & (np.abs(ph * P) <= dur / 48)
    flux[cut] = np.nan
    valid = np.isfinite(flux)
    dep = target_depth_ppm(flux, qtr, t, P, t0, dur, 8.0)
    got = centre_stat(dep * 1e-6 * transit_shape(t, P, t0, dur), valid, t, P, t0, dur, sigma)
    assert abs(got / 8.0 - 1) < 0.08, got
    # counting a partial event by its own cadences only (the d794b07/98ad131 rule) asks for less depth
    old = box_stat(dep * 1e-6 * transit_shape(t, P, t0, dur), valid, t, P, t0, dur, sigma)
    assert old > 1.05 * got, (old, got)


def test_event_with_gapped_centre_drops_out():
    t, qtr, flux = white_lc(8, sigma=300e-6)
    P, t0, dur = 5.0, 55001.3, 6.0
    full = target_depth_ppm(flux, qtr, t, P, t0, dur, 8.0)
    ev = np.round((t - t0) / P).astype(int)
    centre = (np.abs(t - t0 - ev * P) < 0.6 * CADENCE_D) & (ev % 2 == 0)
    f2 = flux.copy(); f2[centre] = np.nan                  # only the centre cadence of every second event
    half = target_depth_ppm(f2, qtr, t, P, t0, dur, 8.0)
    assert 1.3 < half / full < 1.5, half / full            # ~ sqrt(2): half the events left


def test_edge_cadences_with_zero_shape_are_not_counted():
    P, t0, dur = 10.0, 0.0, 2.4                             # dur / 2 = 0.05 d
    t = np.array([-0.06, -0.05, 0.0, 0.05, 0.06])
    valid = np.ones(t.size, bool); qtr = np.zeros(t.size, int)
    q, m = event_terms(valid, qtr, t, P, t0, dur, 1)
    assert q.tolist() == [0] and m.tolist() == [1.0]       # only the centre: shape 1; the edges are 0 and out


def test_noise_per_quarter():
    rng = np.random.default_rng(9)
    nper = 4400
    t = 55000 + np.arange(2 * nper) * CADENCE_D
    qtr = np.repeat([0, 1], nper)
    s1 = np.where(qtr == 0, 100e-6, 400e-6)
    flux = 1e4 * (1 + s1 * rng.standard_normal(t.size))
    sq = quarter_scatter(flux, np.isfinite(flux), qtr, duration_cadences(3.0))
    nd = duration_cadences(3.0)
    assert abs(sq[0] * np.sqrt(nd) / 100e-6 - 1) < 0.1 and abs(sq[1] * np.sqrt(nd) / 400e-6 - 1) < 0.1, sq
    P, t0, dur = 7.0, 55002.0, 3.0
    dep = target_depth_ppm(flux, qtr, t, P, t0, dur, 10.0)
    # matched filter with the true noise of each quarter: events of the quiet quarter dominate
    num = den = 0.0
    for e in range(0, int((t[-1] - t0) / P) + 1):
        c = int(np.argmin(np.abs(t - t0 - e * P)))
        sel = np.abs(t - t0 - e * P) < dur / 48
        sD = s1[c] / np.sqrt(nd)
        num += dep * 1e-6 * transit_shape(t[sel], P, t0, dur).sum() / nd / sD ** 2; den += 1 / sD ** 2
    assert abs(num / np.sqrt(den) / 10.0 - 1) < 0.1, num / np.sqrt(den)
    # one whole-mission noise value (between the two) gives the quiet quarter too much noise
    sD_all = binned_scatter(flux, np.isfinite(flux), qtr, nd)
    one = expected_mes(dep, flux, qtr, t, P, t0, dur, sigma_q={0: sD_all, 1: sD_all})
    assert one < 0.9 * 10.0, one


def test_gaps_reduce_signal():
    t, qtr, flux = white_lc(2, nq=1, sigma=2e-4)
    full = target_depth_ppm(flux, qtr, t, 10.0, 55003.0, 4.0, 7.0)
    flux[t > 55045] = np.nan                           # lose the second half
    half = target_depth_ppm(flux, qtr, t, 10.0, 55003.0, 4.0, 7.0)
    assert 1.15 < half / full < 1.55   # sqrt(9/5) = 1.34; scatter estimate from ~120 bins varies ~7%


def test_noise_bins_stay_inside_valid_segments():
    """Offsets between segments (jumps at gaps) must not enter the scatter."""
    t, qtr, flux = white_lc(4, nq=2, sigma=200e-6)
    nd = duration_cadences(3.0)
    base = binned_scatter(flux, np.isfinite(flux), qtr, nd)
    assert abs(base * np.sqrt(nd) / 200e-6 - 1) < 0.1
    gap = np.zeros(t.size, bool)
    gap[100::100] = True                              # a one-cadence gap every 100, flux steps 0.5% at each
    stepped = flux * (1 + 5e-3 * np.cumsum(gap))
    stepped[gap] = np.nan
    v2 = np.isfinite(stepped)
    assert abs(binned_scatter(stepped, v2, qtr, nd) / base - 1) < 0.1
    # the old estimator (finite data compacted, then median-filtered and binned across the gaps)
    x = stepped[v2]
    from numpy.lib.stride_tricks import sliding_window_view as swv
    r = x / np.median(swv(np.pad(x, 24, mode='edge'), 49), axis=1) - 1
    m = r[:r.size // nd * nd].reshape(-1, nd).mean(axis=1)
    assert 1.4826 * np.median(np.abs(m - np.median(m))) > 1.15 * base   # 1.22 here


def test_scatter_calibrated_for_long_durations():
    """The 1-day running median absorbs noise at long durations; the white-noise calibration undoes it."""
    t, qtr, flux = white_lc(6, nq=4, sigma=200e-6)
    v = np.isfinite(flux)
    for dur in (6.0, 8.0, 11.0):
        nd = duration_cadences(dur)
        raw = binned_scatter(flux, v, qtr, nd, calib_reps=0) * np.sqrt(nd) / 200e-6
        cal = binned_scatter(flux, v, qtr, nd) * np.sqrt(nd) / 200e-6
        assert abs(cal - 1) < 0.08 and cal > raw, (dur, raw, cal)


def test_search_valid_mask():
    present = np.array([1, 1, 1, 1, 1, 0], bool)
    flux = np.array([1, np.nan, 1, 1, 1, 1.0])
    mid = np.array([1, 1, np.nan, 1, 1, 1.0])
    sig = np.array([1, 1, 1, -1, np.nan, 1.0])
    q0 = np.zeros(6, int)
    assert search_valid(present, flux, mid, sig, q0).tolist() == [True, False, False, False, False, False]
    # TPS data-anomaly bits (make_tps_input.m -> validate_tps_input_structure.m gaps them); others are data
    one = np.ones(4, bool)
    for bit, ok in [(1, False), (2, False), (4, False), (8, False), (16, False), (128, False),
                    (32, True), (1024, True), (8192, True), (1 << 17, True)]:
        assert search_valid(one, np.ones(4), np.ones(4), np.ones(4), np.array([0, bit, 0, 0])).tolist() \
            == [True, ok, True, True], bit
    assert ANOMALY_BITS == 159


def test_invalid_inputs_raise():
    t, qtr, flux = white_lc(5, nq=1)
    for bad in [dict(P=0.0), dict(P=-1.0), dict(dur_h=0.0), dict(P=np.nan), dict(mes=np.nan), dict(mes=-2.0)]:
        kw = dict(P=10.0, t0=55003.0, dur_h=4.0, mes=7.0); kw.update(bad)
        try:
            target_depth_ppm(flux, qtr, t, kw['P'], kw['t0'], kw['dur_h'], kw['mes'])
        except ValueError:
            continue
        raise AssertionError(f'no error for {bad}')
    try:
        target_depth_ppm(np.full(t.size, np.nan), qtr, t, 10.0, 55003.0, 4.0, 7.0)
        raise AssertionError('all-NaN flux gave a depth')
    except ValueError:
        pass
    for txt in ['7', '7,6', '0,5', 'nan,9', '5,inf', 'a,b', '5,6,7']:
        try:
            parse_range(txt, 'KR_INJ_MES')
            raise AssertionError(txt)
        except ValueError:
            pass
    assert parse_range('5.5,9', 'X') == (5.5, 9.0)


# ---- export_tps.py end to end on synthetic Kepler files ------------------------------------------------

def make_fits(d, kic=1234567, seed=0):
    from astropy.io import fits
    rng = np.random.default_rng(seed)
    c0, step = 1105, CADENCE_D
    for q, (a, b) in enumerate([(1105, 3200), (3300, 6200)], start=1):
        cad = np.arange(a, b)
        time = 130.0 + (cad - c0) * step
        flux = 2e4 * (1 + 250e-6 * rng.standard_normal(cad.size)) * (1 + 1e-3 * q)
        err = np.full(cad.size, 5.0)
        qual = np.zeros(cad.size, np.int32)
        time[50:60] = np.nan                       # invalid TIME -> cadence gap
        flux[400:420] = np.nan                     # missing flux
        err[900] = -1.0; err[901] = np.nan         # bad uncertainties
        qual[1000] = 128
        cols = [fits.Column('CADENCENO', 'J', array=cad), fits.Column('TIME', 'D', array=time),
                fits.Column('PDCSAP_FLUX', 'E', array=flux.astype(np.float32)),
                fits.Column('PDCSAP_FLUX_ERR', 'E', array=err.astype(np.float32)),
                fits.Column('SAP_QUALITY', 'J', array=qual)]
        h0 = fits.PrimaryHDU(); h0.header['QUARTER'] = q; h0.header['KEPLERID'] = kic
        fits.HDUList([h0, fits.BinTableHDU.from_columns(cols)]).writeto(f'{d}/kplr{kic:09d}-q{q}_llc.fits')


def run_export(script, d, out, env_extra=None, kic=1234567):
    env = {k: v for k, v in os.environ.items() if k not in INJ_VARS}
    env.update(env_extra or {})
    return subprocess.run([sys.executable, script, d, out, '1105', '6300', str(kic)], env=env,
                          capture_output=True, text=True)


def digest(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def _with_fits(fn):
    with tempfile.TemporaryDirectory() as d:
        make_fits(d)
        return fn(d)


def test_no_injection_output_identical_to_before_d794b07():
    def go(d):
        for extra in [None, {'KR_INVERT': '1'}, {'KR_CLIP_SINGLE': '6'}]:
            a, b = run_export(EXPORT, d, f'{d}/new.txt', extra), run_export(EXPORT_BEFORE, d, f'{d}/old.txt', extra)
            assert a.returncode == 0 and b.returncode == 0, (a.stderr, b.stderr)
            assert digest(f'{d}/new.txt') == digest(f'{d}/old.txt'), extra
            assert not os.path.exists(f'{d}/new.txt.inject')
    _with_fits(go)


def test_random_and_manual_injection_identical_to_before_d794b07():
    def go(d):
        for extra in [{'KR_INJECT_RANDOM': '1'}, {'KR_INJECT_RANDOM': '1', 'KR_INJ_PMIN': '1', 'KR_INJ_PMAX': '30'},
                      {'KR_INJECT': '3.1,55001.2,500,3.0;7.7,55004.9,250.5,5.25'}]:
            a, b = run_export(EXPORT, d, f'{d}/new.txt', extra), run_export(EXPORT_BEFORE, d, f'{d}/old.txt', extra)
            assert a.returncode == 0 and b.returncode == 0, (a.stderr, b.stderr)
            assert digest(f'{d}/new.txt') == digest(f'{d}/old.txt'), extra
            assert open(f'{d}/new.txt.inject').read() == open(f'{d}/old.txt.inject').read(), extra
            assert len(open(f'{d}/new.txt.inject').read().split()) % 6 == 0   # inj kic P t0 depth dur
    _with_fits(go)


def test_inj_mes_export_hits_target_from_written_spec():
    def go(d):
        r0 = run_export(EXPORT, d, f'{d}/plain.txt')
        r = run_export(EXPORT, d, f'{d}/inj.txt', {'KR_INJECT_RANDOM': '1', 'KR_INJ_MES': '7,7',
                                                   'KR_INJ_PMIN': '1', 'KR_INJ_PMAX': '5'})
        assert r0.returncode == 0 and r.returncode == 0, r.stderr
        f = open(f'{d}/inj.txt.inject').read().split()
        P, t0, dep, dur, mes = (float(x) for x in f[2:7])
        assert mes == 7.0
        a = np.loadtxt(f'{d}/plain.txt'); b = np.loadtxt(f'{d}/inj.txt')
        flagged = (a[:, 9].astype(int) & ANOMALY_BITS) != 0
        assert flagged.sum() == 2                       # make_fits flags one cadence 128 per quarter
        valid = (a[:, 6] == 0) & ~flagged
        # the written spec reproduces the target on the exported (pre-injection) light curve, over the
        # cadences the search keeps (quality-flagged ones excluded)
        e = expected_mes(dep, a[:, 4], a[:, 8].astype(int), a[:, 2], P, t0, dur, valid=valid)
        assert abs(e / 7.0 - 1) < 2e-3, e      # only the 6-decimal flux text of the export differs
        # and what was injected is that trapezoid at that depth
        v0 = a[:, 6] == 0
        frac = 1 - b[v0, 4] / a[v0, 4]
        want = dep * 1e-6 * transit_shape(a[v0, 2], P, t0, dur)
        assert np.max(np.abs(frac - want)) < 1e-6
        # the signal file kr_search whitens: that fraction, 0 where the search has no data
        sg = np.fromfile(f'{d}/inj.txt.inject.sig0.f64')
        assert sg.size == a.shape[0]
        assert np.allclose(sg[valid], -dep * 1e-6 * transit_shape(a[valid, 2], P, t0, dur), rtol=0, atol=1e-9)  # times written to 1e-8 d
        assert np.all(sg[~valid] == 0)
    _with_fits(go)


def test_bad_settings_refused_before_any_output():
    def go(d):
        for extra in [{'KR_INJECT_RANDOM': '1', 'KR_INJ_MES': '9,5.5'},
                      {'KR_INJECT_RANDOM': '1', 'KR_INJ_MES': 'nan,9'},
                      {'KR_INJECT_RANDOM': '1', 'KR_INJ_MES': '7'},
                      {'KR_INJECT_RANDOM': '1', 'KR_INJ_PMIN': '0', 'KR_INJ_PMAX': '5'},
                      {'KR_INJECT': '-3,55001,500,3'},
                      {'KR_INJECT': '3,55001,-500,3'},
                      {'KR_INJECT': '3,55001,0,3'},
                      {'KR_INJECT': '3,55001,1e6,3'},
                      {'KR_INJECT': '3,55001,500,0'},
                      {'KR_INJECT': '3,55001,500,3', 'KR_INVERT': '1'},
                      {'KR_INJECT_RANDOM': '1', 'KR_INJ_MES': '5.5,9', 'KR_INVERT': '1'}]:
            out = f'{d}/bad.txt'
            r = run_export(EXPORT, d, out, extra)
            assert r.returncode != 0, extra
            assert 'export_tps.py' in r.stderr and 'Traceback' not in r.stderr, (extra, r.stderr)
            assert not os.path.exists(out) and not os.path.exists(out + '.inject'), extra
    _with_fits(go)


def test_inj_mes_depth_leaves_out_cadences_that_clipping_removes():
    """KR_CLIP_SINGLE gaps single-cadence outliers after injection (as for a real transit); the depth is set
    on the cadences that remain."""
    def go(d):
        from astropy.io import fits
        for f in sorted(os.listdir(d)):                 # strong one-cadence spikes, 4% of the cadences
            h = fits.open(os.path.join(d, f), mode='update')
            fl = h[1].data['PDCSAP_FLUX']
            idx = np.random.default_rng(len(f)).choice(np.arange(50, fl.size - 50, 3), fl.size // 25, replace=False)
            fl[idx] *= 1 + 20 * 250e-6
            h.flush(); h.close()
        env = {'KR_INJECT_RANDOM': '1', 'KR_INJ_MES': '7,7', 'KR_INJ_PMIN': '1', 'KR_INJ_PMAX': '5', 'KR_CLIP_SINGLE': '6'}
        r = run_export(EXPORT, d, f'{d}/inj.txt', env)
        r0 = run_export(EXPORT, d, f'{d}/plain.txt', {'KR_CLIP_SINGLE': '6'})
        r1 = run_export(EXPORT, d, f'{d}/raw.txt')
        assert r.returncode == 0 and r0.returncode == 0 and r1.returncode == 0, r.stderr
        P, t0, dep, dur, mes = (float(x) for x in open(f'{d}/inj.txt.inject').read().split()[2:7])
        a = np.loadtxt(f'{d}/plain.txt'); raw = np.loadtxt(f'{d}/raw.txt')
        assert (a[:, 6] != 0).sum() > (raw[:, 6] != 0).sum() + 100        # clipping removed the spikes
        kept = (a[:, 6] == 0) & ((a[:, 9].astype(int) & ANOMALY_BITS) == 0)
        e = expected_mes(dep, a[:, 4], a[:, 8].astype(int), a[:, 2], P, t0, dur, valid=kept)
        assert abs(e / 7.0 - 1) < 2e-3, e
        # with the spikes counted as data (the order before this fix) the depth comes out different
        keep_raw = (raw[:, 6] == 0) & ((raw[:, 9].astype(int) & ANOMALY_BITS) == 0)
        e_raw = expected_mes(dep, raw[:, 4], raw[:, 8].astype(int), raw[:, 2], P, t0, dur, valid=keep_raw)
        assert abs(e_raw / 7.0 - 1) > 5e-3, e_raw
    _with_fits(go)


if __name__ == '__main__':
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn(); print('ok  ', name)
            except Exception as e:  # noqa: BLE001
                fails += 1; print('FAIL', name, repr(e))
    sys.exit(1 if fails else 0)
