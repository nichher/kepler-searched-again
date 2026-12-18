"""Synthetic tests for the circumbinary-planet tools (tools/analysis/cbp): eclipse-window overlap, short-flare
clipping, the shared event selector, and its use in cbp_qats, cbp_injrec and cbp_known_check.
Run: python3 tests/py/test_cbp.py   (or pytest)."""
import csv
import importlib.util
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CBP = ROOT / 'tools' / 'analysis' / 'cbp'


def load(name):
    spec = importlib.util.spec_from_file_location(name + '_under_test', CBP / f'{name}.py')
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


SEARCH = load('cbp_search')
SEL = load('cbp_select')
FIELDS = ['kic', 'kind', 't', 'phase', 'dur_h', 'depth_ppm', 'snr', 'cover', 'gap_dist_d', 'n_detrend', 'in_pad', 'in_glitch', 'note']


def ev(kic, kind, t, snr, depth=2000.0, dur=6.0, phase=None, in_pad=0, n_detrend=3, gap=5.0, cover=1.0, note=''):
    return dict(kic=str(kic), kind=kind, t=str(t), phase=str(phase if phase is not None else (t * 0.137) % 1.0),
                dur_h=str(dur), depth_ppm=str(depth), snr=str(snr), cover=str(cover), gap_dist_d=str(gap),
                n_detrend=str(n_detrend), in_pad=str(in_pad), note=note)


def write_events(path, rows):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, '') for k in FIELDS})


def run(script, *args):
    # no -I: CI installs numpy with pip --user, which isolated mode hides; the scripts load cbp_select by path
    return subprocess.run([sys.executable, str(CBP / script), *map(str, args)], capture_output=True, text=True)


# ---------------------------------------------------------------- finding 1: exact interval overlap
def test_window_between_box_samples_counts_as_overlap():
    P, t0 = 10.0, 0.0
    # 18 h box centred at phase 0.5; a 2 h padded window centred 4.5 h after the box centre lies strictly
    # between the centre and end samples (9 h apart)
    tc, hw = 5.0, 9.0 / 24.0
    a = (tc + 3.5 / 24.0) / P
    b = (tc + 5.5 / 24.0) / P
    wins = [(a, b)]
    tt3 = np.array([tc - hw, tc, tc + hw])
    sampled = SEARCH.in_windows(np.mod((tt3 - t0) / P, 1.0), wins).any()
    assert not sampled                      # the old 3-sample test missed it
    assert SEARCH.box_overlaps_windows(tc, hw, t0, P, wins)


def test_overlap_wraps_through_phase_zero_and_padded_ranges():
    P, t0 = 10.0, 0.0
    hw = 3.0 / 24.0
    # window padded below phase 0 (as pad_windows produces): (-0.02, 0.01)
    wins = [(-0.02, 0.01)]
    assert SEARCH.box_overlaps_windows(9.85, hw, t0, P, wins)       # box 9.725-9.975 -> phase 0.9725-0.9975
    assert SEARCH.box_overlaps_windows(20.05, hw, t0, P, wins)      # next cycle: box phase 0.0005-0.0255
    assert not SEARCH.box_overlaps_windows(5.0, hw, t0, P, wins)
    # window extending above phase 1 (wrapped eclipse): (0.97, 1.03)
    assert SEARCH.box_overlaps_windows(30.2, hw, t0, P, [(0.97, 1.03)])
    # box just outside: ends 0.001 in phase before the window starts
    tc = 0.4 * P - 0.01 - hw
    assert not SEARCH.box_overlaps_windows(tc, hw, t0, P, [(0.4, 0.45)])
    assert SEARCH.box_overlaps_windows(tc + 0.02, hw, t0, P, [(0.4, 0.45)])
    assert not SEARCH.box_overlaps_windows(5.0, hw, t0, P, [])


# ---------------------------------------------------------------- finding 4: short flares clipped
def _noise(n=3000, seed=1):
    return 1.0 + np.random.default_rng(seed).normal(0, 1e-3, n)


def test_short_flares_are_clipped():
    for L in (2, 3):
        fl = _noise()
        fl[1000:1000 + L] += 0.010          # ~10 sigma, 2-3 cadences
        out, n = SEARCH.clip_flares(fl)
        assert n >= 1, L
        assert np.all(out[999:1000 + L + 4] == 1.0), L


def test_weak_short_bump_and_symmetric_long_bump_are_kept():
    fl = _noise()
    fl[1000:1002] += 0.0045                 # ~4.5 sigma, 2 cadences: below FLARE_SHORT_AMP
    fl[2000:2008] += 0.006 * np.array([0.3, 0.6, 0.9, 1.0, 1.0, 0.9, 0.6, 0.3])   # symmetric 8-cadence bump
    out, n = SEARCH.clip_flares(fl)
    assert n == 0
    assert np.array_equal(out, fl)


def test_long_flare_still_clipped():
    fl = _noise()
    fl[500:510] += 0.012 * np.exp(-np.arange(10) / 4.0)  # fast rise, slow decay, ~6 cadences above 3 sigma
    out, n = SEARCH.clip_flares(fl)
    assert n == 1 and np.all(out[499:505] == 1.0)


# ---------------------------------------------------------------- shared selector
def test_clean_event_rules():
    good = ev(1, 'dip', 100.0, 20)
    assert SEL.clean_event(good)
    assert not SEL.clean_event({**good, 'in_pad': '1'})
    assert not SEL.clean_event({**good, 'depth_ppm': '60000'})
    assert not SEL.clean_event({**good, 'depth_ppm': '-60000'})
    assert not SEL.clean_event({**good, 'n_detrend': '1'})
    assert not SEL.clean_event({**good, 'gap_dist_d': '0.2'})
    assert not SEL.clean_event({**good, 'cover': '0.5'})
    assert not SEL.clean_event({k: v for k, v in good.items() if k != 'in_pad'})     # old file: no in_pad
    assert not SEL.clean_event({**good, 'n_detrend': ''})


# ---------------------------------------------------------------- finding 2: QATS honours in_pad
def test_qats_ignores_in_pad_strings():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        samp = d / 'samp.csv'
        samp.write_text('kic,period,bjd0\n1,10.0,54970.0\n2,10.0,54970.0\n')
        known = d / 'known.txt'
        known.write_text('# none\n')
        rows = []
        # star 1: a 4-event string at Pp = 100 d, all eclipse-edge (in_pad); star 2: the same string, clean
        for k, ip in ((1, 1), (2, 0)):
            for i, t in enumerate((150.0, 250.3, 349.8, 450.1)):
                rows.append(ev(k, 'dip', t, 9.0, depth=1500, phase=0.11 + 0.1 * i, in_pad=ip))
            rows.append(ev(k, 'flip', 77.0, 6.0))
        write_events(d / 'ev.csv', rows)
        (d / 'ev_status.txt').write_text('1 ok n=1\n2 ok n=1\n')
        r = run('cbp_qats.py', d / 'ev.csv', samp, known, d / 'q')
        assert r.returncode == 0, r.stderr
        S = {(x['kic'], x['kind']): float(x['S']) for x in csv.DictReader(open(d / 'q_strings.csv'))}
        assert S.get(('1', 'dip'), 0.0) == 0.0
        assert S[('2', 'dip')] > 15


# ---------------------------------------------------------------- finding 3: injection uses the same selector
def test_injrec_rejects_deep_dip_near_injected_transit():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        rows = [ev(1, 'inj', 300.0, 0, depth=1000, dur=6.0, cover=0, note='Pp=100'),
                ev(1, 'inj', 400.0, 0, depth=1000, dur=6.0, cover=0, note='Pp=100'),
                ev(1, 'dip', 300.05, 80.0, depth=80000, dur=6.0),       # deep eclipse-like dip: not a recovery
                ev(2, 'inj', 300.0, 0, depth=1000, dur=6.0, cover=0),
                ev(2, 'dip', 300.05, 30.0, depth=1100, dur=6.0)]       # genuine recovery
        write_events(d / 'ev_inj.csv', rows)
        (d / 'strings.csv').write_text('kic,kind,known,n_events,max_single,S,Pp,n_used,times,snrs,depths\n')
        r = run('cbp_injrec.py', d / 'ev_inj.csv', d / 'strings.csv', 10.0, 15.0)
        assert r.returncode == 0, r.stderr
        line = next(l for l in r.stdout.splitlines() if '1000-2000' in l)
        assert 'single transits recovered 1/3' in line, line


# ---------------------------------------------------------------- finding 5: known check asserts per system
def _known_setup(d, dips_star2):
    known = d / 'known.txt'
    known.write_text('# kic name Pp\n11 Sys-A 100.0\n22 Sys-B 200.0\n33 Sys-C 300.0\n')
    tr = d / 'tr.csv'
    tr.write_text('# test\nkic,name,planet,t_bjd2455,t_bkjd,dur_h,source\n'
                  '22,Sys-B,b,0,300.0,6,test\n22,Sys-B,b,0,500.0,6,test\n22,Sys-B,b,0,700.0,6,test\n')
    exp = d / 'exp.csv'
    exp.write_text('kic,name,min_hit,min_any\n11,Sys-A,2,2\n22,Sys-B,2,2\n33,Sys-C,0,0\n')
    thr = d / 'thr.json'
    thr.write_text('{"bins": [[0, 2.5], [2.5, 5], [5, 10], [10, 99]], "thr": [26, 21, 20, 17]}')
    rows = [ev(11, 'dip', 100.0, 30), ev(11, 'dip', 200.5, 30), ev(33, 'flip', 5.0, 8)]  # Sys-A: period pair
    rows += dips_star2
    write_events(d / 'ev.csv', rows)
    return known, tr, exp, thr


def test_known_check_passes_and_fails_per_system():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        ok = [ev(22, 'dip', 300.1, 25), ev(22, 'dip', 500.0, 22), ev(22, 'dip', 650.0, 40)]   # 650 is no published time
        known, tr, exp, thr = _known_setup(d, ok)
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp, d / 'out.txt')
        assert r.returncode == 0, r.stdout + r.stderr
        assert 'RESULT: PASS' in (d / 'out.txt').read_text()
        # lose one published transit (now below threshold) -> Sys-B fails
        lost = [ev(22, 'dip', 300.1, 25), ev(22, 'dip', 500.0, 15), ev(22, 'dip', 650.0, 40)]
        known, tr, exp, thr = _known_setup(d, lost)
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp)
        assert r.returncode == 1 and 'FAIL: Sys-B' in r.stdout, r.stdout
        # an eclipse-edge dip (in_pad) at a published time does not count either
        pad = [ev(22, 'dip', 300.1, 25), ev(22, 'dip', 500.0, 30, in_pad=1)]
        known, tr, exp, thr = _known_setup(d, pad)
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp)
        assert r.returncode == 1, r.stdout


def test_known_check_fails_when_system_not_searched():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        known, tr, exp, thr = _known_setup(d, [])
        write_events(d / 'ev.csv', [ev(11, 'dip', 100.0, 30), ev(11, 'dip', 200.5, 30)])   # Sys-C missing
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp)
        assert r.returncode == 1 and 'NOT SEARCHED' in r.stdout and 'Sys-C' in r.stdout, r.stdout


# ---------------------------------------------------------------- v3: gap cut, active glitch cadences, physics trains
def test_gap_cut_is_025():
    good = ev(1, 'dip', 100.0, 20)
    assert SEL.clean_event({**good, 'gap_dist_d': '0.25'}) and SEL.clean_event({**good, 'gap_dist_d': '0.3'})
    assert not SEL.clean_event({**good, 'gap_dist_d': '0.24'})


def test_active_glitch_cadences():
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / 'prof.csv'
        t = 200 + np.arange(50) * SEARCH.CAD
        lo = np.full(50, 0.015); hi = np.full(50, 0.015)
        lo[20:23] = 0.08                  # many stars dip together: active
        lo[40] = 0.06; hi[40] = 0.06      # noisy both ways: not active
        p.write_text('t_bkjd,median_sigma,n_stars,frac_lo,frac_hi\n' +
                     ''.join(f'{a:.5f},0,300,{b},{c}\n' for a, b, c in zip(t, lo, hi)))
        st, en = SEARCH.load_active(str(p))
        assert st.size == 1 and st[0] < t[20] and en[0] > t[22]
        assert not SEARCH.in_intervals(np.array([t[40], t[10]]), st, en).any()


def _phys():
    return load('cbp_phys')


def test_phys_predict_crosses_moving_stars():
    PH = _phys()
    a1, R1, a2, R2, J = PH.star_params(0.08, 0.3, 0.5)
    Pb, Pp = 10.0, 600.0                  # slow planet: the primary can be crossed more than once per conjunction
    vp = 2 * np.pi * (Pp / Pb) ** (2 / 3) / Pp
    tr = PH.predict(100.0, Pp, vp, a1, R1, a2, R2, J, Pb, 0.0, 1500.0)
    assert tr and all(abs(c - (100.0 + Pp * round((c - 100.0) / Pp))) < (a2 + R2) / vp + 0.1 for c, L, st in tr)
    assert {st for c, L, st in tr} == {1, 2}
    assert max(sum(1 for c, L, st in tr if st == 1 and abs(c - k) < 20) for k in (100.0, 700.0, 1300.0)) >= 1


def test_phys_search_finds_planted_train():
    PH = _phys()
    rng = np.random.default_rng(3)
    cad = SEARCH.CAD
    n = int(1400 / cad)
    widths = np.array([4., 6., 8., 12., 16., 24., 36.])
    Z = rng.normal(0, 1, (widths.size, n))
    a1, R1, a2, R2, J = PH.star_params(0.1, 0.2, 0.6)
    Pb, Pp, Tp, tg0 = 9.0, 61.0, 140.0, 120.0
    vp = 2 * np.pi * (Pp / Pb) ** (2 / 3) / Pp
    lmap = np.array([int(np.argmin(np.abs(widths - max(PH.CHORD * L, widths[0])))) for L in range(PH.LMAX)])
    for c, L, st in PH.predict(Tp, Pp, vp, a1, R1, a2, R2, J, Pb, 0.0, tg0 + n * cad):
        if st == 1:
            g = int(round((c - tg0) / cad)); wi = lmap[min(int(round(L / cad)), PH.LMAX - 1)]
            if 0 <= g < n:
                Z[wi, max(0, g - 1):g + 2] += 4.0
    tc = np.arange(tg0 - 30, tg0 + n * cad + 0.5, PH.DT)
    s, w, nt = PH.conj_scores(tc, vp, a1, R1, a2, R2, J, Pb, 0.0, tg0, cad, Z, widths, lmap)
    periods = Pp * (1 + np.arange(-20, 21) * PH.DT / 1400)
    S, P, T, seg = PH.fold_best(s, w, nt, float(tc[0]), PH.DT, periods, tc.size // 2)
    assert S > 8 and abs(P - Pp) < 0.1 and abs(((T - Tp) + Pp / 2) % Pp - Pp / 2) < 0.3, (S, P, T)
    sn, wn, ntn = PH.conj_scores(tc, vp, a1, R1, a2, R2, J, Pb, 0.0, tg0, cad, rng.normal(0, 1, Z.shape), widths, lmap)
    assert PH.fold_best(sn, wn, ntn, float(tc[0]), PH.DT, periods, tc.size // 2)[0] < S / 2


def test_known_check_phys_gate():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        ok = [ev(22, 'dip', 300.1, 25), ev(22, 'dip', 500.0, 22)]
        known, tr, exp, thr = _known_setup(d, ok)
        exp.write_text('kic,name,min_hit,min_any,min_phys\n11,Sys-A,2,2,0\n22,Sys-B,2,2,1\n33,Sys-C,0,0,0\n')
        thr.write_text('{"bins": [[0, 2.5], [2.5, 5], [5, 10], [10, 99]], "thr": [26, 21, 20, 17], '
                       '"phys_thr": [9, 9, 9, 9]}')
        rows = list(csv.DictReader(open(d / 'ev.csv')))
        good = ev(22, 'pdip', 290.0, 12.0, note='Pp=200.0;seg=0;q=0.5;tr=300.05:6:1:5.0|500.2:6:1:4.0|700.4:6:1:3.0')
        good['dur_h'] = '1'
        write_events(d / 'ev.csv', rows + [good])
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp)
        assert r.returncode == 0, r.stdout + r.stderr
        weak = {**good, 'snr': '8.0'}           # below the bin threshold -> the expected train is lost
        write_events(d / 'ev.csv', rows + [weak])
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp)
        assert r.returncode == 1 and 'physics train' in r.stdout, r.stdout



def test_known_check_string_gate():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        known, tr, exp, thr = _known_setup(d, [ev(22, 'dip', 300.1, 25), ev(22, 'dip', 500.0, 22)])
        exp.write_text('kic,name,min_hit,min_any,min_str\n11,Sys-A,2,2,0\n22,Sys-B,2,2,1\n33,Sys-C,0,0,0\n')
        thr.write_text('{"bins": [[0, 2.5], [2.5, 5], [5, 10], [10, 99]], "thr": [26, 21, 20, 17], "string_S": 15}')
        st = d / 'q_strings.csv'
        hdr = 'kic,kind,known,n_events,max_single,S,Pp,n_used,times,snrs,depths\n'
        st.write_text(hdr + '22,dip,Sys-B,3,25,33.0,200,2,300.1;500.0,25;22,2000;2000\n')
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp, d / 'o.txt', st)
        assert r.returncode == 0, r.stdout + r.stderr
        st.write_text(hdr + '22,dip,Sys-B,3,25,33.0,200,2,300.1;650.0,25;22,2000;2000\n')   # 1 published only
        r = run('cbp_known_check.py', d / 'ev.csv', known, thr, tr, exp, d / 'o.txt', st)
        assert r.returncode == 1 and 'QATS string' in r.stdout, r.stdout


if __name__ == '__main__':
    n = 0
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            fn()
            n += 1
    print(f'{n} tests passed')
