#!/usr/bin/env python3
"""vet_periodic on synthetic light curves (no network): a real 400 ppm transit passes, and the
centroid statistic is about 1 when the centroid is pure noise (it was ~sqrt(n_tr) too large)."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import vet_periodic as vp  # noqa: E402


def fake_lc(seed, depth=400e-6, P=5.0, ep=55000.3, dur_h=3.0, cen_shift=0.0, other=None, red=0.0):
    rng = np.random.default_rng(seed)
    t = np.concatenate([55000 + 93 * q + np.arange(0, 88, vp.CAD) for q in range(4)])
    qt = np.concatenate([np.full(np.arange(0, 88, vp.CAD).size, q) for q in range(4)])
    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    intr = np.abs(ph) < 0.5 * dur_h / 24
    pdc = 1 + 150e-6 * rng.standard_normal(t.size); pdc[intr] -= depth
    if red:   # correlated noise on ~1 h scales (AR(1)): the out-of-transit scatter alone underestimates it
        x = np.zeros(t.size); a = math.exp(-vp.CAD / (1 / 24)); g = rng.standard_normal(t.size) * red * math.sqrt(1 - a * a)
        for i in range(1, t.size):
            x[i] = a * x[i - 1] + g[i]
        pdc += x
    if other:   # a second planet (P2, ep2, dur2_h, depth2)
        P2, ep2, d2, dep2 = other
        pdc[np.abs((t - ep2 + 0.5 * P2) % P2 - 0.5 * P2) < 0.5 * d2 / 24] -= dep2
    sap = pdc + 20e-6 * rng.standard_normal(t.size)
    cx = 500 + 1e-3 * rng.standard_normal(t.size); cy = 300 + 1e-3 * rng.standard_normal(t.size)
    cx[intr] += cen_shift
    return dict(t=t, pdc=pdc, sap=sap, q=np.zeros(t.size, int), qt=qt, cx=cx, cy=cy)


def run(lc, P=5.0, ep=55000.3, dur_h=3.0, others=()):
    vp.load_lc = lambda files: {k: v.copy() for k, v in lc.items()}
    out, _ = vp.vet(dict(kic='1', period_d=P, epoch_mjd=ep, duration_h=dur_h), [], others)
    vp.verdict(out, 3)
    return out


def test_transit_passes():
    o = run(fake_lc(1))
    assert o['n_tr'] > 60, o
    assert abs(o['depth_ppm'] - 400) < 60, o
    assert o['pass'] == 1, o


def test_null_centroid_near_one():
    sig = [run(fake_lc(s))['cen_sig'] for s in range(12)]
    med = float(np.median(sig))
    # hypot of two unit normals: median ~1.18. The old error gave ~sqrt(70) ~ 8 times more.
    assert 0.5 < med < 2.5, sig


def test_real_centroid_shift_detected():
    o = run(fake_lc(3, cen_shift=2e-4))
    assert o['cen_sig'] > 5, o


def test_other_planet_masked():
    # a deeper second planet whose transits sometimes fall in the first one's windows
    lc = fake_lc(4, other=(3.1, 55001.0, 4.0, 1500e-6))
    o = run(lc, others=[(3.1, 55001.0, 4.0 / 24), (5.0, 55000.3, 3.0 / 24)])   # the second entry is the candidate itself
    assert o['n_other'] == 1 and o['n_masked_other'] > 0, o
    assert o['pass'] == 1 and abs(o['depth_ppm'] - 400) < 60, o


def test_null_calibration_tracks_red_noise():
    white = run(fake_lc(5))['null_chi2red']
    red = run(fake_lc(5, red=150e-6))['null_chi2red']
    assert 0.6 < white < 1.6, white
    assert red > white, (white, red)


def test_wings_flag_modulation_not_transit():
    o = run(fake_lc(6))
    assert abs(o['wing_frac']) < 0.3 and 'wide-dip' not in o['warn'], o
    # a 400 ppm sinusoid at the candidate's period, no transit: the dip runs far past the window
    lc = fake_lc(6, depth=0.0)
    lc['pdc'] = lc['pdc'] - 400e-6 * np.cos(2 * np.pi * (lc['t'] - 55000.3) / 5.0)
    o = run(lc)
    assert o['wing_frac'] > 0.3 and o['wing_sig'] > 3 and 'wide-dip' in o['warn'], o


def test_v22_consistency_checks():
    # a real transit: same depth in both halves and all seasons, nothing at phase 0.5
    o = run(fake_lc(6))
    assert o['half_z'] < 4 and abs(o['ph05_frac']) < 0.4, o
    assert not {'antiphase', 'half-period', 'half-mission', 'seasonal'} & set(o['fails'].split()), o
    # a sinusoid at the period brightens at phase 0.5 by as much as it dims at the transit
    lc = fake_lc(6, depth=0.0)
    lc['pdc'] = lc['pdc'] - 400e-6 * np.cos(2 * np.pi * (lc['t'] - 55000.3) / 5.0)
    o = run(lc)
    assert o['ph05_frac'] < -0.4 and 'antiphase' in o['fails'], o



# ---- v2.3 (review of v2.2) ----------------------------------------------------------------------------
def window(lc, tc, dur_h=3.0):
    return np.abs(lc['t'] - tc) < 0.5 * dur_h / 24


def test_v23_one_flare_clipped_from_half_and_season():
    # a real 400 ppm planet; one transit sits on a 3,000 ppm flare. The depth test clips it (one bad transit
    # is tolerated); the half-mission and season checks must use the same clipped set (v2.2 failed
    # half-mission and seasonal on it). odd-even (v2.1, unclipped) still fails on this flare: not changed here.
    lc = fake_lc(7)
    lc['pdc'][window(lc, 55000.3 + 3 * 5.0)] += 6000e-6
    o = run(lc)
    assert o['n_clip'] >= 1, o
    assert o['half_z_all'] > 4 and o['season_p_all'] < 1e-3, o          # what v2.2 saw
    assert o['half_z'] < 4 and o['season_p'] > 1e-3, o
    assert not {'half-mission', 'seasonal'} & set(o['fails'].split()), o


def test_v23_half_split_catches_a_signal_that_stops():
    # the transit is there only in the first two quarters: half-mission fails, with full coverage and with
    # the second quarter missing (the split is at the median time of the transits used)
    for drop_q1 in (False, True):
        lc = fake_lc(8)
        late = lc['t'] > 55000 + 93 * 2 - 2
        ph = (lc['t'] - 55000.3 + 2.5) % 5.0 - 2.5
        lc['pdc'][late & (np.abs(ph) < 1.5 / 24)] += 400e-6      # undo the transit in quarters 2-3
        if drop_q1:
            lc['q'][lc['qt'] == 1] = 1
        o = run(lc)
        assert o['half_z'] > 4 and 'half-mission' in o['fails'], (drop_q1, o)


def test_v23_few_transits_half_split():
    # 3 to 6 transits of a constant 2,000 ppm planet: halves defined (1 vs 2 for three), nothing fails
    for P, ep in ((120.0, 55040.3), (90.0, 55010.3), (70.0, 55010.3)):
        o = run(fake_lc(9, depth=2000e-6, P=P, ep=ep), P=P, ep=ep)
        assert 3 <= o['n_tr'] <= 6 and np.isfinite(o['half_z']), (P, o)
        assert not {'half-mission', 'seasonal', 'antiphase', 'half-period'} & set(o['fails'].split()), (P, o)


def test_v23_event_quarter_from_its_cadences():
    dur = 3.0 / 24; nin = int(round(dur / vp.CAD))
    a = np.arange(0, 10, vp.CAD)                    # quarter 0, a one-day gap, quarter 1
    t = np.concatenate([a, 11 + a]); qt = np.concatenate([np.zeros(a.size, int), np.ones(a.size, int)])
    q0_end = a[-1]
    # centre just after the last cadence of quarter 0, half the window still in it: quarter 0, not 1
    # (v2.2 took the next cadence after the centre, in quarter 1)
    tc = q0_end + 0.3 * vp.CAD
    ph = t - tc; epn = np.zeros(t.size, int); res = np.zeros(t.size)
    tr = vp.event_depths(res, ph, epn, dur, nin, 1e-4, qt)
    assert len(tr) == 1 and tr[0][3] == 0, tr
    assert qt[np.searchsorted(t, tc)] == 1          # what v2.2's assignment gave
    # a window made of two quarters' cadences (no gap between them) has no single quarter
    t2 = np.arange(0, 20, vp.CAD); qt2 = (t2 >= 10).astype(int)
    tr = vp.event_depths(np.zeros(t2.size), t2 - 10.0, np.zeros(t2.size, int), dur, nin, 1e-4, qt2)
    assert len(tr) == 1 and tr[0][3] == -1, tr


def test_v23_antiphase_one_window_not_a_fail():
    # 3 transits (P = 120 d); a 4,000 ppm flare in one phase-0.5 window: v2.2 failed it as antiphase
    # (one brightening out of three windows); v2.3 clips that window like a bad transit
    P, ep = 120.0, 55040.3
    lc = fake_lc(10, depth=2000e-6, P=P, ep=ep)
    lc['pdc'][window(lc, ep + 0.5 * P)] += 4000e-6
    o = run(lc, P=P, ep=ep)
    assert o['ph05_n'] == 3 and o['ph05_nclip'] == 1, o
    assert abs(o['ph05_frac']) < 0.4 and not {'antiphase', 'half-period'} & set(o['fails'].split()), o
    assert o['pass'] == 1, o


def test_v23_antiphase_sparse_but_real_still_fails():
    # 3 transits (P = 120 d) and an equal dip in each of the 3 phase-0.5 windows (true period 60 d): still
    # half-period, because no single window carries it
    P, ep = 120.0, 55040.3
    lc = fake_lc(11, depth=2000e-6, P=P, ep=ep)
    for k in range(-1, 4):
        lc['pdc'][window(lc, ep + (k + 0.5) * P)] -= 2000e-6
    o = run(lc, P=P, ep=ep)
    assert o['ph05_n'] >= 3 and o['ph05_share'] < 0.5 and 'half-period' in o['fails'], o


def test_v23_half_period_found_at_phase_05():
    # an equal dip at exactly phase 0.5 (the true period is P/2): half-period
    lc = fake_lc(12)
    ph2 = (lc['t'] - 55000.3) % 5.0 - 2.5
    lc['pdc'][np.abs(ph2) < 1.5 / 24] -= 400e-6
    o = run(lc)
    assert 0.8 < o['ph05_frac'] < 1.2 and 'half-period' in o['fails'], o


def test_v23_no_phase05_coverage_is_named():
    # every phase-0.5 window flagged: the test cannot run -> warn no-ph05, no antiphase verdict either way
    lc = fake_lc(13)
    ph2 = (lc['t'] - 55000.3) % 5.0 - 2.5
    lc['q'][np.abs(ph2) < 3.0 / 24] = 1
    o = run(lc)
    assert o['ph05_n'] == 0 and 'no-ph05' in o['warn'] and o['pass'] == 1, o


def test_v23_degenerate_noise_is_no_data():
    orig = vp.noise_per_window
    try:
        for bad in (0.0, 5e-324, float('nan'), float('inf')):
            vp.noise_per_window = lambda *a, bad=bad: bad
            o = run(fake_lc(14))
            assert o['fails'] == 'no-data' and o['pass'] == 0, (bad, o)
    finally:
        vp.noise_per_window = orig


def test_v23_grazing_partial_transits_pass():
    # a small V-shaped (grazing) 300 ppm signal; quarter edges cut some transits: the checks keep it
    lc = fake_lc(15, depth=0.0)
    ph = (lc['t'] - 55000.3 + 2.5) % 5.0 - 2.5
    v = np.clip(1 - np.abs(ph) / (1.5 / 24), 0, None)
    lc['pdc'] -= 450e-6 * v
    o = run(lc)
    assert not {'antiphase', 'half-period', 'half-mission', 'seasonal'} & set(o['fails'].split()), o


def test_v23_snr_and_cut_boundaries():
    base = dict(kic='1', period_d=5.0, n_tr=50, depth_ppm=400.0, odd_even_sig=0, sec_sig=0, sec_depth_ppm=0,
                chi2_p_clip=0.5, max_frac=0.05, sap_ratio=1.0, cen_sig=0, cen_offset_pix=0, wing_frac=0,
                wing_sig=0, null_chi2red=1.0, half_z=1.0, season_p=0.5, season_minfrac=0.9,
                ph05_n=50, ph05_snr=0.0, ph05_frac=0.0, ph05_share=0.05, snr_clip=9.0)   # v2.4 needs snr_clip
    for snr, ms, ok in ((7.0, 7.0, 1), (6.999, 7.0, 0), (7.1, 7.1, 1), (7.09, 7.1, 0), (5.5, 5.5, 1)):
        o = dict(base, snr=snr, snr_clip=snr); vp.verdict(o, 3, ms)   # v2.4: snr_clip is required (no clip here)
        assert o['pass'] == ok, (snr, ms, o)
    o = dict(base, snr=9, snr_clip=9, half_z=4.0); vp.verdict(o, 3); assert o['pass'] == 1, o     # strict > 4
    o = dict(base, snr=9, snr_clip=9, half_z=4.01); vp.verdict(o, 3); assert 'half-mission' in o['fails'], o
    o = dict(base, snr=9, snr_clip=9, half_z=4.01); vp.verdict(o, 3, cuts=dict(half_z=5)); assert o['pass'] == 1, o
    o = dict(base, snr=9, ph05_frac=-0.5, ph05_snr=5); vp.verdict(o, 3); assert 'antiphase' in o['fails'], o
    o = dict(base, snr=9, ph05_frac=-0.5, ph05_snr=5, ph05_n=2); vp.verdict(o, 3)
    assert o['pass'] == 1 and 'ph05-sparse' in o['warn'], o
    o = dict(base, snr=9, ph05_frac=-0.5, ph05_snr=5, ph05_share=0.6); vp.verdict(o, 3)
    assert o['pass'] == 1 and 'ph05-sparse' in o['warn'], o
    o = dict(base, snr=9, half_z=float('nan')); vp.verdict(o, 3); assert 'no-half' in o['warn'], o


def test_v23_invalid_thresholds_rejected():
    import subprocess, tempfile, shutil
    here = os.path.dirname(os.path.abspath(__file__)); root = os.path.join(here, '..', '..')
    vpy = os.path.join(root, 'tools', 'analysis', 'vet_periodic.py')
    for bad in ('nan', 'inf', '-inf', '-1', '0', 'garbage'):
        for opt in ('--min-snr', '--half-min-z'):
            r = subprocess.run([sys.executable, vpy, 'none.csv', f'{opt}={bad}'], capture_output=True, text=True)
            assert r.returncode == 2 and ('must be finite' in r.stderr or 'not a number' in r.stderr), (opt, bad, r.stderr)
    # search_star.sh refuses a bad KR_THRESH before any download
    for bad in ('garbage', 'nan', '0', '-1', '7.1x', 'inf'):
        r = subprocess.run(['bash', os.path.join(root, 'scripts', 'search_star.sh'), '1', '/nonexistent'],
                           env=dict(os.environ, KR_THRESH=bad), capture_output=True, text=True, timeout=30)
        assert r.returncode == 2 and 'KR_THRESH' in r.stderr, (bad, r.returncode, r.stderr)
    # kr_search's own parser (CPU build: -DFOLD_CPU), where g++ and FFTW are installed
    if not (shutil.which('g++') and shutil.which('gcc') and os.path.exists('/usr/include/fftw3.h')):
        print('  (kr_search parser not checked: no g++/fftw3.h)'); return
    with tempfile.TemporaryDirectory() as d:
        b = lambda *cmd: subprocess.run(cmd, cwd=root, check=True, capture_output=True)
        b('gcc', '-O1', '-fopenmp', '-c', 'src/kfold.c', '-o', f'{d}/kfold.o')
        b('gcc', '-O1', '-c', 'src/whiten.c', '-o', f'{d}/whiten.o')
        b('g++', '-O1', '-std=c++17', '-fopenmp', '-DFOLD_CPU', '-x', 'c++', 'tools/kr_search.cu', '-x', 'none',
          f'{d}/kfold.o', f'{d}/whiten.o', '-o', f'{d}/kr_search', '-lfftw3', '-lm')
        for bad in ('garbage', 'nan', 'inf', '-1', '0', '7.1x', '', '1e400'):
            r = subprocess.run([f'{d}/kr_search', d, bad], capture_output=True, text=True)
            assert r.returncode == 2 and 'threshold must be' in r.stderr, (bad, r.stderr)
        for good in ('7.1', '6.5', '7'):          # accepted: fails later only for the missing meta.txt
            r = subprocess.run([f'{d}/kr_search', d, good], capture_output=True, text=True)
            assert 'threshold must be' not in r.stderr and 'meta.txt' in r.stderr, (good, r.stderr)


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f(); print('ok', name)
