"""Tests of tools/analysis/two_source_prf.py (v2, MAI-2 gate).

 1. position sensitivity: design-matrix condition number, the flux split moving with a 0.1 px relative position
    error, the ensemble dominance rule (host only if it wins >= 95 % of draws), stratified draw design;
 2. errors: moving-block bootstrap error > iid error for red noise; whole-event bootstrap;
 3. injections with an independently perturbed PRF leak more than an exact-PRF injection (close pair);
 4. PRF normalisation: the full-lattice sum is 1 at several sub-pixel phases, clip happens before normalising,
    renormalised images sum to 1 at every phase, the gate raises on a PRF that is not a pixel-response density.
Everything runs offline on a synthetic Kepler-like PRF (Gaussian convolved with the pixel box) and a synthetic TPF."""
import argparse, math, os, sys
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import erf

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools', 'analysis'))
import two_source_prf as ts

CD = 0.02


def synth_prf(sig=0.75, noise=0.0, seed=0):
    """550 x 550 oversampled PRF density: Gaussian (sigma `sig` px) convolved with the unit pixel box."""
    x = (np.arange(550) - 274.5) * CD
    cdf = lambda u: 0.5 * (1 + erf(u / (sig * math.sqrt(2))))
    g = cdf(x + 0.5) - cdf(x - 0.5)
    arr = np.outer(g, g)
    if noise:
        arr = arr + np.random.default_rng(seed).normal(0, noise * arr.max(), arr.shape)
    return arr


@pytest.fixture(scope='module')
def prf():
    return ts.PRF(synth_prf(), CD, CD)


# ---------------------------------------------------------------- 4. PRF normalisation
def test_lattice_sum_is_one_at_several_phases(prf):
    for fx, fy in [(0, 0), (0.25, 0), (0.5, 0.5), (0.13, 0.37), (0.9, 0.2), (0.62, 0.81)]:
        assert ts.lattice_sum(prf, 100 + fx, 100 + fy, clip=False) == pytest.approx(1.0, abs=2e-3)
    dev, sums = ts.check_prf_norm(prf, nphase=4, tol=0.005)
    assert dev < 0.005 and len(sums) == 16


def test_clip_before_normalise():
    arr = synth_prf(noise=0.02, seed=3)          # negative ripple in the calibration array
    assert arr.min() < 0
    p = ts.PRF(arr, CD, CD)
    assert p.arr.min() >= 0                       # clipped at the nodes ...
    assert p.arr.sum() * CD * CD == pytest.approx(1.0, abs=1e-12)    # ... and THEN normalised to unit integral


def test_rendered_image_sums_to_one_at_every_phase(prf):
    cc, rr = np.meshgrid(np.arange(80, 121.0), np.arange(80, 121.0))
    for fx, fy in [(0, 0), (0.31, 0.77), (0.5, 0.5), (0.95, 0.05)]:
        for scale in [(1, 1), (1.06, 0.95)]:
            img = ts.prf_image(prf, cc.ravel(), rr.ravel(), 100 + fx, 100 + fy, scale)
            assert img.sum() == pytest.approx(1.0, abs=1e-9)
            assert img.min() >= 0


def test_noisy_prf_effective_normalisation_is_phase_independent():
    """A calibration array with negative ripple: after clip-before-normalise + per-phase renormalisation the
    effective total flux of the rendered full-support image is exactly 1 at all phases (the old
    clip-after-evaluate left it phase-dependent)."""
    p = ts.PRF(synth_prf(noise=0.03, seed=5), CD, CD)
    cc, rr = np.meshgrid(np.arange(80, 121.0), np.arange(80, 121.0))
    tot = [ts.prf_image(p, cc.ravel(), rr.ravel(), 100 + f, 100 + 0.4 * f).sum() for f in np.linspace(0, 1, 9)]
    assert np.ptp(tot) < 1e-9
    old = []         # old behaviour: cubic evaluate then clip, no per-phase renormalisation
    for f in np.linspace(0, 1, 9):
        old.append(np.clip(p.ev(rr.ravel() - (100 + 0.4 * f), cc.ravel() - (100 + f)), 0, None).sum())
    assert np.ptp(old) > np.ptp(tot)


def test_norm_gate_raises_for_a_bad_prf():
    x = (np.arange(550) - 274.5) * CD
    g = np.exp(-0.5 * (x / 0.3) ** 2)               # narrow Gaussian WITHOUT the pixel box: not a pixel-response density
    bad = ts.PRF(np.outer(g, g), CD, CD)
    with pytest.raises(ValueError):
        ts.check_prf_norm(bad, tol=0.01)


# ---------------------------------------------------------------- synthetic TPF
N = 11
COL0 = ROW0 = 300


def make_world(tmp_path, seed, sep=(0.35, 0.0), ncad=1200, amp_t=0.0, P=0.657233, harm=2, amp_n=0.0, fluxes=(6000., 2600.), noise=1.0, transit=None, jitter=0.0, nan_cad=0.0, f3=150.0, star_off=None):
    """11x11 stamp with a target at its centre and a neighbour `sep` px away, plus one faint star. The median image
    of an 'ellipsoidal' signal amp_t (e-/s, P/harm cosine) is on the target and amp_n on the neighbour.
    Returns (tpf path, sources)."""
    rng = np.random.default_rng(seed)
    prf = ts.PRF(synth_prf(), CD, CD)
    hd2 = fits.Header()
    for k, v in dict(NAXIS=2, NAXIS1=N, NAXIS2=N, CTYPE1='RA---TAN', CTYPE2='DEC--TAN', CRPIX1=6.0, CRPIX2=6.0,
                     CRVAL1=290.0, CRVAL2=40.0, CD1_1=-PIX / 3600.0, CD1_2=0.0, CD2_1=0.0, CD2_2=PIX / 3600.0).items():
        hd2[k] = v
    w = WCS(hd2)
    xy = np.array([[5.0, 5.0], [5.0 + sep[0], 5.0 + sep[1]], [8.0, 2.5]])      # 0-based stamp pixel positions
    rd = w.all_pix2world(xy, 0)
    G = [14.5, 14.5 - 2.5 * math.log10(fluxes[1] / fluxes[0]), 17.0]
    sources = [dict(source_id=str(1000 + i), ra=float(rd[i, 0]), dec=float(rd[i, 1]), pmra=0.0, pmdec=0.0, G=G[i])
               for i in range(3)]
    jj, ii = np.mgrid[0:N, 0:N]
    cols, rows = (COL0 + ii).ravel().astype(float), (ROW0 + jj).ravel().astype(float)
    so = star_off or [(0.0, 0.0)] * 3          # per-star true offsets from the catalogue position (WCS / PRF errors)
    img = [ts.prf_image(prf, cols, rows, COL0 + xy[k, 0] + 0.03 + so[k][0], ROW0 + xy[k, 1] - 0.02 + so[k][1]) for k in range(3)]
    fl = [fluxes[0], fluxes[1], f3]
    t = 100.0 + np.arange(ncad) * 0.0204
    sig_t = amp_t * np.cos(2 * np.pi * harm * t / P)
    sig_n = amp_n * np.cos(2 * np.pi * harm * t / P)
    base = sum(f * im for f, im in zip(fl, img)) + 30.0
    flux = np.tile(base, (ncad, 1)) + np.outer(sig_t, img[0]) + np.outer(sig_n, img[1])
    if transit:           # dict(P, t0 (BKJD), dur (d), depth_t, depth_n): box dips (e-/s) on target / neighbour
        dtt = (t - transit['t0'] + 0.5 * transit['P']) % transit['P'] - 0.5 * transit['P']
        inn = (np.abs(dtt) < 0.5 * transit['dur']).astype(float)
        flux -= np.outer(inn * transit.get('depth_t', 0.0), img[0]) + np.outer(inn * transit.get('depth_n', 0.0), img[1])
    if jitter:            # pointing roll: the whole stamp moves (K2 6-h roll), POS_CORR follows
        sh = jitter * np.sin(2 * np.pi * t / 0.25)
        for i in range(ncad):
            im2 = [ts.prf_image(prf, cols, rows, COL0 + xy[k, 0] + 0.03 + sh[i], ROW0 + xy[k, 1] - 0.02 + 0.5 * sh[i])
                   for k in range(3)]
            flux[i] = sum(f * im for f, im in zip(fl, im2)) + 30.0 + (flux[i] - base)
        pc1 = sh.copy()
    else:
        pc1 = np.zeros(ncad)
    flux += np.outer(1.0 + 0.5 * np.sin(2 * np.pi * t / 7.0), 0 * base)       # (no extra trend)
    sd = np.sqrt(np.maximum(base, 1.0))
    flux += noise * rng.normal(0, 1, flux.shape) * sd
    qual = np.zeros(ncad, int)
    if nan_cad:           # fully NaN, quality-flagged cadences (as in Kepler Q16/Q17 TPFs)
        bad = rng.random(ncad) < nan_cad
        flux[bad] = np.nan
        qual[bad] = 1
    h0 = fits.PrimaryHDU()
    h0.header['MODULE'], h0.header['OUTPUT'] = 24, 1
    h0.header['RA_OBJ'], h0.header['DEC_OBJ'] = float(rd[0, 0]), float(rd[0, 1])
    cols_ = [fits.Column(name='TIME', format='D', array=t),
             fits.Column(name='FLUX', format='%dE' % (N * N), dim='(%d,%d)' % (N, N), array=flux.reshape(ncad, N, N)),
             fits.Column(name='FLUX_ERR', format='%dE' % (N * N), dim='(%d,%d)' % (N, N),
                         array=np.tile(sd, (ncad, 1)).reshape(ncad, N, N)),
             fits.Column(name='QUALITY', format='J', array=qual),
             fits.Column(name='POS_CORR1', format='D', array=pc1),
             fits.Column(name='POS_CORR2', format='D', array=0.5 * pc1)]
    h1 = fits.BinTableHDU.from_columns(cols_)
    h1.header['1CRV5P'], h1.header['2CRV5P'] = COL0, ROW0
    h2 = fits.ImageHDU(np.ones((N, N), 'i4'), header=hd2)
    fn = str(tmp_path / ('tpf%d.fits' % seed))
    fits.HDUList([h0, h1, h2]).writeto(fn, overwrite=True)
    return fn, sources


PIX = ts.PIX_ARCSEC


def args(**kw):
    a = argparse.Namespace(target='syn', mode='harmonic', harm=2, period=0.657233, k2=False, shift='gradient',
                           include=[], dgfree=4.0, hp=2.0, inject_period=0.0, ens=12, pos_radius=0.2,
                           tpf_pos_radius=0.05, prf_sigma=0.03, nsig=2.5, wcs_corr=0.5, pm_prior_mas=10.0, min_events=4,
                           leak_flip_max=0.05, leak_median_max=0.25, fixed_radii=False, boot=60, block_days=3.0, cl=0.95, zmin=3.0,
                           cand_arcsec=12.0, ninj=8, inj_prf_sigma=0.05, prf_tol=0.01, noinject=False, seed=7,
                           t0_mjd=None, dur_h=None, radius=30.0, gmax=19.5, campaign=None, tpfs=[], out='x')
    a.__dict__.update(kw)
    return a


@pytest.fixture
def synprf(monkeypatch):
    p = ts.PRF(synth_prf(), CD, CD)
    monkeypatch.setattr(ts, 'load_prf', lambda *a, **k: p)
    return p


def test_condition_number_grows_for_close_pairs(tmp_path, synprf):
    cn = {}
    for name, sep in [('close', (0.35, 0.0)), ('far', (3.0, 0.0))]:
        fn, src = make_world(tmp_path, 1, sep=sep, ncad=300)
        a = args()
        tp = ts.setup_tpf(fn, src, a, str(tmp_path))
        cn[name] = ts.extract(tp, a)[2]['cond']
    assert cn['close'] > 20 * cn['far']


def test_relative_position_error_moves_the_flux_split(tmp_path, synprf):
    """Signal 100 % on the target of a 0.35 px pair. Noise-free; fit with the neighbour model 0.1 px off: part of the
    signal moves to the neighbour (the sensitivity the ensemble has to cover)."""
    fn, src = make_world(tmp_path, 2, sep=(0.35, 0.0), amp_t=60.0, noise=0.0)
    a = args()
    tp = ts.setup_tpf(fn, src, a, str(tmp_path))
    split = {}
    for name, dxn in [('nominal', 0.0), ('off0.1', 0.1), ('off-0.1', -0.1)]:
        pos = tp.pos.copy()
        pos[1, 0] += dxn
        t, lc, _ = ts.extract(tp, a, pos if dxn else None)
        m = ts.harm_measure(t, lc, 0.657233, 2.0, 2, [])
        split[name] = {s: float(np.hypot(*m[s]['ab'])) for s in m}
    sid_t, sid_n = src[0]['source_id'], src[1]['source_id']
    nom_frac = split['nominal'][sid_n] / split['nominal'][sid_t]
    worst = max(split['off0.1'][sid_n], split['off-0.1'][sid_n]) / 60.0
    assert nom_frac < 0.01                   # noise-free, correct positions: no leakage
    assert worst > 0.04                      # a 0.1 px relative-position error alone moves >4 % of the signal


def test_draw_design_is_stratified_and_bounded():
    ids = ['t', 'n1', 'n2']
    d = ts.make_draws(64, ids, 't', 0.2, 0.03, 1)
    assert d == ts.make_draws(64, ids, 't', 0.2, 0.03, 1)                        # deterministic
    off = np.array([x['sky']['n1'] for x in d])
    mag = np.hypot(off[:, 0], off[:, 1])
    assert mag.max() <= 0.2 + 1e-12 and mag.min() < 0.05 and np.sum(mag > 0.14) > 10
    ang = np.arctan2(off[:, 1], off[:, 0])
    assert len(np.unique(np.floor((ang + np.pi) / (2 * np.pi) * 8))) == 8         # all octants (+-x, +-y, diagonals)
    assert all(x['sky']['t'] == (0.0, 0.0) for x in d)
    assert np.sum(mag <= 0.1) >= 8                                                # includes the 0.1 px case


def test_verdict_requires_95_percent_dominance():
    rng = np.random.default_rng(0)
    D = 200
    clear = {'t': 5 + rng.normal(0, 0.5, D), 'n': rng.normal(0, 0.5, D)}
    v = ts.verdict_from_draws(clear, ['t', 'n'], 't')
    assert v['verdict'] == 'ON TARGET' and v['frac_win']['t'] >= 0.95
    # same mean separation but a position-driven bimodal flip in 20 % of draws: must not be called
    flip = {'t': clear['t'].copy(), 'n': clear['n'].copy()}
    j = rng.choice(D, 40, replace=False)
    flip['t'][j], flip['n'][j] = flip['n'][j] + 0.0, flip['t'][j] + 0.0
    v2 = ts.verdict_from_draws(flip, ['t', 'n'], 't')
    assert v2['frac_win']['t'] < 0.95 and v2['verdict'] == 'INCONCLUSIVE'
    # neighbour host
    v3 = ts.verdict_from_draws({'t': clear['n'], 'n': clear['t']}, ['t', 'n'], 't')
    assert v3['verdict'] == 'NEIGHBOUR n'
    # dominant but insignificant (below zmin sigma): inconclusive
    weak = {'t': rng.normal(0.4, 1.0, D) + 3, 'n': rng.normal(0, 1.0, D) - 3}
    assert ts.verdict_from_draws(weak, ['t', 'n'], 't', zmin=50.0)['verdict'] == 'INCONCLUSIVE'


def test_verdict_nan_draw_dropped_for_every_source():
    rng = np.random.default_rng(2)
    D = 100
    t = 5 + rng.normal(0, 0.3, D)
    n = rng.normal(0, 0.3, D)
    n[3] = np.nan                      # one failed draw must not hand the win to the other source or vanish a source
    v = ts.verdict_from_draws({'t': t, 'n': n}, ['t', 'n'], 't')
    assert set(v['frac_win']) == {'t', 'n'} and v['n_draws'] == D - 1 and v['verdict'] == 'ON TARGET'
    assert ts.verdict_from_draws({'t': np.full(5, np.nan), 'n': np.zeros(5)}, ['t', 'n'], 't')['verdict'] == 'INCONCLUSIVE'


def test_unconstrained_faint_source_cannot_win_by_noise():
    """Crowded stamp: a source with ~0 flux and +-1000 e-/s noise would 'win' ~half of the draws. The flux cap
    (a dip cannot be deeper than the source's own flux) removes it."""
    rng = np.random.default_rng(3)
    D = 200
    S = {'t': 80 + rng.normal(0, 10, D), 'junk': rng.normal(0, 1000, D), 'n': rng.normal(0, 10, D)}
    no_cap = ts.verdict_from_draws(S, ['t', 'junk', 'n'], 't')
    assert no_cap['frac_win']['junk'] > 0.3 and no_cap['verdict'] == 'INCONCLUSIVE'
    v = ts.verdict_from_draws(S, ['t', 'junk', 'n'], 't', cap={'t': 20000., 'junk': 3.0, 'n': 5000.})
    assert v['frac_win']['junk'] < 0.05
    assert v['frac_win']['t'] > 0.9 and v['frac_no_eligible'] < 0.05


# ---------------------------------------------------------------- 2. errors
def test_block_bootstrap_error_exceeds_iid_for_red_noise():
    rng = np.random.default_rng(4)
    n = 4000
    t = np.arange(n) * 0.0204
    e = rng.normal(0, 1, n)
    red = np.zeros(n)
    for i in range(1, n):                               # AR(1), correlation time ~ 1 d
        red[i] = 0.98 * red[i - 1] + e[i]
    red = red / np.std(red) * 3.0
    L = int(3.0 / 0.0204)
    # a broad-band signal at P = 0.9 d is mostly beyond the red noise's peak, but the residual power is correlated
    f = 100.0 + red + 0.0
    idx = [ts.block_indices(n, L, rng) for _ in range(300)]
    m = ts.harm_measure(t, {'x': f}, 0.9, 0.5, 1, idx)['x']
    boot_sd = np.sqrt(np.var(m['boots'][:, 0]))
    iid_sd = math.sqrt(m['var_iid'][0])
    assert boot_sd > 1.0 * iid_sd * 0.8                 # never grossly below iid
    # strongly correlated residual: high-passed red noise with a long window -> bootstrap must be larger
    f2 = 100.0 + 5 * np.sin(2 * np.pi * t / 1.0) + rng.normal(0, 0.3, n)    # 1 d oscillation leaks into P = 1.003 d
    m2 = ts.harm_measure(t, {'x': f2}, 1.003, 5.0, 1, idx)['x']
    assert math.sqrt(np.var(m2['boots'][:, 0])) > 3 * math.sqrt(m2['var_iid'][0])


def test_whole_event_bootstrap_resamples_events():
    t = np.arange(0, 60, 0.0204)
    P, t0, dur = 3.0, 1.0, 0.1
    rng = np.random.default_rng(1)
    f = 1000 + rng.normal(0, 1, len(t))
    dt = (t - t0 + 0.5 * P) % P - 0.5 * P
    ev = np.round((t - t0 - dt) / P).astype(int)
    f[np.abs(dt) < 0.5 * dur] -= 5.0 + 4.0 * ((ev[np.abs(dt) < 0.5 * dur] % 2) * 2 - 1)   # depths alternate 1 / 9
    plan = ts.event_plan(t, P, t0, dur)
    ds, ws = ts.event_depths(plan, f)
    assert len(ds) >= 15
    assert abs(np.mean(ds) - 5.0) < 1.0 and np.ptp(ds) > 5.0
    assert ws.max() / ws.sum() < 0.25                   # no single event dominates the weighted mean
    b = [ts.wmean(ds, ws, rng.integers(0, len(ds), len(ds))) for _ in range(500)]
    # event-to-event scatter (not the per-event white noise) sets the error
    assert np.std(b) == pytest.approx(np.std(ds) / math.sqrt(len(ds)), rel=0.35)


# ---------------------------------------------------------------- end to end on a synthetic close pair
def test_end_to_end_target_host_and_injection_leakage(tmp_path, synprf):
    fns, src = [], None
    for s in (11, 12):
        fn, src = make_world(tmp_path, s, sep=(1.0, 0.0), amp_t=16.0)
        fns.append(fn)
    out = ts.analyze(args(), src, fns, str(tmp_path))
    tid, nid = src[0]['source_id'], src[1]['source_id']
    assert out['ensemble']['verdict'] == 'ON TARGET'
    assert out['ensemble']['frac_win'][tid] >= 0.95
    assert out['combined'][tid]['amp_e'] == pytest.approx(16.0, rel=0.25)
    assert out['combined'][tid]['err_e'] > 0 and out['combined'][tid]['err_e_iid'] > 0
    assert out['prf_lattice_max_dev'] < 0.01
    assert len(out['condition_number']['nominal_per_tpf']) == 2
    lk = out['leakage'][tid][nid]['all']
    assert lk['n'] >= 6 and set(lk) >= {'p05', 'p50', 'p95', 'abs_p95'}
    assert out['leakage'][tid][tid]['all']['p50'] == pytest.approx(0.88, abs=0.2)


def test_end_to_end_inconclusive_for_unresolvable_pair(tmp_path, synprf):
    """Signal on the target of a 0.25 px pair: with 0.2 px relative-position uncertainty the data cannot decide;
    the gate must not call a host (this is the case the review warned about)."""
    fns, src = [], None
    for s in (21, 22):
        fn, src = make_world(tmp_path, s, sep=(0.25, 0.0), amp_t=6.0, fluxes=(6000., 4000.))
        fns.append(fn)
    out = ts.analyze(args(noinject=True), src, fns, str(tmp_path))
    e = out['ensemble']
    assert e['verdict'] == 'INCONCLUSIVE'
    assert e['frac_win'][src[0]['source_id']] < 0.95 or e['z'] < 3.0
    assert e['noise_only']['frac_win'][src[0]['source_id']] > e['frac_win'][src[0]['source_id']] - 1e-9


def test_perturbed_prf_injection_leaks_more_than_exact(tmp_path, synprf):
    fn, src = make_world(tmp_path, 31, sep=(0.35, 0.0), amp_t=0.0)
    a = args()
    tp = ts.setup_tpf(fn, src, a, str(tmp_path))
    t, lc, _ = ts.extract(tp, a)
    Pi = 1.2345 * 0.657233
    sig = lambda tt: 20.0 * np.cos(2 * np.pi * tt / Pi)
    base = ts.harm_measure(t, lc, Pi, 2.0, 1, [])
    tid, nid = src[0]['source_id'], src[1]['source_id']
    leaks = {}
    for name, off, sc in [('exact', (0.0, 0.0), (1.0, 1.0)), ('perturbed', (0.12, 0.0), (1.05, 0.95))]:
        pix = ts.inject_pix(tp, a, tid, sig, off, sc)
        _, lci, _ = ts.extract(tp, a, pix=pix)
        m = ts.harm_measure(t, lci, Pi, 2.0, 1, [])
        leaks[name] = abs(m[nid]['ab'][0] - base[nid]['ab'][0]) / 20.0
    assert leaks['perturbed'] > leaks['exact'] + 0.05


def test_k2_transit_path_whole_event_bootstrap_and_gate(tmp_path, synprf):
    """K2 mode (per-cadence pointing shifts, transit events, whole-event bootstrap, off-phase error): a dip on the
    target of a well-separated pair (2 px) is attributed to the target in every draw."""
    P, t0, dur = 1.5, 101.2, 0.12
    tr = dict(P=P, t0=t0, dur=dur, depth_t=150.0)
    fn, src = make_world(tmp_path, 41, sep=(2.0, 0.0), ncad=700, transit=tr, jitter=0.05, fluxes=(6000., 3000.))
    a = args(mode='transit', k2=True, shift='percadence', period=P, t0_mjd=t0 + 54832.5, dur_h=dur * 24, ens=8,
             boot=100, ninj=8)
    out = ts.analyze(a, src, [fn], str(tmp_path))
    tid, nid = src[0]['source_id'], src[1]['source_id']
    c = out['combined']
    assert c[tid]['depth_e'] == pytest.approx(150.0, rel=0.25)
    assert abs(c[nid]['depth_e']) < 0.2 * c[tid]['depth_e']
    assert c[tid]['n_events'] >= 6 and c[tid]['err_e'] > 0
    assert out['ensemble']['verdict'] == 'ON TARGET', out['ensemble']
    assert out['leakage'][tid][nid]['all']['abs_p95'] < 0.3


def test_event_weights_not_dominated_by_one_noisy_variance_estimate():
    """With ~10 out-of-transit cadences per event, per-event variances scatter by factors of 10 and the old per-event
    weights gave one event >70 % of the weight on white noise. The pooled-noise weights must not."""
    rng = np.random.default_rng(8)
    t = np.arange(0, 80, 0.0204)
    P, t0, dur = 2.3, 1.0, 0.0625
    shares = []
    for trial in range(10):
        f = 1000 + rng.normal(0, 20, len(t))
        plan = ts.event_plan(t, P, t0, dur)
        ds, ws = ts.event_depths(plan, f)
        shares.append(ws.max() / ws.sum())
    assert max(shares) < 0.2


def test_fully_nan_cadences_do_not_drop_every_pixel(tmp_path, synprf):
    fn, src = make_world(tmp_path, 51, sep=(1.0, 0.0), ncad=600, nan_cad=0.19)
    a = args()
    tp = ts.setup_tpf(fn, src, a, str(tmp_path))
    assert tp.npx == N * N and 0.7 * 600 < len(tp.t) < 0.9 * 600
    t, lc, info = ts.extract(tp, a)
    assert np.all(np.isfinite(lc[src[0]['source_id']]))


# ---------------------------------------------------------------- v3 (MAI-2 round 2): derived radii, veto, event guard
def _leak(flip, med, nv=20, nt=24):
    return {'h': {'n': dict(n_trials=nt, n_valid=nv, flip_frac=flip, median_norm=med)}}


def test_leakage_veto_thresholds():
    assert ts.leakage_veto(_leak(0.0, 0.02), 'h', {'h', 'n'}) == (False, [])
    v, why = ts.leakage_veto(_leak(0.10, 0.02), 'h', {'h', 'n'})                  # 10 % of injections go to the neighbour
    assert v and 'attributed' in why[0]
    v, why = ts.leakage_veto(_leak(0.0, 0.40), 'h', {'h', 'n'})                   # median leakage 40 %
    assert v and 'median leakage' in why[0]
    assert ts.leakage_veto(_leak(0.05, 0.25), 'h', {'h', 'n'})[0] is False        # exactly at the thresholds passes
    v, why = ts.leakage_veto(_leak(0.0, 0.0, nv=3), 'h', {'h', 'n'})              # injection not recovered: cannot vouch
    assert v and 'recovered in only' in why[0]
    assert ts.leakage_veto({}, 'h', {'h', 'n'})[0] is True


def _ens(v='ON TARGET', best='h'):
    return dict(verdict=v, best=best)


def test_apply_vetoes_downgrades_on_leakage_events_and_noinject():
    a = args()
    comb = {'h': dict(n_events=10, err_offphase=1.0), 'n': dict(n_events=10, err_offphase=1.0)}
    e = ts.apply_vetoes(_ens(), comb, _leak(0.0, 0.02), 'transit', a, True)
    assert e['verdict'] == 'ON TARGET' and e['vetoes'] == [] and e['injection_vetted'] is True
    e = ts.apply_vetoes(_ens(), comb, _leak(0.2, 0.02), 'transit', a, True)       # leakage veto
    assert e['verdict'] == 'INCONCLUSIVE' and e['verdict_ensemble'] == 'ON TARGET' and e['vetoes']
    few = {'h': dict(n_events=3, err_offphase=None), 'n': dict(n_events=3, err_offphase=None)}
    e = ts.apply_vetoes(_ens(), few, _leak(0.0, 0.0), 'transit', a, True)         # < 4 events
    assert e['verdict'] == 'INCONCLUSIVE' and 'few events' in e['vetoes'][0]
    e = ts.apply_vetoes(_ens(), few, _leak(0.0, 0.0), 'harmonic', a, True)        # harmonic mode has no event guard
    assert e['verdict'] == 'ON TARGET' and e['vetoes'] == []
    e = ts.apply_vetoes(_ens(), comb, {}, 'transit', a, False)                    # not injected: flagged, not vetoed
    assert e['verdict'] == 'ON TARGET' and e['injection_vetted'] is False and any('NOT injection' in c for c in e['caveats'])
    e = ts.apply_vetoes(_ens('INCONCLUSIVE'), comb, {}, 'transit', a, True)
    assert e['verdict'] == 'INCONCLUSIVE' and e['vetoes'] == []


def test_gaia_sigma_px_propagates_proper_motion_and_prior():
    s = dict(ra_err=0.1, dec_err=0.1, pmra_err=0.1, pmdec_err=0.1, pm_known=True)
    at_epoch = ts.gaia_sigma_px(s, 0.0)
    assert at_epoch == pytest.approx(0.1 / 1000 / PIX, rel=1e-9)
    assert ts.gaia_sigma_px(s, 7.0) == pytest.approx(math.sqrt(0.1 ** 2 + 0.7 ** 2) / 1000 / PIX, rel=1e-9)
    noprior = dict(ra_err=0.5, dec_err=0.5, pm_known=False)                      # 2-parameter solution
    assert ts.gaia_sigma_px(noprior, 7.0, pm_prior_mas=10.0) == pytest.approx(math.sqrt(0.25 + 70.0 ** 2) / 1000 / PIX, rel=1e-6)
    assert ts.gaia_sigma_px(dict(), 7.0) == 0.0                                  # no error columns -> floors apply


def test_make_draws_accepts_per_source_radii():
    d = ts.make_draws(64, ['t', 'n1', 'n2'], 't', {'t': 0.0, 'n1': 0.2, 'n2': 0.5}, 0.03, 1)
    m1 = np.hypot(*np.array([x['sky']['n1'] for x in d]).T)
    m2 = np.hypot(*np.array([x['sky']['n2'] for x in d]).T)
    assert m1.max() <= 0.2 + 1e-12 and 0.3 < m2.max() <= 0.5 + 1e-12


def test_derive_radii_floor_and_gaia_and_wcs(tmp_path, synprf, monkeypatch):
    fn, src = make_world(tmp_path, 61, sep=(1.0, 0.0), ncad=200)
    a = args()
    tp = ts.setup_tpf(fn, src, a, str(tmp_path))
    ids = [s['source_id'] for s in src]
    monkeypatch.setattr(ts, 'measure_wcs_resid', lambda tp: None)
    r = ts.derive_radii(a, src, ids, ids[0], [(0, tp)])                           # no Gaia errors, no WCS measurement
    assert r['sky'][ids[0]] == 0.0 and r['sky'][ids[1]] == 0.2 and r['tpf'][0] == 0.05          # the floors
    big = [dict(s) for s in src]
    big[1].update(ra_err=40.0, dec_err=40.0, pmra_err=0.0, pmdec_err=0.0, pm_known=True)         # 40 mas = 0.01 px
    big[0].update(ra_err=0.0, dec_err=0.0, pm_known=True)
    big[1].update(ra_err=4000.0, dec_err=4000.0)                                                 # 1 px (bad solution)
    r = ts.derive_radii(a, big, ids, ids[0], [(0, tp)])
    assert r['sky'][ids[1]] == pytest.approx(2.5 * 4.0 / PIX, rel=1e-6) and r['sky'][ids[1]] > 0.2
    monkeypatch.setattr(ts, 'measure_wcs_resid', lambda tp: dict(sigma_px=0.12, n=5, offsets=[]))
    r = ts.derive_radii(a, src, ids, ids[0], [(0, tp)])
    assert r['tpf'][0] == pytest.approx(0.30) and r['info']['wcs_resid_px_median'] == 0.12
    r = ts.derive_radii(args(fixed_radii=True), src, ids, ids[0], [(0, tp)])
    assert r['tpf'][0] == 0.05 and r['sky'][ids[1]] == 0.2


def test_measure_wcs_resid_recovers_star_position_scatter(tmp_path, synprf):
    """Three isolated bright stars whose true positions are off their catalogue positions by (0.12, 0), (-0.06, 0.05)
    and (0, -0.09) px: the measured residual is their scatter about the mean (~0.1 px); with only two isolated bright
    stars it declines to give a number."""
    off = [(0.12, 0.0), (-0.06, 0.05), (0.0, -0.09)]
    fn, src = make_world(tmp_path, 62, sep=(4.0, 0.0), ncad=400, fluxes=(6000., 5000.), f3=5000.0, star_off=off, noise=0.3)
    a = args()
    tp = ts.setup_tpf(fn, src, a, str(tmp_path))
    w = ts.measure_wcs_resid(tp)
    assert w is not None and w['n'] == 3
    o = np.array(off)
    expect = math.sqrt(0.5 * np.sum(np.var(o, axis=0, ddof=1)))
    assert w['sigma_px'] == pytest.approx(expect, abs=0.04)
    fn2, src2 = make_world(tmp_path, 63, sep=(4.0, 0.0), ncad=400)             # third star faint: only 2 stars
    tp2 = ts.setup_tpf(fn2, src2, a, str(tmp_path))
    assert ts.measure_wcs_resid(tp2) is None


def test_correlated_tpf_offsets(tmp_path, synprf):
    fn, src = make_world(tmp_path, 64, sep=(1.0, 0.0), ncad=200)
    a = args()
    tp = ts.setup_tpf(fn, src, a, str(tmp_path))
    ids = [s['source_id'] for s in src]
    draw = ts.make_draws(1, ids, ids[0], {i: 0.0 for i in ids}, 0.0, 3)[0]      # no sky offsets: only the detector part
    rel = lambda pos: pos[1] - pos[0]
    nominal = rel(tp.positions())
    full = ts.draw_positions(tp, draw, ids, 0.2, 0, rho=1.0)
    assert np.allclose(rel(full), nominal)                                     # common error: relative geometry unchanged
    assert np.hypot(*(full[0] - tp.positions()[0])) > 0                        # ... but the TARGET moved too
    indep = ts.draw_positions(tp, draw, ids, 0.2, 0, rho=0.0)
    assert np.hypot(*(rel(indep) - nominal)) > 1e-3
    half = ts.draw_positions(tp, draw, ids, 0.2, 0, rho=0.5)
    assert np.hypot(*(rel(half) - nominal)) < np.hypot(*(rel(indep) - nominal)) * 1.5 + 1e-9


def test_end_to_end_injections_run_before_verdict_and_can_veto(tmp_path, synprf):
    fns, src = [], None
    for s in (11, 12):
        fn, src = make_world(tmp_path, s, sep=(1.0, 0.0), amp_t=16.0)
        fns.append(fn)
    out = ts.analyze(args(), src, fns, str(tmp_path))
    e = out['ensemble']
    assert e['verdict_ensemble'] == 'ON TARGET' and e['verdict'] == 'ON TARGET' and e['injection_vetted'] and e['vetoes'] == []
    lk = out['leakage'][src[0]['source_id']][src[1]['source_id']]
    assert lk['n_valid'] >= 6 and lk['flip_frac'] == 0.0 and lk['median_norm'] < 0.25
    assert out['ensemble']['radii']['sky_radius_px'][src[1]['source_id']] >= 0.2
    # an (absurdly) strict leakage limit turns the same data INCONCLUSIVE: the veto is wired into the verdict
    out2 = ts.analyze(args(leak_median_max=-1.0), src, fns, str(tmp_path))
    e2 = out2['ensemble']
    assert e2['verdict_ensemble'] == 'ON TARGET' and e2['verdict'] == 'INCONCLUSIVE' and 'median leakage' in e2['vetoes'][0]


def test_few_events_downgrade_to_inconclusive(tmp_path, synprf):
    P, t0, dur = 5.0, 101.2, 0.12            # 14 d of data: 3 events
    tr = dict(P=P, t0=t0, dur=dur, depth_t=400.0)
    fn, src = make_world(tmp_path, 81, sep=(2.0, 0.0), ncad=700, transit=tr, jitter=0.05, fluxes=(6000., 3000.))
    a = args(mode='transit', k2=True, shift='percadence', period=P, t0_mjd=t0 + 54832.5, dur_h=dur * 24, ens=8, boot=100, ninj=8)
    out = ts.analyze(a, src, [fn], str(tmp_path))
    e = out['ensemble']
    assert out['combined'][src[0]['source_id']]['n_events'] < 4
    assert e['verdict'] == 'INCONCLUSIVE'
    if e['verdict_ensemble'] != 'INCONCLUSIVE':
        assert 'few events' in e['vetoes'][0]
