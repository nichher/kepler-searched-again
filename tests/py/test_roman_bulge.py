"""Roman bulge pipeline tests (synthetic data only; no network). Run: python3 -m pytest -q tests/py/test_roman_bulge.py
Covers the MAI-2 job 19 fixes (range reader, host match, chromatic p-values, injection SNR) and the pipeline
pieces (PSF photometry, empirical noise, kfold search with numpy fallback, flipped symmetry, vetting)."""
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'tools', 'roman', 'bulge'))
sys.path.insert(0, os.path.join(ROOT, 'tools', 'roman', 'ts'))

import chrom  # noqa: E402
import httprange  # noqa: E402
import lc as LC  # noqa: E402
import match  # noqa: E402
import search as S  # noqa: E402
import vet as V  # noqa: E402


# ---------------------------------------------------------------- MAI-2 #3: checked range reads
def test_range_reader_accepts_good_206():
    body = b'x' * 100
    assert httprange.check_response(206, {'Content-Range': 'bytes 100-199/1000'}, body, 100, 199) == (100, 199, 1000)


@pytest.mark.parametrize('hdr,body,why', [
    ({'Content-Range': 'bytes 0-99/1000'}, b'x' * 100, 'mismatch'),        # server ignored the offset
    ({'Content-Range': 'bytes 100-199/1000'}, b'x' * 60, 'short'),          # truncated transfer
    ({}, b'x' * 100, 'Content-Range'),                                       # no header
    ({'Content-Range': 'bytes 100-199/*'}, b'x' * 100, 'total'),             # unknown size
])
def test_range_reader_rejects_bad_206(hdr, body, why):
    with pytest.raises(httprange.RangeError, match=why):
        httprange.check_response(206, hdr, body, 100, 199)


def test_range_reader_status_and_size_change():
    with pytest.raises(httprange.RangeError, match='status'):
        httprange.check_response(403, {}, b'', 0, 9)
    with pytest.raises(httprange.RangeError, match='size changed'):
        httprange.check_response(206, {'Content-Range': 'bytes 0-9/500'}, b'x' * 10, 0, 9, size=400)
    # whole object returned with 200 is fine only when it covers the request
    assert httprange.check_response(200, {'Content-Length': '50'}, b'x' * 50, 0, 9) == (0, 49, 50)
    with pytest.raises(httprange.RangeError, match='beyond'):
        httprange.check_response(200, {}, b'x' * 50, 40, 99)


def test_range_reader_suffix():
    assert httprange.check_response(206, {'Content-Range': 'bytes 900-999/1000'}, b'x' * 100, None, None, suffix=100) == (900, 999, 1000)
    with pytest.raises(httprange.RangeError):
        httprange.check_response(206, {'Content-Range': 'bytes 800-899/1000'}, b'x' * 100, None, None, suffix=100)


# ---------------------------------------------------------------- MAI-2 #2: host match
def test_host_match_prefers_nearest_not_brightest():
    ra0, dec0 = 270.0, -29.0
    c = np.cos(np.radians(dec0))
    ra = np.array([ra0 + 0.05 / 3600 / c, ra0 + 0.7 / 3600 / c])
    dec = np.array([dec0, dec0])
    mag = np.array([18.0, 15.0])  # the neighbour at 0.7" is 3 mag brighter
    m = match.match_host(ra0, dec0, ra, dec, mag)
    assert m['index'] == 0 and not m['ambiguous']
    # with an expected magnitude, a nearer source of the wrong brightness is skipped
    m = match.match_host(ra0, dec0, ra, dec, mag, exp_mag=15.2)
    assert m['index'] == 1
    # two comparable sources at nearly the same separation -> ambiguous
    ra2 = np.array([ra0 + 0.30 / 3600 / c, ra0 - 0.35 / 3600 / c])
    m = match.match_host(ra0, dec0, ra2, dec, np.array([17.0, 17.3]))
    assert m['ambiguous']
    assert match.match_host(ra0, dec0, ra2 + 1, dec, None)['index'] is None


# ---------------------------------------------------------------- MAI-2 #1: chromatic p-values
def _correlated_series(rng, n_vis=40, per=12, rho=0.8, sig=1e-3, visit_sd=1.5e-3):
    """Visits of `per` frames with AR(1) noise and per-visit offsets (no astrophysical signal)."""
    out = []
    for _ in range(n_vis):
        e = np.zeros(per)
        e[0] = rng.normal(0, sig)
        for k in range(1, per):
            e[k] = rho * e[k - 1] + np.sqrt(1 - rho ** 2) * rng.normal(0, sig)
        out.append(e + rng.normal(0, visit_sd))
    return np.array(out)  # (n_vis, per)


def _depths(y, rng, n_in=4):
    """Depth at a random in-visit window: mean of n_in consecutive frames vs the rest of all visits."""
    v = rng.integers(len(y))
    k = rng.integers(0, y.shape[1] - n_in)
    intr = y[v, k:k + n_in]
    oot = np.delete(y, v, 0).ravel()
    white = 1.4826 * np.median(np.abs(oot - np.median(oot))) * np.sqrt(1 / n_in + 1 / len(oot))
    blocks = np.delete(y, v, 0)
    err, _ = chrom.depth_err(blocks.ravel(), n_in, groups=np.repeat(np.arange(len(blocks)), y.shape[1]))
    return np.median(oot) - intr.mean(), white, err


def test_chromatic_pvalues_calibrated_on_correlated_null():
    rng = np.random.default_rng(3)
    nf = 4
    p_white, p_emp = [], []
    for trial in range(120):
        Y = [_correlated_series(rng) for _ in range(nf)]
        d0 = [_depths(y, rng) for y in Y]
        dep = np.array([x[0] for x in d0])
        ew = np.array([x[1] for x in d0])
        ee = np.array([x[2] for x in d0])
        ctrl = np.array([[_depths(y, rng)[0] for y in Y] for _ in range(40)])
        p_white.append(chrom.chrom_test(dep, ew)['p_analytic'])
        r = chrom.chrom_test(dep, ee, ctrl)
        p_emp.append(r['p_empirical'])
    p_white, p_emp = np.array(p_white), np.array(p_emp)
    # the old white-error test rejects a no-signal null far too often; the calibrated one near its nominal rate
    assert np.mean(p_white < 0.01) > 0.25
    assert np.mean(p_emp < 0.05) < 0.12


# ---------------------------------------------------------------- noise model
def test_beta_white_and_red():
    rng = np.random.default_rng(0)
    w = rng.normal(0, 1e-3, 5000)
    assert LC.beta(w, 10) < 1.2
    r = np.zeros(5000)
    for k in range(1, 5000):
        r[k] = 0.9 * r[k - 1] + rng.normal(0, 1e-3)
    assert LC.beta(r, 10) > 2.0
    f = LC.beta_func(r, np.arange(5000) * 0.01, 0.01)
    assert abs(f(10) - LC.beta(r, 10)) / LC.beta(r, 10) < 0.2


# ---------------------------------------------------------------- search
def _season(rng, P=3.7, t_c=10.3, D_h=3.0, dep=4e-3, sig=4e-3, cad_min=15.0, span=70.0, red=0.0):
    t = np.arange(0, span, cad_min / 1440)
    t = t[rng.random(len(t)) > 0.05]  # 5% missing cadences
    f = 1 + rng.normal(0, sig, len(t))
    if red:
        e = np.zeros(len(t))
        for k in range(1, len(t)):
            e[k] = 0.95 * e[k - 1] + rng.normal(0, red)
        f += e
    ph = ((t - t_c) / P + 0.5) % 1 - 0.5
    f[np.abs(ph * P) < D_h / 48] -= dep
    return t, f, np.full(len(t), sig)


def test_fold_backends_agree():
    if S._lib() is None:
        pytest.skip('libkfold.so not built (make roman-kfold-lib)')
    rng = np.random.default_rng(1)
    corr = rng.normal(0, 1, 3000).astype(np.float32)
    norm2 = rng.uniform(0.5, 2, 3000).astype(np.float32)
    norm2[100:200] = 0
    corr[100:200] = 0
    P = np.linspace(40.3, 400.7, 57)
    a = S.fold(corr, norm2, P, 1.5, 2)
    b = S.fold_numpy(corr.astype(float), norm2.astype(float), P, 1.5, 2)
    assert np.allclose(a[:, 0], b[:, 0], rtol=1e-4, atol=1e-4)
    assert np.allclose(a[:, 2], b[:, 2], rtol=1e-4, atol=1e-4)


def test_search_recovers_periodic_transit_and_flip_is_symmetric():
    rng = np.random.default_rng(2)
    P, t_c, D = 3.7, 10.3, 3.0
    t, f, s = _season(rng, P, t_c, D)
    one = lambda L: 1.0  # noqa: E731
    r = S.search_star(t, f, s, one, [2.0, 3.0, 4.0], 15.0, pmin=1.0, pmax=20.0)
    assert abs(r['P'] / P - 1) < 2e-3 or abs(r['P'] / (2 * P) - 1) < 2e-3
    exp, ntr = S.mes_at(t, 1 - 4e-3 * (np.abs(((t - t_c) / P + 0.5) % 1 - 0.5) * P < D / 48), s, one, P, t_c, D, 15.0)
    assert ntr >= 15
    assert r['mes'] > 0.75 * exp and r['mes'] < 1.25 * exp + 3
    assert r['mes_f'] < 0.6 * r['mes']
    rf = S.search_star(t, 2 - f, s, one, [2.0, 3.0, 4.0], 15.0, pmin=1.0, pmax=20.0)
    assert abs(rf['mes_f'] - r['mes']) < 1e-3 and abs(rf['mes'] - r['mes_f']) < 1e-3


def test_expected_snr_is_the_search_statistic():
    """MAI-2 #5: expected SNR = the search's own statistic on the noise-free model, including gaps and beta."""
    t = np.arange(0, 30, 15 / 1440)
    t = np.delete(t, np.s_[500:900])  # a gap that removes one transit
    sig = np.full(len(t), 2e-3)
    P, t_c, D, dep = 4.1, 2.0, 2.5, 1e-3
    model = 1 - dep * (np.abs(((t - t_c) / P + 0.5) % 1 - 0.5) * P < D / 48)
    beta = lambda L: 1.7  # noqa: E731
    exp, ntr = S.mes_at(t, model, sig, beta, P, t_c, D, 15.0)
    # naive white-noise expectation ignores the gap and beta: it is larger
    npts = (np.abs(((t - t_c) / P + 0.5) % 1 - 0.5) * P < D / 48).sum()
    naive = dep / 2e-3 * np.sqrt(int(30 / P + 1) * npts / max(ntr, 1))
    assert exp < naive
    assert abs(exp - dep / 2e-3 * np.sqrt(npts) / 1.7) / exp < 0.12


def test_single_event_scan():
    rng = np.random.default_rng(5)
    t = np.arange(0, 0.25, 1.3676 / 1440)
    f = 1 + rng.normal(0, 3e-3, len(t))
    f[(t > 0.10) & (t < 0.10 + 1 / 24)] -= 6e-3
    S.MIN_COVER = 0.5
    r = S.search_star(t, f, np.full(len(t), 3e-3), lambda L: 1.0, [0.5, 1.0, 2.0], 1.3676, pmin=0.5, pmax=None)
    assert r['ses'] > 8 and abs(r['ses_t0'] - (0.10 + 1 / 48)) < 0.02 and r['ses_D'] == 1.0
    assert 'mes' in r and r['mes'] == 0.0


# ---------------------------------------------------------------- vetting symmetry
def test_vet_cuts_identical_for_flipped():
    rng = np.random.default_rng(7)
    t = np.arange(0, 1.0, 0.01)
    ns = 200
    F = 1 + rng.normal(0, 1e-3, (ns, len(t)))
    Sg = np.full_like(F, 1e-3)
    F[0, 40:46] -= 4e-3
    xy = np.c_[np.arange(ns) * 20.0, np.arange(ns) * 20.0]
    Fm = np.ones(ns) * 1000
    b = np.ones(ns)
    fr = {0.06: V.common_fraction(t, F, Sg, b, 0.06)}
    ev = dict(snr=9.0, t0=t[43], D=0.06, dep=4e-3)
    real = V.single_cuts(0, ev, t, F, Sg, b, Fm, xy, fr, 7)
    Ff = 2 - F  # same star with the dip flipped up, searched as a flipped event
    fr_f = {0.06: V.common_fraction(t, Ff, Sg, b, 0.06, flip=True)}
    flip = V.single_cuts(0, ev, t, Ff, Sg, b, Fm, xy, fr_f, 7, flip=True)
    assert real == flip == []
    # a brighter neighbour with the same dip takes the event
    F2 = F.copy()
    xy[1] = xy[0] + [1.5, 0]
    Fm2 = Fm.copy(); Fm2[1] = 5000
    F2[1, 40:46] -= 4e-3
    assert 'neighbour' in V.single_cuts(0, ev, t, F2, Sg, b, Fm2, xy, fr, 7)
    # a dip shared by many stars at once is a systematic
    F3 = F.copy()
    F3[:40, 40:46] -= 4e-3
    assert 'common' in V.single_cuts(0, ev, t, F3, Sg, b, Fm, xy, {0.06: V.common_fraction(t, F3, Sg, b, 0.06)}, 7)


# ---------------------------------------------------------------- photometry on synthetic dithered frames
def _synthetic_series(rng, n=20, size=72, nstar=70, fwhm=1.3):
    sd = fwhm / 2.355
    xs = rng.uniform(6, size - 6, nstar)
    ys = rng.uniform(6, size - 6, nstar)
    fl = 10 ** rng.uniform(2.5, 4.5, nstar)
    offs = rng.uniform(-2, 2, (n, 2))
    offs[0] = 0
    yy, xx = np.mgrid[0:size, 0:size]
    data, err = [], []
    tr = np.zeros((nstar, n))
    tr[0, 8:13] = 0.03  # 3% dip on star 0 in frames 8-12
    for k in range(n):
        img = np.full((size, size), 20.0)
        for i in range(nstar):
            # pixel-integrated Gaussian (undersampled PSF)
            from scipy.special import erf
            x, y = xs[i] + offs[k, 0], ys[i] + offs[k, 1]
            gx = 0.5 * (erf((xx + 0.5 - x) / (np.sqrt(2) * sd)) - erf((xx - 0.5 - x) / (np.sqrt(2) * sd)))
            gy = 0.5 * (erf((yy + 0.5 - y) / (np.sqrt(2) * sd)) - erf((yy - 0.5 - y) / (np.sqrt(2) * sd)))
            img += fl[i] * (1 - tr[i, k]) * gx * gy
        e = np.sqrt(img / 50.0)
        data.append(img + rng.normal(0, 1, img.shape) * e)
        err.append(e)
    cat = [(k, xs + offs[k, 0], ys + offs[k, 1], fl) for k in range(n)]
    z = dict(data=np.array(data, np.float32), err=np.array(err, np.float32), dq=np.zeros((n, size, size), np.uint32),
             t_bjd=2461000 + np.arange(n) * 0.01,
             cat_frame=np.concatenate([np.full(nstar, k) for k, *_ in cat]),
             cat_x_psf=np.concatenate([c[1] for c in cat]).astype(np.float32),
             cat_y_psf=np.concatenate([c[2] for c in cat]).astype(np.float32),
             cat_psf_flux=np.concatenate([c[3] for c in cat]).astype(np.float32))
    return z, xs, ys, fl


def test_psfphot_recovers_fluxes_and_dip():
    import psfphot
    rng = np.random.default_rng(11)
    z, xs, ys, fl = _synthetic_series(rng)
    r = psfphot.run(z, star_xy=(xs, ys), n_psf=40, bg_step=24)
    f = r['f']
    good = np.isfinite(f).all(1)
    bright = good & (fl > 3000)
    bright[0] = False
    rms = 1.4826 * np.median(np.abs(f[bright] - 1), 1)
    assert np.median(rms) < 0.01
    dip = 1 - f[0, 8:13].mean() / np.r_[f[0, :8], f[0, 13:]].mean()
    assert abs(dip - 0.03) < max(0.01, 4 * rms.max() / np.sqrt(5))
    assert np.allclose(r['offsets'][1:], np.nan_to_num(r['offsets'][1:]), equal_nan=False)


# ---------------------------------------------------------------- ASDF row-band cutouts (lz4 chunk hopping)
def test_asdf_cutout_matches_full_read(tmp_path, monkeypatch):
    asdf = pytest.importorskip('asdf')
    pytest.importorskip('lz4')
    import asdf_cut
    rng = np.random.default_rng(4)
    d = rng.normal(100, 5, (2000, 1200)).astype(np.float32)  # > 4 MiB, so several lz4 chunks
    e = rng.uniform(1, 2, (2000, 1200)).astype(np.float32)
    q = rng.integers(0, 4, (2000, 1200)).astype(np.uint32)
    af = asdf.AsdfFile({'roman': {'data': d, 'err': e, 'dq': q}})
    for a in (d, e, q):
        af.set_array_compression(a, 'lz4')
    p = tmp_path / 'x_cal.asdf'
    af.write_to(p)
    raw = p.read_bytes()
    calls = []

    def fake(url, lo=None, hi=None, suffix=None, size=None, stats=None, **k):
        calls.append((lo, hi, suffix))
        if suffix is not None:
            return raw[-suffix:], len(raw)
        return raw[lo:hi + 1], len(raw)
    monkeypatch.setattr(asdf_cut, 'get_range', fake)
    c = asdf_cut.cutout('file://x', 100, 356, 300, 556)
    assert np.array_equal(c['data'], d[100:356, 300:556])
    assert np.array_equal(c['err'], e[100:356, 300:556])
    assert np.array_equal(c['dq'], q[100:356, 300:556])
    fetched = sum((h - l + 1) for l, h, s in calls if s is None)
    assert fetched < 0.6 * len(raw)  # only the chunks that overlap the band
