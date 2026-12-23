"""Chunk velocities -> one velocity per observation, and the barycentric correction."""
import json, os
import numpy as np
CL = 299792458.0
KECK = dict(lat=19.8263, longi=-155.4717, alt=4145.0)


def bary(jd, vel, voff, star):
    """Barycentric velocities (m/s) and BJD_TDB from the fitted Doppler velocities relative to the template.
    The measured redshift is composed relativistically: 1+z = D(vel) (1 + voff/c)."""
    from barycorrpy.barycorrpy import get_BC_vel
    from barycorrpy import utc_tdb
    b = np.asarray(vel) / CL; z = np.sqrt((1 + b) / (1 - b)) * (1 + voff / CL) - 1
    k = dict(ra=star['star_ra'], dec=star['star_dec'], pmra=star['star_pmra'], pmdec=star['star_pmdec'], rv=star['star_rv0'], ephemeris='de430',
             px=star.get('parallax', 0.0) or 0.0, **KECK)
    rv = get_BC_vel(JDUTC=np.asarray(jd), zmeas=z, **k)[0]; bjd = utc_tdb.JDUTC_to_BJDTDB(JDUTC=np.asarray(jd), **k)[0]
    return np.asarray(rv), np.asarray(bjd)


def robust_sd(x, axis=None):
    m = np.nanmedian(x, axis=axis, keepdims=True); return 1.4826 * np.nanmedian(np.abs(x - m), axis=axis)


def chunk_series(V, E, min_sig=4.0, good=None, iters=30, floor=0.0, prior_sig=None, nu=0.0):
    """Robust two-way model V[obs, chunk] = rv[obs] + offset[chunk] + noise with sd s[chunk].
    prior_sig, nu: predicted scatter per chunk (any scale) and its weight in nights: s^2 is pulled towards k*prior_sig^2.
    s comes from the scatter of each chunk's own series; outliers are down-weighted (Student-like weights).
    Returns rv, err, offset, s, weights."""
    V = np.array(V, float); no, nc = V.shape
    use = np.isfinite(V).sum(0) >= max(3, 0.7 * no)
    if good is not None: use &= good
    V[:, ~use] = np.nan
    rv = np.nanmedian(V, 1); s = np.full(nc, np.nan)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        W = np.ones_like(V); off = np.nanmedian(V - rv[:, None], 0)
        for it in range(iters):
            R = V - rv[:, None] - off
            s = robust_sd(R, 0) * np.sqrt(no / max(no - 1.0, 1)); s = np.hypot(np.maximum(s, min_sig), floor)
            if nu > 0:
                f = np.nanmedian(s[use] / prior_sig[use]); q = np.where(np.isfinite(prior_sig), f * prior_sig, s); s = np.sqrt(((no - 1) * s ** 2 + nu * q ** 2) / (no - 1 + nu))
            t = R / s; W = 1 / (1 + (np.abs(t) / 3.0) ** 4) / s ** 2; W[~np.isfinite(W)] = 0
            off = np.nansum(W * (V - rv[:, None]), 0) / np.maximum(W.sum(0), 1e-300); off[~use] = np.nan
            new = np.nansum(W * (V - off), 1) / W.sum(1); d = np.abs(new - rv).max(); rv = new
            if d < 1e-4: break
        R = V - rv[:, None] - off; err = np.sqrt(np.nansum(W ** 2 * R ** 2, 1)) / W.sum(1)
    return rv, err, off, s, W


def load_stars(path=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'stars.json')):
    return json.load(open(path))
