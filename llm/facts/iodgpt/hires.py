"""Keck/HIRES raw frames (three-CCD mosaic, August 2004 onwards) to one-dimensional spectra, without PypeIt.

  read()       raw FITS -> image in electrons (overscan, trim, orientation, gain); same numbers as PypeIt (tests/test_hires.py)
  identify()   which echelle order each trace is, and the wavelength scale, from the iodine lines of the frame itself
The extraction is the version 2 one (hires2/extract2.py), unchanged. Its slow loops run in C (iodc/fast.py) and give the same numbers to the last bit;
IODC_EXTRACT=python uses the Python reference instead.

Why no arc lamps: the velocity fit re-derives the wavelengths of every 80-pixel piece from the iodine lines and needs only a
starting value good to a fraction of a pixel. The iodine lines give that directly, so the 15 minutes and 2.5 GB per night
that a full arc and flat calibration costs are not needed. The dispersion curve comes from one reference night
(iodc/ref/hires_wave.npz) and is moved to the frame with a low-order polynomial."""
import contextlib, os
import numpy as np
from . import fast, rules

HERE = os.path.dirname(os.path.abspath(__file__))
GAIN = {'low': (1.9, 2.1, 2.1), 'high': (0.78, 0.86, 0.84)}      # e-/ADU of CCD 1 (blue), 2 (green), 3 (red); Keck's HIRES page, as in PypeIt
LINEAR_ADU = 0.7 * 65535      # above this the CCD response is no longer linear (PypeIt's limit)
SIGMA_PX = 1.7                # Gaussian width of the instrument profile, for matching only


class FrameError(RuntimeError):
    """A raw frame that this code cannot use; the message says why."""


class CutError(FrameError):
    """A file that ends too early: worth fetching again if it was already on the disk."""


def check(h0):
    """Raise FrameError unless the primary header belongs to the supported set-up."""
    if 'CCDGAIN' not in h0 or 'DETLSIZE' not in h0:
        raise FrameError('not a HIRES mosaic frame (frames before August 2004 come from another detector and are not supported)')
    if str(h0['CCDGAIN']).strip().lower() not in GAIN: raise FrameError(f"detector gain setting {h0['CCDGAIN']!r} is unknown (expected low or high)")
    if str(h0.get('BINNING', '')).replace(' ', '') != '3,1':
        raise FrameError(f"binning {h0.get('BINNING')} is not supported (only 3,1)")


def _section(card):
    """'[5:687,1:4096]' -> [5, 687, 1, 4096]."""
    return [int(v) for p in str(card).strip('[] ').split(',') for v in p.split(':')]


def opened(path):
    """The FITS file: opened, or path itself if it is an open one."""
    from astropy.io import fits
    return fits.open(path) if isinstance(path, (str, os.PathLike)) else contextlib.nullcontext(path)


def _counts(hdu):
    """Counts of one CCD, blank pixels as nan. Old versions of astropy (seen with 6.1) return them as ordinary counts when the data are unsigned."""
    blank, zero = hdu.header.get('BLANK'), hdu.header.get('BZERO', 0); raw = np.asarray(hdu.data)
    if blank is None or raw.dtype.kind == 'f': return raw
    hit = raw == blank + zero; raw = raw.astype(np.float32); raw[hit] = np.nan; return raw


def _raw(path, det):
    """Counts [4076 rows, column] of one CCD as they are stored, gain, first and last data column (from 1), and whether the image must be mirrored."""
    with opened(path) as h:
        check(h[0].header)
        try: raw = _counts(h[det])
        except IndexError as e: raise CutError(f'the file ends before CCD {det}') from e
        except (OSError, TypeError, ValueError) as e:
            if getattr(e, 'errno', None): raise
            raise CutError(f'the data of CCD {det} are not complete') from e
        gain = GAIN[str(h[0].header['CCDGAIN']).strip().lower()][det - 1]
        try: x0, x1, y0, y1 = _section(h[det].header['DATASEC']); d0, d1, e0, e1 = _section(h[det].header['DETSEC'])
        except (KeyError, ValueError) as e: raise FrameError(f'the header does not say where the data lie on CCD {det}') from e
    if raw.shape[0] != 4096 or (y0, y1) != (1, 4096) or e0 > e1 or not (1 <= x0 < x1) or raw.shape[1] - x1 < 20:
        raise FrameError(f"CCD {det} has a layout this program does not know (image {raw.shape[1]} x {raw.shape[0]}, data {x0}:{x1},{y0}:{y1})")
    return raw[:4076], gain, x0, x1, d0 > d1


def electrons(path, det=2, pf=None, add=None):
    """Image in e-, divided by the pixel flat pf, and the mask of pixels above the linear range: the image and the last mask of read(), without the two
    others, which follow from the image. add: a sum of images to which this one is added (0 to begin)."""
    raw, gain, x0, x1, flip = _raw(path, det)
    if add is not None and np.ndim(add) == 0: add = np.zeros((len(raw), x1 - x0 + 1))
    if fast.on() and raw.dtype == np.float32: return fast.image(raw, x0 - 1, x1, x1 + rules.frozen(), gain, LINEAR_ADU, flip, pf, add)
    im, _, _, sat = _reduce(raw, gain, x0, x1, flip)
    if add is not None: add += im.astype(np.float32); return add, None
    return im if pf is None else im / pf, sat


def read(path, det=2):
    """One CCD of a raw frame. Returns image [row, column] in e- (wavelength increases with the row), its variance,
    good-pixel mask, and the mask of pixels above the linear range. Any other layout than that of the mosaic since 2004 is refused."""
    return _reduce(*_raw(path, det))


def _reduce(raw, gain, x0, x1, flip):
    raw = np.asarray(raw, float); im = raw[:, x0 - 1:x1]; over = np.median(raw[:, x1 + rules.frozen():], 1, keepdims=True); sat = im > LINEAR_ADU; im = (im - over) * gain      # sections count from 1 and include both ends: column x1 (from 0) is the first of the overscan
    if flip: im, sat = im[:, ::-1], sat[:, ::-1]      # the overscan was taken off before turning the image, so its side is always the right one
    return im, np.clip(im, 0, None) + 3.1 ** 2, np.isfinite(im), sat


# ---------------------------------------------------------------- orders and wavelengths from the iodine lines
_ref = {}


def reference():
    """Dispersion curve of the reference night: wavelength (air, A) of 16 orders by 4076 rows, echelle order numbers, trace positions."""
    if not _ref:
        z = np.load(os.path.join(HERE, 'ref', 'hires_wave.npz')); x = np.linspace(-1, 1, int(z['nrow']))
        _ref.update(wave=np.array([np.polynomial.legendre.legval(x, c) for c in z['coef']]), order=z['order'], trace=z['trace'])
    return _ref


def _highpass(y, win=151, c=None):
    """c: the running median of y, if it is known already."""
    from scipy.ndimage import median_filter
    y = np.nan_to_num(np.asarray(y, float)); c = median_filter(y, win, mode='nearest') if c is None else c; z = np.where(c > 0, y / np.where(c > 0, c, 1) - 1, 0.0)
    z = np.clip(z, -0.8, 0.8); z -= z.mean(); return z


def _highpass_all(Y):
    """_highpass of every row."""
    if not fast.on(): return np.array([_highpass(y) for y in Y])
    c = fast.median_filter(np.nan_to_num(np.asarray(Y, float)).T, 151).T; return np.array([_highpass(y, c=m) for y, m in zip(Y, c)])


_expected = {}


def expected(atlas):
    """iodine_expected, kept for the next frame with the same atlas."""
    if not (_expected and _expected['atlas'][0] is atlas[0] and _expected['atlas'][1] is atlas[1]): _expected.update(atlas=tuple(atlas), X=iodine_expected(atlas))
    return _expected['X']


def iodine_expected(atlas):
    """The iodine absorption as this instrument would see it, high-passed, on the reference grid; rows without iodine are zero."""
    from scipy.ndimage import gaussian_filter1d
    aw, af = atlas; R = reference(); out = []
    cum = np.concatenate([[0], np.cumsum(0.5 * (af[1:] + af[:-1]) * np.diff(aw))])
    for w in R['wave']:
        e = np.concatenate([[w[0] - (w[1] - w[0]) / 2], 0.5 * (w[1:] + w[:-1]), [w[-1] + (w[-1] - w[-2]) / 2]]); inside = (e[:-1] > aw[0]) & (e[1:] < aw[-1])
        f = np.where(inside, np.diff(np.interp(e, aw, cum)) / np.diff(e), 1.0); out.append(np.where(inside, _highpass(gaussian_filter1d(f, SIGMA_PX)), 0.0))
    return np.array(out)


def _xcorr(a, b, lag):
    """Normalised correlation of a(x) with b(x - s) for s in -lag..lag."""
    n = len(a); F = np.fft.rfft(a, 2 * n) * np.conj(np.fft.rfft(b, 2 * n)); c = np.fft.irfft(F, 2 * n)
    return np.concatenate([c[-lag:], c[:lag + 1]]) / np.sqrt((a @ a) * (b @ b) + 1e-30)


def _peak(c):
    k = int(np.argmax(c))
    if not 0 < k < len(c) - 1: return float(k), float(c[k])
    d = c[k - 1] - 2 * c[k] + c[k + 1]; return k + 0.5 * (c[k - 1] - c[k + 1]) / d, float(c[k])


def _shift(coef, k, n):
    u = 2 * np.arange(n) / n - 1; v = (k - 7.5) / 7.5; return coef[0] + coef[1] * u + coef[2] * u ** 2 + coef[3] * v + coef[4] * u * v


_legendre = {}


def dispersion(coef, n=4076):
    """Wavelengths [16, n] of a frame from its five shift coefficients (pixels against the reference night)."""
    x = np.arange(n); W = []
    if n not in _legendre: _legendre[n] = [np.polynomial.legendre.legfit(np.linspace(-1, 1, n), w, 7) for w in reference()['wave']]      # the same for every frame
    for k, co in enumerate(_legendre[n]): W.append(np.polynomial.legendre.legval(2 * (x - _shift(coef, k, n)) / (n - 1) - 1, co))
    return np.array(W)


MIN_SEGMENTS = 20      # of about 80 parts of the spectrum


def identify(spec, atlas, lag=60, nseg=6, min_corr=0.2):
    """spec: [ntrace, nrow] extracted spectra in detector order, taken through the iodine cell.
    Returns index of the trace that is reference order k (k = 0..15), wavelength [16, nrow], and a dict of quality numbers.
    Raises FrameError when the iodine lines are not found (no cell in the beam, too faint, or another set-up)."""
    R = reference(); X = expected(atlas); S = _highpass_all(spec); nt, no = len(S), len(X); strong = [k for k in range(no) if X[k].std() > 0.02]
    C = np.full((nt, no), np.nan)
    for i in range(nt):
        for k in strong:
            if not -3 <= i - k <= nt - no + 3: continue      # pairs that the next line does not look at
            C[i, k] = fast.max_correlation(S[i], X[k], lag) / np.sqrt((S[i] @ S[i]) * (X[k] @ X[k]) + 1e-30) if fast.on() else _peak(_xcorr(S[i], X[k], lag))[1]      # used only to find the best match, so its last digits do not matter
    best = max(range(-3, nt - no + 4), key=lambda s: np.nanmean([C[k + s, k] if 0 <= k + s < nt else 0 for k in strong])); used = [k for k in strong if 0 <= k + best < nt]
    corr = np.array([C[k + best, k] for k in used])
    if len(used) < 4 or np.median(corr) < min_corr:
        raise FrameError(f'iodine lines not recognised (median correlation {np.median(corr) if len(used) else 0:.2f}): cell out, too little light, or another grating angle')
    if best < 0 or best + no > nt: raise FrameError(f'only part of the 16 orders is on the detector or traced ({nt} traces, first wanted order at trace {best})')
    n = S.shape[1]; L = n // nseg; P = []
    for k in used:
        for j in range(nseg):
            a, b = j * L, (j + 1) * L; x = X[k, a:b]
            if x.std() < 0.02: continue
            s, c = _peak(_xcorr(S[k + best, a:b], x, lag)); P.append(((a + b) / n - 1, (k - 7.5) / 7.5, s - lag, c))
    P = np.array(P).reshape(-1, 4); u, v, s, c = P.T; good = c > 0.1; A = np.stack([np.ones_like(u), u, u ** 2, v, u * v], 1)
    if good.sum() < MIN_SEGMENTS and not (rules.frozen() and good.any()): raise FrameError(f'the iodine lines are seen in only {good.sum()} of {len(P)} parts of the spectrum: no wavelength scale can be made')
    good &= np.abs(s - np.median(s[good])) < 15
    for _ in range(6):
        if good.sum() < MIN_SEGMENTS and not (rules.frozen() and good.any()): raise FrameError(f'only {good.sum()} of {len(P)} parts of the spectrum agree on the wavelength scale')
        q = np.linalg.lstsq(A[good] * c[good, None], s[good] * c[good], rcond=None)[0]; r = s - A @ q; sd = 1.4826 * np.median(np.abs(r[good])) + 0.02; good = np.abs(r) < 4 * sd
    wave = dispersion(q, n); x = np.arange(n)
    for k in used: sh = _shift(q, k, n); y = np.interp(x - sh, x, X[k]); corr[used.index(k)] = S[k + best] @ y / np.sqrt((S[k + best] @ S[k + best]) * (y @ y))      # correlation with the shifts removed
    bad = [int(k) for k, a in zip(used, corr) if a < 0.3 * np.median(corr)]      # an order that does not show its iodine lines is not what it seems
    return np.arange(no) + best, wave, dict(bad_orders=bad, corr_order={int(k): float(a) for k, a in zip(used, corr)}, corr=float(np.median(corr)), shift_px=float(q[0]), shift_scatter_px=float(sd), n_segments=int(good.sum()), coef=q)


# ---------------------------------------------------------------- one frame
def _filled(im, half=16):
    """im with every blank pixel replaced by the median of the pixels up to `half` rows above and below it. For finding the orders only: the
    extraction gets the image with its blanks, and treats them as damaged pixels."""
    bad = np.argwhere(~np.isfinite(im))
    if not len(bad): return im
    out = im.copy()
    for r, c in bad: y = im[max(r - half, 0):r + half + 1, c]; y = y[np.isfinite(y)]; out[r, c] = np.median(y) if len(y) else 0.0
    return out


def line_up(y, ref):
    """Index of the trace that lies where each of the 16 orders lay in the iodine frame of the night (positions along the slit, middle row), apart from a common
    shift. The rules `next` also allow a smooth tilt of up to 5 pixels over the 16 orders: refraction by the air differs between two stars."""
    d = np.asarray(y)[:, None] - np.asarray(ref)[None]; idx = np.abs(d).argmin(0); off = d[idx, np.arange(len(ref))]; i = np.arange(len(ref)); tilt = np.polyfit(i, off, 1)[0] * (len(ref) - 1)
    rest = off - tilt * i / (len(ref) - 1) if not rules.frozen() and np.ptp(off) > 2 and abs(tilt) <= 5 else off
    if np.ptp(rest) > 2 or np.abs(np.median(off)) > 6: raise FrameError('orders do not line up with the iodine frame of the night')
    return idx


def trace(im):
    """Traces of the orders (hires2/extract2.py); an image without continuous orders (arc lamp, bias, closed shutter) is a FrameError."""
    from hires2 import extract2 as E
    n = np.count_nonzero(~np.isfinite(im)); why = f'the spectral orders cannot be followed: {n} blank pixel{"s" if n != 1 else ""}, mostly overflowed by cosmic rays. --science next can use such frames' if n and rules.frozen() else ''
    if not rules.frozen(): im = _filled(im)
    try: tr = fast.trace_orders(im) if fast.on() else E.trace_orders(im)
    except (ValueError, IndexError, np.linalg.LinAlgError) as e: raise FrameError(why or 'no continuous spectral orders in this image: not a star exposure, or no light') from e
    if len(tr) < 10: raise FrameError(why or f'only {len(tr)} spectral orders found: no star, or far too little light')
    return tr


def _side_background(im, cen, lo=5.5, hi=8.5):
    """Median background (e- per pixel) beside a trace."""
    if fast.on(): j = np.clip(np.round(cen[:, None] + np.array([-hi + .5, -7, -lo - .5, lo + .5, 7, hi - .5])).astype(int), 0, im.shape[1] - 1); return fast.median(np.take(im, j + np.arange(len(cen))[:, None] * im.shape[1]))
    r = np.arange(len(cen)); a = [im[r, np.clip(np.round(cen + s).astype(int), 0, im.shape[1] - 1)] for s in (-hi + .5, -7, -lo - .5, lo + .5, 7, hi - .5)]; return float(np.median(a))


MAX_OFF = 0.3      # an exposure-meter midpoint further than this share of the exposure from its middle is not believed


def exposure_length(h0):
    """Length of the exposure in seconds. The card EXPTIME is wrong in about 3% of the frames (0.66 s for an exposure of 329 s, when the exposure
    meter ended it), so it is used only if it fits the start and end stamps; otherwise ELAPTIME, if that one fits. The rules `next` know that the end
    stamp can be late."""
    import datetime
    t = float(h0['EXPTIME'])
    try: span = (datetime.datetime.fromisoformat(h0['DATE_END']) - datetime.datetime.fromisoformat(h0['DATE_BEG'])).total_seconds()
    except (KeyError, TypeError, ValueError):
        try: span = float(h0['ELAPTIME'])
        except (KeyError, TypeError, ValueError): return t
    if abs(t - span) <= 4: return t
    try: e = float(h0['ELAPTIME'])
    except (KeyError, TypeError, ValueError): e = np.nan
    if abs(e - span) <= 4: return e
    if not rules.frozen():      # an end stamp that comes late: up to a minute if the two cards agree, up to 15 s for one card alone
        if abs(t - e) <= 2 and -4 <= span - t <= 60: return t
        for x in (t, e):
            if -4 <= span - x <= 15: return x
    raise FrameError(f"the header does not say how long the exposure was (EXPTIME {t:g} s, ELAPTIME {e:g} s, end minus start {span:g} s)")


def length(h0):
    """The exposure length that the rules in use take. Default: exposure_length(), or EXPTIME (and the flag check_time) when the header contradicts itself."""
    if not rules.safe(): return float(h0['EXPTIME'])
    try: return exposure_length(h0)
    except FrameError:
        if not rules.frozen(): raise
        return float(h0['EXPTIME'])


def midpoint(h0, exposure_meter=True):
    """Seconds from the start of the exposure to its middle, and how it was found:
      flux-weighted      exposure meter, header card EXM0FWMP (whole seconds from the start, rounded down, so half a second is added)
      geometric          half the exposure time: no exposure meter reading, or not asked for
      geometric-refused  half the exposure time, because the reading lies outside the exposure or more than 30% of it from the middle
    That the card counts seconds from the start is tested in docs/midpoint.md."""
    t = length(h0)
    if not exposure_meter: return 0.5 * t, 'geometric'
    try: m, n = float(h0['EXM0FWMP']), float(h0['EXM0SSUM'])
    except (KeyError, TypeError, ValueError): return 0.5 * t, 'geometric'
    if not n > 0: return 0.5 * t, 'geometric'
    if rules.frozen(): return (min(m + 0.5, t), 'flux-weighted') if 0 < m < t else (0.5 * t, 'geometric')
    return (m + 0.5, 'flux-weighted') if 0 <= m < t and abs(m + 0.5 - 0.5 * t) <= max(MAX_OFF * t, 1.0) else (0.5 * t, 'geometric-refused')


def time_doubt(h0):
    """Seconds by which the middle of the exposure moves when the length is taken from the more careful rule; nan if the header contradicts itself."""
    try: t = exposure_length(h0)
    except FrameError: return float('nan')
    return 0.5 * (t - float(h0['EXPTIME']))


def times(h0, star, exposure_meter=False, koaid=None):
    """Mid-exposure JD (UTC), an approximate barycentric correction (m/s, only for placing the pieces of spectrum), and how the middle was found."""
    from astropy.time import Time, TimeDelta
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    t = Time(h0['DATE_BEG'] if 'DATE_BEG' in h0 else h0['DATE-OBS'] + 'T' + h0['UTC'], format='isot', scale='utc')
    if koaid:      # the archive name holds the start in seconds of the UT day: a second opinion on the clock in the header
        d = abs((t.jd + 0.5) % 1 * 86400 - float(koaid[12:]))
        if min(d, 86400 - d) > 90: raise FrameError(f'the start time in the header ({t.isot}) and in the archive name ({koaid}) differ by {min(d, 86400 - d):.0f} s')
    m, how = midpoint(h0, exposure_meter); t = t + TimeDelta(m, format='sec'); c = SkyCoord(star['ra'] * u.deg, star['dec'] * u.deg); keck = EarthLocation.from_geodetic(-155.4717 * u.deg, 19.8263 * u.deg, 4145 * u.m)
    return t.jd, float(c.radial_velocity_correction('barycentric', obstime=t, location=keck).to(u.m / u.s).value), how


def sky(jd, star):
    """Sun altitude, Moon distance (degrees) and lit fraction of the Moon at Keck."""
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_body, get_sun
    import astropy.units as u
    t = Time(jd, format='jd'); k = EarthLocation.from_geodetic(-155.4717 * u.deg, 19.8263 * u.deg, 4145 * u.m); m = get_body('moon', t, k); s = get_sun(t); aa = AltAz(obstime=t, location=k)
    alt = float(m.transform_to(aa).alt.deg); el = m.separation(s, origin_mismatch='ignore').rad
    return dict(sun_alt=float(s.transform_to(aa).alt.deg), moon_alt=alt, moon_dist=float(SkyCoord(star['ra'] * u.deg, star['dec'] * u.deg).separation(SkyCoord(m.ra, m.dec)).deg), moon_lit=float((1 - np.cos(el)) / 2))


def _order(im, cen):
    """extract2.extract_order for an image whose variance follows from itself: flux, error, number of repaired pixels."""
    if fast.on(): return fast.extract_order(im, None, None, cen)
    from hires2 import extract2 as E
    return E.extract_order(im, im, np.isfinite(im), cen)      # the reference looks at the variance only to see where it is finite


def extract(path, pixel_flat, atlas=None, like=None, activity=True):
    """All that is needed from one raw frame (path, or the opened FITS file). Give `atlas` for a frame taken through the iodine cell; for a frame without iodine give
    `like`, the result of an iodine frame of the same night with the same grating angles.
    Returns dict: flux, err, wave [16, 4076] (green CCD), quality numbers, and with activity=True the four orders of H-alpha and Ca II H & K."""
    im, sat = electrons(path, 2, pixel_flat); tr = trace(im)
    X = [_order(im, c) for c in tr]; F = np.array([a[0] for a in X]); S = np.array([a[1] for a in X]); rep = np.array([a[2] for a in X])
    if atlas is not None: idx, wave, q = identify(F, atlas)
    else:      # no iodine: the orders lie where they lay in the iodine frame, apart from a common shift along the slit
        mid = tr.shape[1] // 2; idx = line_up(tr[:, mid], like['trace'][:, mid])
        wave = like['wave'].copy(); q = dict(bad_orders=[], corr=np.nan, shift_px=like['shift_px'], shift_scatter_px=np.nan, n_segments=0, coef=like['coef'])
    f, e, tr = F[idx], S[idx], tr[idx]; off = tr[:, 2038] - reference()['trace'][:, 1]; lost = sorted(set(q['bad_orders']) | set(np.flatnonzero(np.abs(off - np.median(off)) > 3).tolist()))      # traces keep their spacing: one that is out of line is not the order it should be
    if len(lost) > 3 and not rules.frozen(): raise FrameError(f'{len(lost)} of 16 orders are not where they should be')
    if not rules.frozen(): f[lost] = np.nan; e[lost] = np.nan
    r = np.arange(im.shape[0])[:, None]
    near = np.clip(np.round(tr[:, :, None]).astype(int) + np.arange(-2, 3), 0, im.shape[1] - 1); hit = sat[r, near].any(2)
    f = np.where(hit, np.nan, f); e = np.where(hit, np.nan, e)      # pixels above the linear range are not used
    with np.errstate(all='ignore'): snr = np.nanmedian(f / e, 1)
    whole = im if rules.frozen() else _filled(im)
    out = dict(flux=f.astype(np.float32), err=e.astype(np.float32), wave=wave, trace=tr, coef=q['coef'], corr=q['corr'], shift_px=q['shift_px'], shift_scatter_px=q['shift_scatter_px'],
               snr=float(np.nanmedian(snr)), lost_orders=lost, n_segments=q['n_segments'], saturated=float(hit.mean()), repaired=int(rep[idx].sum()), background=float(np.median([_side_background(whole, c) for c in tr]) * 9 / max(np.nanmedian(f), 1.0)),
               spatial_shift=float(np.median(tr[:, 2038] - reference()['trace'][:, 1])))
    if activity: out['activity'] = activity_orders(path, out['spatial_shift'], q['coef'])
    return out


def activity_orders(path, dspat, coef):
    """Orders 91, 90, 89 (Ca II K and H and the S-index side bands, blue CCD) and 54 (H-alpha, red CCD): flux, err, wave [4, 4076].
    No pixel flat is applied (the quartz lamp has too little blue light)."""
    z = np.load(os.path.join(HERE, 'ref', 'hires_activity.npz')); leg = np.polynomial.legendre; x = np.arange(4076.); u = 2 * x / 4075 - 1; F = []; S = []; W = []; ims = {}; sats = []
    for m, ccd, tc, wc in zip(z['order'], z['ccd'], z['trace'], z['wave']):
        if ccd not in ims: ims[ccd] = electrons(path, int(ccd))
        im, sat = ims[ccd]; cen = leg.legval(u, tc) + dspat; whole = im if rules.frozen() else _filled(im)
        for _ in range(2):      # small common correction of the trace from the light itself
            J = np.round(cen).astype(int)[:, None] + np.arange(-4, 5); D = whole[np.arange(4076)[:, None], np.clip(J, 0, im.shape[1] - 1)]; b = np.median(D[:, [0, -1]]); P = np.clip(D - b, 0, None).sum(0)
            cen = cen + np.clip((P * np.arange(-4, 5)).sum() / max(P.sum(), 1) - np.mean(cen - np.round(cen)), -2, 2)
        f, e, _ = _order(im, cen); F.append(f); S.append(e); W.append(leg.legval(2 * (x - coef[0] - coef[1] * u - coef[2] * u * u) / 4075 - 1, wc))
        sats.append(float(sat[np.arange(4076)[:, None], np.clip(np.round(cen).astype(int)[:, None] + np.arange(-2, 3), 0, im.shape[1] - 1)].any(1).mean()))
    return dict(order=z['order'], flux=np.array(F, np.float32), err=np.array(S, np.float32), wave=np.array(W), saturated=np.array(sats))
