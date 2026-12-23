"""The slow loops of the extraction in C (src/ioex.c), with the same results to the last bit as the Python code they stand for.

  IODC_EXTRACT=c        (default) this file
  IODC_EXTRACT=python   the reference: hires2/extract2.py and the numpy code in iodc/hires.py
Each function returns what its reference returns. Cases that the C code does not cover (another data type, pixels that are not finite) go to the
reference by themselves. Comparison: tests/test_fast.py on made-up frames, scripts/v3/speed_extract.py on real ones, docs/speed_extract.md."""
import ctypes as C, os
import numpy as np

_lib = None
_D, _F, _B = (np.ctypeslib.ndpointer(t, flags='C') for t in (np.float64, np.float32, np.uint8))


def lib():
    global _lib
    if _lib is None:
        f = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libioex.so')
        try: L = C.CDLL(f)
        except OSError as e: raise RuntimeError(f'{f} is missing or does not fit this computer: run `make` in the source folder or install iodine-c again, or set IODC_EXTRACT=python (same results, 9 times slower)') from e
        i, d, p = C.c_int, C.c_double, C.c_void_p
        for name, res, args in (('ioex_image', C.c_long, (_F, i, i, i, i, i, d, d, i, p, i, _D, p)), ('ioex_medfilt', i, (_D, i, i, i, _D)), ('ioex_blocks', i, (_D, i, i, i, i, i, i, _D)), ('ioex_follow', None, (_D, i, i, d, d, _D)), ('ioex_median', d, (_D, i)),
                                ('ioex_maxcorr', d, (_D, _D, i, i)), ('ioex_order', i, (_D, p, i, i, _D, d, d, d, i, i, d, d, d, _D, _D))): f = getattr(L, name); f.restype, f.argtypes = res, args
        _lib = L
    return _lib


def on():
    """True if the C code is to be used."""
    m = os.environ.get('IODC_EXTRACT', 'c')
    if m not in ('c', 'python'): raise ValueError('IODC_EXTRACT must be c or python')
    return m == 'c'


def _ok(rc):
    if rc == -1: raise MemoryError('not enough memory to extract a frame')
    return rc


def _arr(a): return np.ascontiguousarray(a, np.float64)


def _ptr(a): return None if a is None else a.ctypes.data


def image(raw, x0, x1, over, gain, limit, flip, pf=None, add=None):
    """raw [row, column] of single precision: electrons in columns x0:x1 (overscan from column `over`), divided by the flat pf, and the mask of pixels
    above `limit`. add: an image to which the electrons are added instead (no mask)."""
    im = np.empty((raw.shape[0], x1 - x0)) if add is None else add; sat = np.empty(im.shape, bool) if add is None else None; pf = None if pf is None else _arr(pf)
    if im.shape != (raw.shape[0], x1 - x0) or pf is not None and pf.shape != im.shape: raise ValueError(f'the pixel flat or the sum does not have the shape of the image {raw.shape[0]} x {x1 - x0}')
    _ok(lib().ioex_image(np.ascontiguousarray(raw), *raw.shape, x0, x1, over, gain, limit, flip, _ptr(pf), add is not None, im, _ptr(sat))); return im, sat


def median_filter(a, win):
    """scipy.ndimage.median_filter(a, (win, 1) or win, mode='nearest') for one or two dimensions and an odd window."""
    from scipy import ndimage
    a = _arr(a)
    if not win % 2 or not np.isfinite(a).all(): return ndimage.median_filter(a, (win, 1)[:a.ndim], mode='nearest')
    out = np.empty(a.shape); _ok(lib().ioex_medfilt(a, len(a), a.size // len(a), win, out)); return out


def median(a): a = _arr(a).ravel(); return lib().ioex_median(a, a.size)


def max_correlation(a, b, lag): return lib().ioex_maxcorr(_arr(a), _arr(b), len(a), lag)


def pixel_flat(S, win=41):
    """extract2.pixel_flat for one summed image, without the expected noise."""
    from scipy.ndimage import uniform_filter1d
    sm = uniform_filter1d(median_filter(S, win), win // 2, axis=0, mode='nearest'); lit = sm > 0.1 * np.percentile(sm, 95); sm[~lit] = 1
    pf = S / sm; pf[~(lit & (pf > 0.7) & (pf < 1.3))] = 1.0; return pf


def trace_orders(sci, step=32, half=4.0, deg=5, min_frac=0.03):
    """extract2.trace_orders."""
    from scipy.signal import find_peaks
    from scipy.ndimage import median_filter as mf
    from hires2 import extract2 as E
    sci = _arr(sci); nr, nc = sci.shape; mid = nr // 2; rows = np.arange(step // 2, nr, step); B = np.empty((len(rows), nc)); cut = np.empty((1, nc))
    if nr < 80 or not np.isfinite(sci).all(): return E.trace_orders(sci, step, half, deg, min_frac)
    _ok(lib().ioex_blocks(sci, nr, nc, mid - 40, 1, 80, 1, cut)); _ok(lib().ioex_blocks(sci, nr, nc, 0, step, step, len(rows), B)); cut = cut[0]; cut = cut - mf(cut, 25)
    pk, _ = find_peaks(cut, prominence=min_frac * np.percentile(cut, 99), distance=6); out = []; t = (rows - mid) / mid; x = (np.arange(nr) - mid) / mid
    for p in pk:
        c = np.full(len(rows), np.nan); lib().ioex_follow(B, len(rows), nc, float(p), half, c); g = np.isfinite(c)
        if g.sum() < 0.6 * len(rows): continue
        for _ in range(3): co = np.polyfit(t[g], c[g], deg); res = c - np.polyval(co, t); sd = 1.4826 * np.nanmedian(np.abs(res[g])) + 1e-3; g = np.isfinite(c) & (np.abs(res) < 5 * sd)
        out.append(np.polyval(co, x))
    return np.array(out)


def extract_order(sci, var, gpm, cen, ap=4.5, bg=(5.5, 8.5), nblock=96, sub=4, crsig=6.0, mism=0.08, rn=3.0):
    """extract2.extract_order. var is looked at only for being finite, as in the reference; var and gpm may be None (all finite pixels are good)."""
    s = _arr(sci); ok = None if gpm is None else np.ascontiguousarray(gpm, bool); f, e = np.empty(len(s)), np.empty(len(s))
    if var is not None and not np.array_equal(np.isfinite(var), np.isfinite(s)): rc = -2
    else: cen = _arr(cen); rc = _ok(lib().ioex_order(s, _ptr(ok), *s.shape, cen, ap, *bg, nblock, sub, crsig, mism, rn, f, e))
    if rc >= 0: return f, e, rc
    from hires2 import extract2 as E
    return E.extract_order(s, s if var is None else var, np.isfinite(s) if ok is None else ok, cen, ap, bg, nblock, sub, crsig, mism, rn)
