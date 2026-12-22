"""Green-chip (det 2) extraction of HIRES frames using PypeIt calibrations.

PypeIt (keck_hires) provides: overscan subtraction/trimming/orientation, the pixel flat,
order edges (Slits), ThAr 2D wavelength solution + tilts (wavelength image, vacuum, observed frame).
This module does a fast optimal (Horne 1986) extraction along each order with an empirical,
smoothly varying spatial profile, a linear background across the slit, and cosmic-ray rejection.

Output: one FITS file per exposure, primary data = float array [4, norder, nspec]:
  0 flux (e-), 1 sigma (e-), 2 continuum estimate (blaze from flat), 3 wavelength (AIR, A)
and a header carrying target/time information and the echelle order numbers (ORD0..).
"""
import os, glob
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter, uniform_filter1d

from .atlas import vac_to_air


def mid_time_bvc(h0):
    from astropy.time import Time, TimeDelta
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    t0 = Time(h0['DATE_BEG'], format='isot', scale='utc') if 'DATE_BEG' in h0 else \
        Time(h0['DATE-OBS'] + 'T' + h0['UTC'], format='isot', scale='utc')
    tm = t0 + TimeDelta(0.5 * float(h0['EXPTIME']), format='sec')
    keck = EarthLocation.from_geodetic(lon=-155.4717 * u.deg, lat=19.8263 * u.deg, height=4145 * u.m)
    try:
        c = SkyCoord(h0['RA'] + ' ' + h0['DEC'], unit=(u.hourangle, u.deg), frame='icrs')
        bvc = c.radial_velocity_correction('barycentric', obstime=tm, location=keck).to(u.m / u.s).value
    except Exception:
        bvc = 0.0
    return tm.jd, float(bvc)


def load_calibs(calib_dir, det=2):
    from pypeit.slittrace import SlitTraceSet
    from pypeit.flatfield import FlatImages
    from pypeit.wavecalib import WaveCalib
    sl = glob.glob(os.path.join(calib_dir, f'Slits_*_DET0{det}.fits*'))[0]
    fl = glob.glob(os.path.join(calib_dir, f'Flat_*_DET0{det}.fits'))[0]
    wc = glob.glob(os.path.join(calib_dir, f'WaveCalib_*_DET0{det}.fits'))[0]
    slits = SlitTraceSet.from_file(sl, chk_version=False)
    flat = FlatImages.from_file(fl, chk_version=False)
    wv = WaveCalib.from_file(wc, chk_version=False)
    return slits, flat, wv


def process_frame(raw_file, flat, slits, det=2):
    """Overscan-subtract, trim, orient and pixel-flat-field one raw frame with PypeIt."""
    from pypeit.spectrographs.util import load_spectrograph
    from pypeit.images import buildimage
    spec = load_spectrograph('keck_hires')
    par = spec.config_specific_par(raw_file)
    fpar = par['scienceframe']
    fpar['process']['use_biasimage'] = False
    fpar['process']['use_pixelflat'] = True
    fpar['process']['use_illumflat'] = False
    fpar['process']['use_specillum'] = False
    fpar['process']['mask_cr'] = False
    img = buildimage.buildimage_fromlist(spec, det, fpar, [raw_file], flatimages=flat, slits=slits)
    return img


def _profile_extract(sci, var, gpm, lo, hi, rows, nblock=64, halfw=None, rn=3.0):
    """Optimal extraction of one order. lo/hi: edge columns per row (float)."""
    nspec = sci.shape[0]
    cen = 0.5 * (lo + hi)
    width = np.median(hi - lo)
    # Find object position: median spatial profile in slit coordinates
    nsamp = int(np.ceil(width)) + 1
    u = np.arange(nsamp) - nsamp / 2.0            # offset from slit centre (pixels)
    def cut(r):
        cols = cen[r] + u
        c0 = np.floor(cols).astype(int); fr = cols - c0
        ok = (c0 >= 0) & (c0 + 1 < sci.shape[1])
        out = np.full(nsamp, np.nan); vv = np.full(nsamp, np.nan); gg = np.zeros(nsamp, bool)
        c0c = np.clip(c0, 0, sci.shape[1] - 2)
        out[ok] = ((1 - fr) * sci[r, c0c] + fr * sci[r, c0c + 1])[ok]
        vv[ok] = ((1 - fr) * var[r, c0c] + fr * var[r, c0c + 1])[ok]
        gg[ok] = (gpm[r, c0c] & gpm[r, c0c + 1])[ok]
        return out, vv, gg
    S = np.zeros((nspec, nsamp)); V = np.zeros((nspec, nsamp)); G = np.zeros((nspec, nsamp), bool)
    for r in range(nspec):
        S[r], V[r], G[r] = cut(r)
    G &= np.isfinite(S) & np.isfinite(V) & (V > 0)
    # edge pixels (2 on each side) are unreliable
    G[:, :2] = False; G[:, -2:] = False
    # object centroid from the global profile
    prof = np.nanmedian(np.where(G, S, np.nan), axis=0)
    pk = np.nanargmax(np.where(np.abs(u) < width / 2 - 2, prof, -np.inf))
    obj_u = u[pk]
    # background = pixels farther than ~4 px from object (binned x3 => ~1.4")
    bgmask = (np.abs(u - obj_u) > 4.5)
    flux = np.zeros(nspec); err = np.zeros(nspec); box = np.zeros(nspec)
    # background per row: robust linear fit over bg pixels
    B = np.zeros_like(S)
    for r in range(nspec):
        m = G[r] & bgmask
        if m.sum() >= 3:
            y = S[r, m]; x = u[m]
            med = np.median(y); mad = 1.4826 * np.median(np.abs(y - med)) + 1e-6
            k = np.abs(y - med) < 5 * mad + 3 * np.sqrt(np.median(V[r, m]))
            if k.sum() >= 3:
                p = np.polyfit(x[k], y[k], 1 if k.sum() >= 5 else 0)
                B[r] = np.polyval(p, u)
            else:
                B[r] = med
    D = S - B
    # empirical profile: block medians, smoothed along spectral direction
    P = np.where(G, D, 0.0)
    tot = P.sum(1)
    Pn = np.where(tot[:, None] > 0, P / np.where(tot[:, None] == 0, 1, tot[:, None]), 0)
    Pn = median_filter(Pn, size=(nblock, 1), mode='nearest')
    Pn = uniform_filter1d(Pn, nblock, axis=0, mode='nearest')
    Pn = np.clip(Pn, 0, None)
    Pn[:, bgmask] = 0.0
    Pn /= np.clip(Pn.sum(1, keepdims=True), 1e-12, None)
    # optimal extraction with CR rejection
    for r in range(nspec):
        g = G[r] & (Pn[r] > 0)
        if g.sum() < 2:
            continue
        f = 0.0; Vm = V[r]
        for _ in range(3):
            w = Pn[r] ** 2 / V[r]
            den = np.sum(np.where(g, w, 0))
            if den <= 0:
                break
            f = np.sum(np.where(g, Pn[r] * D[r] / V[r], 0)) / den
            # update variance from model (rn^2 + model counts + background)
            Vm = np.clip(f * Pn[r] + B[r], 0, None) + rn ** 2
            Vm = np.maximum(Vm, V[r] * 0.5)
            Vr = Vm + (0.05 * f * Pn[r]) ** 2      # allow 5% profile mismatch (line tilt) in CR test
            dev = (D[r] - f * Pn[r]) ** 2 / Vr
            bad = g & (dev > 25)
            if not bad.any():
                break
            g = g & ~(bad & (dev >= dev[bad].max()))
        flux[r] = f
        err[r] = np.sqrt(1.0 / np.sum(np.where(g, Pn[r] ** 2 / Vm, 0)))
        box[r] = np.sum(np.where(G[r] & ~bgmask, D[r], 0))
    return flux, err, box, obj_u


# Fixed echelle-order set written for every frame (ascending wavelength), so that order
# indices are identical across nights: index 0 = order 71 (~5050 A) ... 15 = order 56 (~6400 A).
ORDERS = list(range(71, 55, -1))


def extract_frame(raw_file, calib_dir, out_file, det=2, orders=ORDERS):
    slits, flat, wv = load_calibs(calib_dir, det)
    img = process_frame(raw_file, flat, slits, det)
    sci = img.image
    var = np.where(img.ivar > 0, 1.0 / np.where(img.ivar > 0, img.ivar, 1), 0)
    gpm = (img.fullmask.mask == 0) if hasattr(img, 'fullmask') else (img.ivar > 0)
    waveimg = flat.pixelflat_waveimg if getattr(flat, 'pixelflat_waveimg', None) is not None else None
    left, right, _ = slits.select_edges()
    nspec = sci.shape[0]
    rows = np.arange(nspec)
    good = [i for i in range(slits.nslits) if int(slits.ech_order[i]) in orders and wv.wv_fits[i] is not None and getattr(wv.wv_fits[i], 'pypeitfit', None) is not None
            and np.all(left[:, i] > 2) and np.all(right[:, i] < sci.shape[1] - 3)]
    blaze = flat.pixelflat_model if getattr(flat, 'pixelflat_model', None) is not None else None
    F, E, C, W, ords, objpos, BX = [], [], [], [], [], [], []
    for i in good:
        lo, hi = left[:, i], right[:, i]
        f, e, bx, ou = _profile_extract(sci, var, gpm, lo, hi, rows)
        cen = 0.5 * (lo + hi) + ou
        c0 = np.clip(np.floor(cen).astype(int), 0, sci.shape[1] - 2); fr = cen - c0
        if waveimg is not None:
            wvac = (1 - fr) * waveimg[rows, c0] + fr * waveimg[rows, c0 + 1]
        else:
            wvac = wv.wv_fits[i].pypeitfit.eval(rows / (nspec - 1)) if False else None
        if blaze is not None:
            b = (1 - fr) * blaze[rows, c0] + fr * blaze[rows, c0 + 1]
        else:
            b = np.ones(nspec)
        F.append(f); E.append(e); C.append(b); W.append(vac_to_air(np.where(wvac > 0, wvac, np.nan)))
        ords.append(int(slits.ech_order[i])); objpos.append(ou); BX.append(bx)
    missing = sorted(set(orders) - set(ords))
    if missing:
        raise RuntimeError(f'orders missing from calibration/extraction: {missing}')
    F, E, C, W = map(np.array, (F, E, C, W))
    if not (np.nanmedian(F) > 0 and 4900 < np.nanmin(W) < 5100 and 6300 < np.nanmax(W) < 6500):
        raise RuntimeError(f'extraction QA failed: median flux {np.nanmedian(F):.1f}, wave {np.nanmin(W):.0f}-{np.nanmax(W):.0f}')
    # sort orders by increasing wavelength (pyodine convention: index increases with wavelength)
    o = np.argsort(np.nanmedian(W, axis=1))
    F, E, C, W = F[o], E[o], C[o], W[o]
    ords = [ords[k] for k in o]; objpos = [objpos[k] for k in o]
    h0 = fits.getheader(raw_file, 0)
    hdr = fits.Header()
    for k in ['TARGNAME', 'OBJECT', 'DATE-OBS', 'UTC', 'MJD', 'EXPTIME', 'ELAPTIME', 'DATE_BEG', 'DATE_END', 'RA', 'DEC',
              'EQUINOX', 'IODIN', 'DECKNAME', 'ECHANGL', 'XDANGL', 'BINNING', 'AIRMASS', 'PROGID', 'FIL1NAME']:
        if k in h0:
            hdr[k] = h0[k]
    hdr['RAWFILE'] = os.path.basename(raw_file)
    jd, bvc = mid_time_bvc(h0)
    hdr['JDMID'] = (jd, 'JD(UTC) mid-exposure (DATE_BEG + EXPTIME/2)')
    hdr['BVC'] = (bvc, 'approx barycentric corr, m/s (astropy); final BC via barycorrpy')
    hdr['CALIBDIR'] = os.path.abspath(calib_dir)
    hdr['EXTRTOOL'] = 'PypeIt calibs + hiresrv optimal extraction'
    hdr['WAVEMED'] = ('air', 'wavelengths converted vacuum->air (Ciddor)')
    for k, (od, ou) in enumerate(zip(ords, objpos)):
        hdr[f'ORD{k}'] = od
        hdr[f'OBJU{k}'] = round(float(ou), 2)
    os.makedirs(os.path.dirname(os.path.abspath(out_file)), exist_ok=True)
    fits.PrimaryHDU(np.array([F, E, C, W]).astype(np.float64), header=hdr).writeto(out_file, overwrite=True)
    snr = np.nanmedian(F / np.where(E > 0, E, np.nan), axis=1)
    return dict(orders=ords, snr=snr, objpos=objpos)
