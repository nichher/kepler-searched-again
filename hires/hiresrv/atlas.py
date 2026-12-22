"""Convert an NSO/KPNO FTS iodine-cell scan (FITS-like, BITPIX=-32, wavenumber axis) into the
HDF5 format pyodine's IodineTemplate reads: wavelength (vacuum, A), wavelength_air (A),
flux, flux_normalized (continuum = 1)."""
import numpy as np, h5py

def read_nso(path):
    raw = open(path, 'rb').read()
    hdr = {}
    i = 0
    while True:
        card = raw[i:i + 80].decode('ascii', 'replace'); i += 80
        k = card[:8].strip()
        if k == 'END':
            break
        if '=' in card[:10]:
            v = card[10:].split('/')[0].strip().strip("'").strip()
            hdr[k] = v
    nhead = int(np.ceil(i / 2880.) * 2880)
    n = int(hdr['NAXIS1'])
    bo = '>' if hdr.get('BOCODE', '1').strip() == '1' else '<'
    flux = np.frombuffer(raw[nhead:nhead + 4 * n], dtype=bo + 'f4').astype(float)
    sigma = float(hdr['WSTART']) + float(hdr['DELW']) * np.arange(n)   # cm-1 (vacuum)
    return sigma, flux, hdr

def vac_to_air(wvac):
    """Ciddor (1996)/IAU standard (as in PyAstronomy/astropy-specutils); wavelengths in A."""
    s2 = (1e4 / wvac) ** 2
    n = 1 + 0.0000834254 + 0.02406147 / (130 - s2) + 0.00015998 / (38.9 - s2)
    return wvac / n

def continuum(wave, flux, win_A=4.0, q=97, smooth_A=20.0):
    """Upper-envelope continuum: running high percentile in windows, then smoothed spline."""
    from scipy.interpolate import UnivariateSpline
    edges = np.arange(wave[0], wave[-1] + win_A, win_A)
    xc, yc = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (wave >= a) & (wave < b) & np.isfinite(flux)
        if m.sum() > 50:
            xc.append(np.median(wave[m])); yc.append(np.percentile(flux[m], q))
    xc, yc = np.array(xc), np.array(yc)
    # iterate: reject points far below a smooth fit (windows full of deep lines)
    keep = np.ones(len(xc), bool)
    for _ in range(5):
        sp = UnivariateSpline(xc[keep], yc[keep], k=3, s=keep.sum() * (np.median(yc) * 0.004) ** 2)
        r = yc / sp(xc)
        keep = r > 0.985
    return sp(wave)

def build(nso_path, out_h5, wmin=4990., wmax=6310.):
    sigma, flux, hdr = read_nso(nso_path)
    wvac = 1e8 / sigma
    o = np.argsort(wvac); wvac, flux = wvac[o], flux[o]
    m = (wvac > wmin) & (wvac < wmax)
    wvac, flux = wvac[m], flux[m]
    cont = continuum(wvac, flux)
    fn = np.clip(flux / cont, 0, 1.05)
    with h5py.File(out_h5, 'w') as h:
        h['wavelength'] = wvac
        h['wavelength_air'] = vac_to_air(wvac)
        h['flux'] = flux
        h['flux_normalized'] = fn
        h.attrs['source'] = nso_path
        h.attrs['ID'] = hdr.get('ID', '')
        h.attrs['RESOLUTN_cm-1'] = hdr.get('RESOLUTN', '')
    return wvac, fn, hdr
