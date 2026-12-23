"""The iodine reference spectrum: scan of the Keck cell at the McMath-Pierce FTS (NSO/Kitt Peak), 17 March 1993, 50 C, from NSO's public archive."""
import hashlib, os
import numpy as np

URL = 'https://nispdata.nso.edu/ftp/FTS_cdrom/FTS33/930317R0.003'
SHA256 = 'd254de1d1dc4a5301f32cb9cce3c15ddb340acc5d6c0afbbe895583ad068ba1a'


def convert(raw, wmin=4990., wmax=6310.):
    """FTS file (header cards, then float32 on a wavenumber grid) -> air wavelength (A), transmission with the continuum at 1."""
    from scipy.interpolate import UnivariateSpline
    h = {}; i = 0
    while True:
        c = raw[i:i + 80].decode('ascii', 'replace'); i += 80; k = c[:8].strip()
        if k == 'END': break
        if '=' in c[:10]: h[k] = c[10:].split('/')[0].strip().strip("'").strip()
    a = int(np.ceil(i / 2880) * 2880); n = int(h['NAXIS1']); f = np.frombuffer(raw[a:a + 4 * n], ('>' if h.get('BOCODE', '1').strip() == '1' else '<') + 'f4').astype(float); w = 1e8 / (float(h['WSTART']) + float(h['DELW']) * np.arange(n))
    o = np.argsort(w); w, f = w[o], f[o]; m = (w > wmin) & (w < wmax); w, f = w[m], f[m]; e = np.arange(w[0], w[-1] + 4, 4.); x, y = [], []
    for a, b in zip(e[:-1], e[1:]):
        m = (w >= a) & (w < b) & np.isfinite(f)
        if m.sum() > 50: x.append(np.median(w[m])); y.append(np.percentile(f[m], 97))
    x, y = np.array(x), np.array(y); keep = np.ones(len(x), bool)
    for _ in range(5): s = UnivariateSpline(x[keep], y[keep], k=3, s=keep.sum() * (np.median(y) * 0.004) ** 2); keep = y / s(x) > 0.985
    s2 = (1e4 / w) ** 2; return w / (1 + 0.0000834254 + 0.02406147 / (130 - s2) + 0.00015998 / (38.9 - s2)), np.clip(f / s(w), 0, 1.05)


def fetch(path, archive):
    raw = archive._get(URL, timeout=600); d = hashlib.sha256(raw).hexdigest()
    if SHA256 and d != SHA256: raise archive.ArchiveError('the iodine reference spectrum at NSO has changed (checksum differs)')
    w, f = convert(raw); np.savez(path + '.tmp.npz', wave=w, flux=f, sha256=d, url=URL); os.replace(path + '.tmp.npz', path)
