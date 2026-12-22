"""Co-add consecutive same-night exposures of one star (same PypeIt calibrations, so identical
pixel grid). CPS takes bright standards as 3 back-to-back exposures; summing them before the
pyodine fit triples S/N per fit at the cost of one fit. Exposures are grouped when they are
within `max_gap_min` minutes of each other. JD is the flux-weighted mean mid-time; BVC is
recomputed at that time by pyodine's barycorrpy step later (header BVC = flux-weighted mean)."""
import os, numpy as np
from astropy.io import fits


def groups(files, max_gap_min=30.0):
    info = sorted((fits.getheader(f)['JDMID'], f) for f in files)
    out, cur = [], []
    for jd, f in info:
        if cur and (jd - cur[-1][0]) * 1440 > max_gap_min:
            out.append(cur); cur = []
        cur.append((jd, f))
    if cur:
        out.append(cur)
    return [[f for _, f in g] for g in out]


def coadd(files, out_file):
    D, H, W = [], [], []
    for f in files:
        with fits.open(f) as h:
            D.append(h[0].data.astype(float)); H.append(h[0].header.copy())
    D = np.array(D)
    # (review fix: plain sums, so a pixel missing (NaN) in one exposure stays NaN and is
    #  flagged by the loader, instead of becoming a spurious 1/N-deep absorption feature)
    flux = np.sum(D[:, 0], axis=0)
    err = np.sqrt(np.sum(D[:, 1] ** 2, axis=0))
    cont = np.sum(D[:, 2], axis=0)
    wave = D[0, 3]
    w = np.array([np.nanmedian(d[0]) for d in D])
    hdr = H[0]
    hdr['JDMID'] = float(np.sum(w * np.array([h['JDMID'] for h in H])) / w.sum())
    hdr['BVC'] = float(np.sum(w * np.array([h['BVC'] for h in H])) / w.sum())
    hdr['EXPTIME'] = float(sum(h['EXPTIME'] for h in H))
    hdr['NCOADD'] = len(files)
    for i, h in enumerate(H):
        hdr[f'COADD{i}'] = h['RAWFILE']
    fits.PrimaryHDU(np.array([flux, err, cont, wave]), header=hdr).writeto(out_file, overwrite=True)
    return out_file
