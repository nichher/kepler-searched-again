"""Host / target matching that cannot silently follow a brighter neighbour (MAI-2 job 19 finding 2).

The pilot (ts/an43.py lc_for) took the BRIGHTEST source within 1 arcsec of the KOI position. In a crowded or
high-resolution image a brighter neighbour 0.5-1 arcsec away then wins and its light curve is attributed to the
KOI. Here the match is the NEAREST source within `rad`; if an expected magnitude is known, only sources within
`dmag_tol` of it qualify. The result also says whether the match is ambiguous: another source almost as close
(within `amb_dsep` arcsec of the chosen separation) that is not much fainter (within `amb_dmag` mag), in
which case callers should not use the match without a pixel-level check.
"""
import numpy as np


def match_host(ra0, dec0, ra, dec, mag=None, exp_mag=None, rad=1.0, dmag_tol=1.5, amb_dsep=0.15, amb_dmag=1.0):
    """Returns dict(index or None, sep (arcsec), ambiguous, n_within, reason)."""
    ra, dec = np.asarray(ra, float), np.asarray(dec, float)
    sep = np.hypot((ra - ra0) * np.cos(np.radians(dec0)), dec - dec0) * 3600
    within = np.nonzero(sep < rad)[0]
    out = dict(index=None, sep=None, ambiguous=False, n_within=int(len(within)), reason='')
    if not len(within):
        out['reason'] = 'none within radius'
        return out
    cand = within
    if exp_mag is not None and mag is not None:
        mag = np.asarray(mag, float)
        cand = within[np.abs(mag[within] - exp_mag) <= dmag_tol]
        if not len(cand):
            out['reason'] = 'no source with the expected magnitude'
            return out
    k = cand[np.argmin(sep[cand])]
    out.update(index=int(k), sep=float(sep[k]))
    if mag is not None:
        mag = np.asarray(mag, float)
        rivals = [j for j in within if j != k and sep[j] - sep[k] < amb_dsep and mag[j] < mag[k] + amb_dmag]
    else:
        rivals = [j for j in within if j != k and sep[j] - sep[k] < amb_dsep]
    if rivals:
        out['ambiguous'] = True
        out['reason'] = f'{len(rivals)} comparable source(s) within {amb_dsep} arcsec of the match separation'
    return out
