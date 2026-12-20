#!/usr/bin/env python3
"""injfa_vetcache.py VETDIR CACHE KIC SPEC: put KIC's long-cadence FITS into the vetter's cache (vet_events.fetch of
the vetter tree VETDIR, the same download the vetter would do) and inject into them the transit export_tps.py injected
into the searched light curve (KR_INJ_LD; SPEC = its KR_INJ_SPEC_OUT line "P t0 depth dur mes b k u1 u2"), so the
vetter vets the light curve the search saw:
  PDCSAP_FLUX *= 1 - depth x shape                (PDC is crowding-corrected: the planet's own depth)
  SAP_FLUX    *= 1 - CROWDSAP x depth x shape     (the aperture also holds the neighbours' light)
Centroids are left unchanged (an isolated on-target planet; the crowded-photocentre shift is not modelled).
Files are rewritten in place in CACHE/<kic9>/ (the cache MANIFEST stays valid); delete the directory afterwards."""
import os, sys
import numpy as np
from astropy.io import fits

vetdir, cache, kic, specf = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
sys.path.insert(0, os.path.join(vetdir, 'tools', 'analysis'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
from vet_events import fetch, BKJD_TO_MJD  # noqa: E402
import inj_ld  # noqa: E402

P, t0, dep, dh, mes, b, k, u1, u2 = (float(x) for x in open(specf).read().split()[:9])
files = fetch(kic, cache)
n_in = 0
for f in files:
    with fits.open(f, mode='update') as h:
        d = h[1].data
        t = np.asarray(d['TIME'], float) + BKJD_TO_MJD
        s = np.nan_to_num(inj_ld.shape(t, P, t0, dh, b, k, u1, u2), nan=0.0)
        cw = h[1].header.get('CROWDSAP')
        try:
            c = float(cw)
            if not np.isfinite(c) or c <= 0:
                c = 1.0
        except (TypeError, ValueError):
            c = 1.0
        d['PDCSAP_FLUX'][:] = d['PDCSAP_FLUX'] * (1 - dep * 1e-6 * s)
        d['SAP_FLUX'][:] = d['SAP_FLUX'] * (1 - c * dep * 1e-6 * s)
        n_in += int((s > 0).sum())
        h.flush()
print(f'vetcache: {len(files)} files, {n_in} in-transit cadences injected')
