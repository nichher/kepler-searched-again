#!/usr/bin/env python3
"""Make the light curve a false-alarm pass searched, for vetting (docs/bigrun_plan.md).

The big run downloads each KBonus source once (scripts/bigrun_star.sh) and its flipped / scrambled passes transform
that light curve inside tools/export_tps.py. Vetting a flipped or scrambled detection on the REAL light curve is
the bug found on 2026-12-16 (docs/background_stars.md 5c). This writes the transformed quarters into a vetter cache
directory (layout of tools/analysis/vet_events.fetch: <pid09>/kplr<pid09>-qNN_llc.fits + MANIFEST), from the cached
real quarters, with the same transformation as the search:
  invert   PDCSAP_FLUX and SAP_FLUX reflected about each quarter's segment median
           (tools/kbonus/kbonus_to_llc.reflect_quarter, identical to export_tps.py KR_INVERT)
  scramble season-preserving year scramble (tools/season_scramble.dest_quarter): each observed quarter's slot
           receives, cadence by cadence in order, the data of quarter dest_quarter(q) (truncated / NaN-padded),
           NaN when that quarter was not observed; timestamps and quarter labels stay (export_tps.py KR_SCRAMBLE)
  normal   copy
Usage: cache_variant.py SRC_CACHE_DIR(<pid09>) DST_ROOT MODE"""
import glob, os, re, shutil, sys

import numpy as np
from astropy.io import fits

TOOLS = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # copy of bigrun-vet tools/bigrun/cache_variant.py
sys.path.insert(0, TOOLS); sys.path.insert(0, os.path.join(TOOLS, 'kbonus'))
from season_scramble import dest_quarter  # noqa: E402
from kbonus_to_llc import reflect_quarter  # noqa: E402

COLS = ('PDCSAP_FLUX', 'PDCSAP_FLUX_ERR', 'SAP_FLUX', 'SAP_FLUX_ERR', 'SAP_QUALITY', 'MOM_CENTR1', 'MOM_CENTR2')


def main():
    src, root, mode = sys.argv[1], sys.argv[2], sys.argv[3]
    if mode not in ('normal', 'invert', 'scramble'):
        sys.exit(f'cache_variant: bad mode {mode}')
    pid9 = os.path.basename(os.path.normpath(src))
    dst = os.path.join(root, pid9)
    os.makedirs(dst, exist_ok=True)
    files = sorted(glob.glob(os.path.join(src, '*_llc.fits')))
    if not files:
        sys.exit('cache_variant: no cached quarters')
    q_of = {f: int(re.search(r'-q(\d+)_llc', f).group(1)) for f in files}
    data = {}
    for f in files:
        with fits.open(f, memmap=False) as h:
            data[q_of[f]] = {c: np.array(h[1].data[c]) for c in COLS if c in h[1].columns.names}
    names = []
    for f in files:
        q = q_of[f]
        with fits.open(f, memmap=False) as h:
            d = h[1].data
            n = len(d)
            for c in COLS:
                if c not in d.columns.names:
                    continue
                if mode == 'invert' and c in ('PDCSAP_FLUX', 'SAP_FLUX'):
                    v = np.asarray(d[c], float)
                    v = np.where(np.isfinite(v) & (v > 0), v, np.nan)
                    d[c][:] = reflect_quarter(v)
                elif mode == 'scramble' and 1 <= q <= 16:
                    qs = dest_quarter(q)
                    new = np.zeros(n, d[c].dtype) if c == 'SAP_QUALITY' else np.full(n, np.nan, d[c].dtype)
                    if qs in data and c in data[qs]:
                        m = min(n, len(data[qs][c]))
                        new[:m] = data[qs][c][:m]
                    d[c][:] = new
            name = os.path.basename(f)
            h.writeto(os.path.join(dst, name + '.tmp'), overwrite=True)
            os.replace(os.path.join(dst, name + '.tmp'), os.path.join(dst, name))
            names.append(name)
    with open(os.path.join(dst, 'MANIFEST'), 'w') as fh:
        fh.write('\n'.join(names) + '\n')
    with open(os.path.join(dst, 'KBMODE'), 'w') as fh:
        fh.write(mode + '\n')


if __name__ == '__main__':
    main()
