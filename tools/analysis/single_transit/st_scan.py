"""Catalogue-wide single/double-transit scan for one shard (free GitHub runner).

For each KIC: fetch the long-cadence light curve with engineering columns (fetch2.fetch_one, in memory),
find the top events of the real and of the flipped light curve (known signals and shared-glitch intervals
masked) and compute st_feat features for every event with SES >= 5 (real and flipped alike, so the control is built the same way). Nothing per star is
printed; the output file is encrypted by the workflow. Scoring with the classifier and the cross-star
'nshare' feature are computed offline on the decrypted, merged tables.
Usage: st_scan.py KICLIST SHARD NSHARDS KNOWN.csv GLITCH.csv STARS.csv OUT.jsonl [workers]
"""
import csv
import json
import math
import os
import sys
import tempfile
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_search as S  # noqa: E402
import st_feat as F  # noqa: E402
import fetch2  # noqa: E402

G = {}


def _init(known, glitch, stars):
    G['known'] = S.load_known(known)
    G['gl'] = S.load_glitches(glitch)
    G['kmag'] = {}
    with open(stars) as f:
        for r in csv.DictReader(f):
            try:
                G['kmag'][int(r['kic'])] = float(r['kepmag'])
            except (ValueError, TypeError):
                pass


def job(kic):
    try:
        z = fetch2.fetch_one(kic)
    except Exception:
        return kic, 'fetch_error', []
    if z is None:
        return kic, 'none', []
    fd, p = tempfile.mkstemp(suffix='.npz')
    os.close(fd)
    try:
        np.savez(p, **z)
        g = F.raw_grid(p)
        sig = G['known'].get(kic, ())
        out = []
        for kind, inv in (('real', False), ('flip', True)):
            tg, r, ev = F.star_events(p, sig, G['gl'], invert=inv, nmax=None)
            rows = []
            for e in ev:
                if e['edge'] or e['ses'] < 5:
                    continue
                f = F.event_features(e, ev, tg, r, g, None, G['kmag'].get(kic, np.nan))
                if inv and np.isfinite(f.get('sap_pdc', np.nan)):
                    f['sap_pdc'] = -f['sap_pdc']   # raw SAP grid is not flipped: same sign convention as real rows
                row = dict(kic=kic, kind=kind, t=e['t'])
                row.update({k: (None if (isinstance(v, float) and not math.isfinite(v)) else v) for k, v in f.items()})
                rows.append(row)
            out += rows
        if out:   # data segments for the TTV-link period test (st_ttv.py)
            import st_ttv
            ok = np.isfinite(z['time']) & np.isfinite(z['pdc']) & (z['qual'] == 0)
            out.append(dict(kic=kic, kind='cov', seg=st_ttv.segments(z['time'][ok])))
        return kic, 'ok', out
    except Exception as e:
        return kic, f'error {type(e).__name__}', []
    finally:
        os.remove(p)


def main():
    kicf, shard, nsh, known, glitch, stars, outp = sys.argv[1:8]
    workers = int(sys.argv[8]) if len(sys.argv) > 8 else 4
    shard, nsh = int(shard), int(nsh)
    kics = [int(x) for x in open(kicf).read().split()]
    kics = kics[shard::nsh]
    done = set()
    if os.path.exists(outp + '.done'):
        done = {int(x) for x in open(outp + '.done').read().split()}
    todo = [k for k in kics if k not in done]
    stat = {}
    with Pool(workers, _init, (known, glitch, stars)) as pool, open(outp, 'a') as fo, \
            open(outp + '.done', 'a') as fd:
        for i, (kic, st, rows) in enumerate(pool.imap_unordered(job, todo, chunksize=2)):
            stat[st.split()[0]] = stat.get(st.split()[0], 0) + 1
            for r in rows:
                fo.write(json.dumps(r) + '\n')
            fd.write(f'{kic}\n')
            if i % 200 == 0:
                fo.flush()
                fd.flush()
                print(i, len(todo), stat, flush=True)
    print('final', stat, flush=True)


if __name__ == '__main__':
    main()
