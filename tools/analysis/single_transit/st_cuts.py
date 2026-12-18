"""Apply the same automatic vetting cuts to real and flipped candidate lists (st_score.py output).
Writes SCOREDIR/keep_{real,flip}_THR.json. Stars in EXCLUDE.txt (optional) are dropped from both lists; st_score.py
already leaves its training stars out (or scores them out of fold with --oof), so no list is needed for that.
Usage: st_cuts.py SCOREDIR THR [EXCLUDE.txt]"""
import json, sys, os
import numpy as np


def cuts(nmed):
    """The automatic cuts (name, test on a scored event row); nmed = median nshare_scan of the scored events."""
    return [
        ('nshare<=2xmed', lambda r: (r.get('nshare_scan') or 0) <= 2.0 * nmed),
        ('cen_z<5', lambda r: (r.get('cen_z') is None) or r['cen_z'] < 5),
        ('pos_z<5', lambda r: (r.get('pos_z') is None) or r['pos_z'] < 5),
        ('bkg_z<5', lambda r: (r.get('bkg_z') is None) or r['bkg_z'] < 5),
        ('sap_pdc 0.5-2', lambda r: r.get('sap_pdc') is not None and 0.5 <= r['sap_pdc'] <= 2.0),
        ('step_z<4', lambda r: (r.get('step_z') is None) or r['step_z'] < 4),
        ('gap_d>1', lambda r: (r.get('gap_d') is None) or r['gap_d'] > 1.0),
        ('uv_ratio<1.6', lambda r: r.get('uv_ratio') is None or r['uv_ratio'] < 1.6),
    ]


def main():
    d, thr = sys.argv[1], sys.argv[2]
    sc = {}
    for l in open(os.path.join(d, 'scored.jsonl')):
        r = json.loads(l); sc[(r['kic'], r['kind'], round(r['t'], 4))] = r
    trk = set()
    if len(sys.argv) > 3:
        trk = {int(x) for x in open(sys.argv[3]).read().split()}
    NMED = float(np.median([r['nshare_scan'] for r in sc.values() if r.get('nshare_scan') is not None]))
    print('nshare median', NMED)
    CUTS = cuts(NMED)
    for kind in ('real', 'flip'):
        cand = json.load(open(os.path.join(d, f'cand_{kind}_{thr}.json')))
        cand = [c for c in cand if c['kic'] not in trk]
        rows = []
        for c in cand:
            for t in c['t']:
                rows.append((c, sc.get((c['kic'], kind, round(t, 4)))))
        print(kind, 'cand', len(cand), 'rows found', sum(1 for _, r in rows if r))
        for name, f in CUTS:
            k = sum(1 for _, r in rows if r and f(r))
            print('  %-18s keep %d' % (name, k))
        allk = sum(1 for _, r in rows if r and all(f(r) for _, f in CUTS))
        print('  ALL', allk)
    # write the survivors (candidate kept when all its event rows pass every cut)
    for kind in ('real', 'flip'):
        cand = json.load(open(os.path.join(d, f'cand_{kind}_{thr}.json')))
        out = []
        for c in cand:
            if c['kic'] in trk:
                continue
            rs = [sc.get((c['kic'], kind, round(t, 4))) for t in c['t']]
            if rs and all(r and all(f(r) for _, f in CUTS) for r in rs):
                out.append(c)
        json.dump(out, open(os.path.join(d, f'keep_{kind}_{thr}.json'), 'w'))
        print(kind, 'kept', len(out))
    json.dump(dict(nshare_median=NMED), open(os.path.join(d, 'cuts_info.json'), 'w'))


if __name__ == '__main__':
    main()
