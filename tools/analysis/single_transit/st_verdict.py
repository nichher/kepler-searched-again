"""Verdict table from st_vet output. SPSD veto: hard veto when a cadence flagged 1024 (SPSD, Kepler Archive Manual Table 2-3
bit 11) lies in the ingress or egress window, or no egress (flux 1-3 d after the event still > 50% of the depth below the
pre-event level); a 128 (cosmic ray) flag in an edge window only down-weights (weight 0.5, no veto). Applied when st_vet gave its fields.
 Usage: st_verdict.py VET.json LIT.json OUT.json"""
import json, sys
v = json.load(open(sys.argv[1])); lit = {int(k): x for k, x in json.load(open(sys.argv[2])).items()}
import numpy as np
NM = float(np.median([e['n_scored_events_same_time'] for c in v for e in c.get('events', [])]))
out = []
for c in v:
    for e in c.get('events', []):
        s = e['shape']; why = []
        if not s or s.get('snr', 0) < 6: why.append('weak/no shape fit')
        elif s['tau_frac'] > 0.3: why.append('V-shaped')
        pm = e.get('p_min_d')
        if pm is not None and pm > 2500: why.append('duration too long for density (p_min %d d)' % pm)
        sd = e.get('sap_depth_ppm')
        if sd is None or not (0.5 * e['depth_ppm'] <= sd <= 2.0 * e['depth_ppm']): why.append('SAP/PDC depth mismatch')
        if any(e.get(k) is not None and abs(e[k]) >= 4 for k in ('c1_z', 'c2_z', 'p1_z', 'p2_z', 'bkg_z')): why.append('centroid/pos/bkg')
        if e['n_scored_events_same_time'] > 2 * NM: why.append('same-time events on other stars')
        if e['momentum_dump_in_event']: why.append('momentum dump in event')
        if e['flag_in_event'] > 8: why.append('flagged cadences in event')
        if e['dist_gap_d'] < 1.0: why.append('near gap')
        if e.get('spsd_edge'): why.append('SPSD flag (bit 1024) in ingress/egress window')
        if e.get('noegress_frac') is not None and e['noegress_frac'] > 0.5: why.append('no egress (step, flux not recovered 1-3 d after)')
        out.append(dict(kic=c['kic'], kind=c['kind'], t=e['t'], score=e['score'], depth_ppm=e['depth_ppm'], dur_h=e['dur_h'], snr=s.get('snr'),
                        kepmag=c.get('kepmag'), p_min_d=pm, fail=why, lit=lit.get(c['kic'], []), passes=not why, weight=(0.5 if e.get('cr128_edge') else 1.0), cr128_edge=e.get('cr128_edge')))
json.dump(out, open(sys.argv[3], 'w'), indent=1)
n = len(out); p = sum(o['passes'] for o in out)
print('events', n, 'pass all', p, 'of which in literature', sum(o['passes'] and bool(o['lit']) for o in out))
print('pass with 128 down-weight (weight 0.5):', sum(o['passes'] and o['weight'] < 1 for o in out), '; sum of pass weights', round(sum(o['weight'] for o in out if o['passes']), 1))
import collections
print(collections.Counter(w for o in out for w in o['fail']).most_common())
