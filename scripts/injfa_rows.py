#!/usr/bin/env python3
"""Helpers for scripts/injfa_one.sh (one injection: search + vetter).
  injfa_rows.py span VETDIR KIC : "first last" (MJD) of the star's data, from the archive's file list. Coverage is measured
      over it: over the whole mission a correct detection on a star with few quarters was scored as wrong (2026-12-23).
      Read from DIR/span.txt by 'match' (next to SPEC) and 'record'; no span file = whole mission, recorded as "span": null.
  injfa_rows.py match VETDIR CANDS.csv SPEC VETIN.csv : the candidate rows (batch_candidates.py, all detections not
      matching a DR25 TCE/KOI) whose ephemeris matches the injected one (kr_common.match: 'match' = period within 1 %
      and >= 75 % of the injected transits covered, or 'harmonic' = 1/3, 1/2, 2, 3 x the period). Robust matched rows
      go to VETIN.csv (with the vet_live.sh 'pass' column) for vet_periodic.py; prints their number.
  injfa_rows.py record VETDIR ID KIC DIR : one JSON line (stdout) with the injection, the search status and timing,
      kr_search's injmes line, every matched row and its vetter verdict, and "dets": EVERY detection of the search
      (pass, period, epoch, duration, MES, events, robust), matching or not, with its class over the star's data (match) and
      over the whole mission (match_mission). "dets": null = no detection list (search failed), [] = nothing detected."""
import csv, json, math, os, sys

mode, vetdir = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(vetdir, 'tools', 'analysis'))
import kr_common as kc  # noqa: E402

SPEC_KEYS = ('P', 't0', 'depth_ppm', 'dur_h', 'mes_target', 'b', 'k', 'u1', 'u2')


def spec(path):
    try:
        v = open(path).read().split()
        return {k: float(x) for k, x in zip(SPEC_KEYS, v)}
    except (OSError, ValueError):
        return None


# file-name stamp of a long-cadence quarter -> first and last day with data (BKJD); as kr_common.QUARTER_DAYS (vetter v2.6.5).
# Kept here too because the pinned vetter tree (765cb1a4) does not have it; tests/py/test_injfa_rows.py compares the two.
QUARTER_DAYS = {'2009131105131': (120.5, 130.3), '2009166043257': (131.5, 165.0), '2009259160929': (169.8, 258.5),
                '2009350155506': (260.2, 349.5), '2010009091648': (352.4, 372.0), '2010078095331': (352.4, 442.2),
                '2010174085026': (443.5, 538.2), '2010265121752': (539.5, 629.3), '2010355172524': (630.2, 719.5),
                '2011073133259': (735.4, 802.3), '2011177032512': (808.5, 905.9), '2011271113734': (906.8, 1000.3),
                '2012004120508': (1001.2, 1098.3), '2012088054726': (1099.4, 1182.0), '2012179063303': (1182.8, 1273.1),
                '2012277125453': (1274.1, 1371.3), '2013011073258': (1373.5, 1471.1), '2013098041711': (1472.1, 1558.0),
                '2013131215648': (1559.2, 1591.0)}


def star_span(names):
    q = [QUARTER_DAYS[s] for s in QUARTER_DAYS if any(s in n for n in names)]
    return (min(a for a, _ in q) + kc.BKJD_TO_MJD, max(b for _, b in q) + kc.BKJD_TO_MJD) if q else None


def read_span(path):
    try:
        a, b = (float(x) for x in open(path).read().split())
        return (a, b) if a < b else None
    except (OSError, ValueError):
        return None


def match(t, d, span):
    """kr_common.match with the coverage over span (None: the whole mission), for vetter trees with or without its span option"""
    keep = kc.SPAN
    try:
        kc.SPAN = span or keep
        return kc.match(t, d)
    finally:
        kc.SPAN = keep


def matched(cands, s, span):
    t = dict(P=s['P'], E=s['t0'], dur=s['dur_h'])
    out = []
    for r in cands:
        d = dict(P=float(r['period_d']), E=float(r['epoch_mjd']), dur=float(r['duration_h']))
        m = match(t, d, span)
        if m in ('match', 'harmonic'):
            out.append((m, r))
    return out


if mode == 'span':
    import re
    import vet_events as ve
    kp = f'{int(sys.argv[3]):09d}'
    xml = ve._get(f'{ve.S3}/?list-type=2&prefix=kepler/public/lightcurves/{kp[:4]}/{kp}/').decode()
    sp = star_span(re.findall(rf'kplr{kp}-\d+_llc\.fits', xml))
    if sp is None:
        sys.exit('no quarter recognised in the file list')
    print('%.2f %.2f' % sp)
    sys.exit(0)

if mode == 'match':
    cands = list(csv.DictReader(open(sys.argv[3])))
    s = spec(sys.argv[4])
    rows = [r for m, r in matched(cands, s, read_span(os.path.join(os.path.dirname(sys.argv[4]), 'span.txt'))) if r['robust'] == '1'] if s else []
    if rows:
        keys = list(rows[0].keys()) + ['pass']
        with open(sys.argv[5], 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
            for r in rows:
                w.writerow(dict(r, **{'pass': r['pass_']}))
    print(len(rows))
    sys.exit(0)

# record
iid, kic, d = sys.argv[3], int(sys.argv[4]), sys.argv[5]
rec = dict(id=iid, kic=kic, spec=spec(os.path.join(d, 'spec.txt')))
res = os.path.join(d, 'run', 'p_real', 'stars', f'{kic}.txt')
summ = os.path.join(d, 'run', 'stars', f'{kic}.txt')
rec['status'] = None
if os.path.exists(res):
    lines = open(res).read().splitlines()
    rec['status'] = lines[0][:300] if lines else ''
    rec['injmes'] = [l for l in lines if l.startswith('injmes ')]
    rec['star'] = next((l for l in lines if l.startswith('star ')), None)
    rec['n_tce_lines'] = sum(l.startswith('tce ') for l in lines)
if os.path.exists(summ):
    rec['timing'] = next((l for l in open(summ).read().splitlines() if l.startswith('timing ')), None)
cf = os.path.join(d, 'cands.csv')
rec['rows'] = []
span = read_span(os.path.join(d, 'span.txt')); rec['span'] = span
rec['dets'] = None
if os.path.exists(os.path.join(d, 'un', 'status.txt')) and rec['spec']:
    t = dict(P=rec['spec']['P'], E=rec['spec']['t0'], dur=rec['spec']['dur_h'])
    st, ln = kc.read_results([os.path.join(d, 'un')])
    if kic in st and st[kic][0] == 'ok':
        rec['dets'] = [dict(pass_=x['ps'], P=x['P'], E=x['E'], dur=x['dur'], mes=x['mes'], events=x['nev'], mes_wo=x['mes_wo'],
                            mes_unmasked=x['mes_unmasked'],
                            robust=int(x['nev'] >= 3 and x['mes_wo'] >= 7.1 and (math.isnan(x['mes_unmasked']) or x['mes_unmasked'] >= 7.1)),
                            match=match(t, x, span), match_mission=match(t, x, None))
                       for x in kc.passes(ln.get(kic, []), 6) if x['det']]
if os.path.exists(cf) and rec['spec']:
    cands = list(csv.DictReader(open(cf)))
    rec['n_cands'] = len(cands); rec['n_robust'] = sum(r['robust'] == '1' for r in cands)
    vet = {}
    vf = os.path.join(d, 'vet', 'metrics.csv')
    if os.path.exists(vf):
        for v in csv.DictReader(open(vf)):
            vet[(v.get('kic'), round(float(v.get('period_d') or 'nan'), 4))] = v
    for m, r in matched(cands, rec['spec'], span):
        row = dict(match=m, pass_=int(r['pass_']), P=float(r['period_d']), E=float(r['epoch_mjd']), dur=float(r['duration_h']),
                   mes=float(r['mes']), events=int(r['events']), mes_wo=float(r['mes_without_max']),
                   mes_unmasked=float(r['mes_unmasked']) if r['mes_unmasked'] not in ('', 'nan') else math.nan,
                   robust=int(r['robust']), star_has_dr25=int(r['star_has_dr25']))
        v = vet.get((str(kic), round(float(r['period_d']), 4)))
        if v is None and row['robust']:
            v = next((x for x in vet.values() if abs(float(x.get('period_d') or 'nan') - row['P']) < 1e-3), None)
        if v is not None:
            row['vet_pass'] = int(v.get('pass') or 0)
            row['vet_fails'] = v.get('fails', '')
            row['vet_warn'] = v.get('warn', '')
            for k in ('snr', 'snr_clip', 'depth_ppm', 'n_tr', 'dens_status', 'vet_cfg'):
                if k in v:
                    row['vet_' + k] = v[k]
        rec['rows'].append(row)
vf = os.path.join(d, 'vet', 'metrics.csv')
if os.path.exists(vf):
    keep = ('kic', 'period_d', 'duration_h', 'mes', 'pass', 'fails', 'warn', 'snr', 'snr_clip', 'depth_ppm', 'n_tr', 'dens_status', 'vet_cfg')
    rec['vet'] = [{k: v.get(k) for k in keep} for v in csv.DictReader(open(vf))]
rec['fast'] = os.environ.get('INJFA_FAST', '0') == '1'
log = os.path.join(d, 'err.txt')
if os.path.exists(log):
    rec['err'] = open(log).read()[-400:]
print(json.dumps(rec, default=lambda x: None if isinstance(x, float) and math.isnan(x) else x))
