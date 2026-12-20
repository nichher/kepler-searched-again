#!/usr/bin/env python3
"""Helpers for scripts/injfa_one.sh (one injection: search + vetter).
  injfa_rows.py match VETDIR CANDS.csv SPEC VETIN.csv : the candidate rows (batch_candidates.py, all detections not
      matching a DR25 TCE/KOI) whose ephemeris matches the injected one (kr_common.match: 'match' = period within 1 %
      and >= 75 % of the injected transits covered, or 'harmonic' = 1/3, 1/2, 2, 3 x the period). Robust matched rows
      go to VETIN.csv (with the vet_live.sh 'pass' column) for vet_periodic.py; prints their number.
  injfa_rows.py record VETDIR ID KIC DIR : one JSON line (stdout) with the injection, the search status and timing,
      kr_search's injmes line, every matched row and its vetter verdict, and the count of other detections."""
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


def matched(cands, s):
    t = dict(P=s['P'], E=s['t0'], dur=s['dur_h'])
    out = []
    for r in cands:
        d = dict(P=float(r['period_d']), E=float(r['epoch_mjd']), dur=float(r['duration_h']))
        m = kc.match(t, d)
        if m in ('match', 'harmonic'):
            out.append((m, r))
    return out


if mode == 'match':
    cands = list(csv.DictReader(open(sys.argv[3])))
    s = spec(sys.argv[4])
    rows = [r for m, r in matched(cands, s) if r['robust'] == '1'] if s else []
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
if os.path.exists(cf) and rec['spec']:
    cands = list(csv.DictReader(open(cf)))
    rec['n_cands'] = len(cands); rec['n_robust'] = sum(r['robust'] == '1' for r in cands)
    vet = {}
    vf = os.path.join(d, 'vet', 'metrics.csv')
    if os.path.exists(vf):
        for v in csv.DictReader(open(vf)):
            vet[(v.get('kic'), round(float(v.get('period_d') or 'nan'), 4))] = v
    for m, r in matched(cands, rec['spec']):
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
