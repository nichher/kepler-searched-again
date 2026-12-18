"""vq7 summary: vetter v2.6 rows (held-out DR25, inverted false alarms, target planets) and offline verdict variants."""
import csv, glob, math, sys, collections, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import numpy as np
import vet_periodic_v261 as vp
OUT = sys.argv[1]
def wilson(k, n, z=1.96):
    if not n: return float('nan'), float('nan')
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h
truth = {}
for r in csv.DictReader(open('data/revet/heldout/heldout_all.csv')):
    truth[(int(r['kic']), round(float(r['period_d']), 6))] = (r['disposition'], r.get('koi', r.get('label', '')))
ovr = {r['koi']: r['new_disposition'] for r in csv.DictReader(open('data/revet/heldout/label_overrides.csv'))}
for k, (d, koi) in list(truth.items()):
    if koi in ovr: truth[k] = (ovr[koi], koi)
def num(r):
    o = {}
    for k, v in r.items():
        if k in ('kic', 'fails', 'warn', 'vet_cfg', 'pass'): continue
        try: o[k] = float(v) if v != '' else np.nan
        except ValueError: o[k] = v
    return o
def rescore(r, cuts):
    if r.get('fails') == 'no-data' or str(r.get('fails', '')).startswith('error'): return 0, r.get('fails')
    o = num(r); vp.verdict(o, 3, 7.0, dict(cuts)); return o['pass'], o['fails']
ho = {(int(r['kic']), round(float(r['period_d']), 6)): r for f in sorted(glob.glob(f'{OUT}/ho_v26/s*/metrics.csv')) for r in csv.DictReader(open(f))}
fa = [r for f in glob.glob(f'{OUT}/fa_v26/s*/metrics.csv') for r in csv.DictReader(open(f))]
tg = [r for f in glob.glob(f'{OUT}/tg_v26/metrics.csv') for r in csv.DictReader(open(f))]
for disp in ('CONFIRMED', 'FALSE POSITIVE'):
    keys = [k for k, d in truth.items() if d[0] == disp]
    got = [ho[k] for k in keys if k in ho]
    p = sum(r.get('pass') == '1' for r in got); lo, hi = wilson(p, len(keys))
    print(f'HO v261 {disp}: {p} pass of {len(keys)} ({len(got)} vetted) = {p / len(keys):.3f} [{lo:.3f}, {hi:.3f}]')
    fc = collections.Counter(x for r in got if r.get('pass') != '1' for x in str(r.get('fails', '')).split())
    print('   fails: ' + ', '.join(f'{k}={n}' for k, n in fc.most_common(14)))
k = sum(r.get('pass') == '1' for r in fa); lo, hi = wilson(k, 2235)
print(f'FA v261: {k} pass of 2235 ({len(fa)} rows) = {k / 2235:.4f} [{lo:.4f}, {hi:.4f}]')
VAR = [('v261 default (stored)', None), ('v261 re-scored default', {}), ('sec raw (v2.5)', {'sec_mode': 'raw'}),
       ('sec scaled (v2.4)', {'sec_mode': 'scaled'}), ('odd/even scaled (v2.4)', {'oe_mode': 'scaled'}),
       ('scan only (no half)', {'sec_half_cut': 1e9})] + [(f'gated half cut {h}', {'sec_half_cut': h}) for h in (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0)]
ss1 = {int(r['kepid']) for r in csv.DictReader(open('data/known/dr25_koi_fpflags.csv')) if r['koi_fpflag_ss'] == '1'}
koiss = {r['kepoi_name']: r['koi_fpflag_ss'] for r in csv.DictReader(open('data/known/dr25_koi_fpflags.csv'))}
for name, cuts in VAR:
    c = {}
    for disp in ('CONFIRMED', 'FALSE POSITIVE'):
        ks = [k for k, d in truth.items() if d[0] == disp and k in ho]
        c[disp] = sum((ho[k].get('pass') == '1') if cuts is None else rescore(ho[k], cuts)[0] for k in ks)
    nf = sum((r.get('pass') == '1') if cuts is None else rescore(r, cuts)[0] for r in fa)
    k1 = [((r.get('pass'), r.get('fails')) if cuts is None else rescore(r, cuts)) for r in tg if r['kic'] == '10714072']
    fpss = [k for k, d in truth.items() if d[0] == 'FALSE POSITIVE' and k in ho and koiss.get(d[1]) == '1']
    nss = sum((ho[k].get('pass') == '1') if cuts is None else rescore(ho[k], cuts)[0] for k in fpss)
    print(f'VARIANT {name:26s} [FP secondary-flag (ss=1) pass {nss}/{len(fpss)}] confirmed {c["CONFIRMED"]}/438 FP {c["FALSE POSITIVE"]}/590 FA {nf}/2235 Kepler-1541b {k1}')
# odd/even diagnostics: rows where the Welch p-value and |t| >= 3 disagree
for disp in ('CONFIRMED', 'FALSE POSITIVE'):
    n = collections.Counter()
    for k, d in truth.items():
        if d[0] != disp or k not in ho: continue
        r = ho[k]
        try: se, pe, dof = float(r['odd_even_sig_emp'] or 'nan'), float(r['odd_even_p_emp'] or 'nan'), float(r['odd_even_dof_emp'] or 'nan')
        except (KeyError, ValueError): continue
        if not np.isfinite(se): n['emp nan'] += 1; continue
        n[f't>=3:{se >= 3} p<cut:{pe < vp.OE_P_CUT}'] += 1
        if (se >= 3) != (pe < vp.OE_P_CUT):
            print(f'   OE {disp} {d[1]} {k}: emp {se} dof {dof} p {pe} n {r.get("odd_n")}+{r.get("even_n")} fails=[{r.get("fails")}]')
    print(f'OE {disp}: ' + ', '.join(f'{a}={b}' for a, b in sorted(n.items())))
for r in tg:
    print(f'TG v261 {r["kic"]} {r["period_d"]}: pass={r.get("pass")} fails=[{r.get("fails")}] warn=[{r.get("warn")}] sec_sig={r.get("sec_sig")} '
          f'scan={r.get("sec_sig_scan")} cut={r.get("sec_scan_cut")} half={r.get("sec_half_min")} scale={r.get("null_chi2red")} '
          f'oe_emp={r.get("odd_even_sig_emp")} oe_p={r.get("odd_even_p_emp")} dof={r.get("odd_even_dof_emp")}')

# v2.6.1: the half statistic (sec_half_min, empirical noise units) and the scan statistic, per group
def fv(r, k):
    try: return float(r.get(k, 'nan') or 'nan')
    except ValueError: return float('nan')
def gated(r): return fv(r, 'sec_sig') >= 5 and fv(r, 'sec_depth_ppm') > 0.03 * fv(r, 'depth_ppm')
G = {'HO confirmed': [ho[k] for k, d in truth.items() if d[0] == 'CONFIRMED' and k in ho],
     'HO FP (all)': [ho[k] for k, d in truth.items() if d[0] == 'FALSE POSITIVE' and k in ho],
     'HO FP ss=1 (certified secondary)': [ho[k] for k, d in truth.items() if d[0] == 'FALSE POSITIVE' and k in ho and koiss.get(d[1]) == '1'],
     'HO FP ss=0': [ho[k] for k, d in truth.items() if d[0] == 'FALSE POSITIVE' and k in ho and koiss.get(d[1]) != '1'],
     'inverted control': fa}
GRID = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0)
for stat in ('sec_half_min', 'sec_sig_scan'):
    for sub, sel in (('all rows', lambda r: True), ('raw sec_sig >= 5 and depth > 3 % (the rows the gate decides)', gated)):
        print(f'DIST {stat}, {sub}')
        for gname, rows in G.items():
            rr = [r for r in rows if sel(r)]; v = np.array([fv(r, stat) for r in rr]); fin = v[np.isfinite(v)]
            q = np.percentile(fin, [5, 25, 50, 75, 90, 95, 99, 100]) if fin.size else []
            print(f'   {gname:34s} n={len(rr):4d} nan={int((~np.isfinite(v)).sum()):3d} pcts(5/25/50/75/90/95/99/max)=' + ' '.join(f'{x:.2f}' for x in q)
                  + ' | frac >= ' + ' '.join(f'{c}:{(fin >= c).sum() / max(1, fin.size):.2f}' for c in GRID))
for r in tg:
    if r['kic'] == '10714072': print('DIST K1541b', 'half', r.get('sec_half_min'), 'scan', r.get('sec_sig_scan'), 'cut', r.get('sec_scan_cut'))
