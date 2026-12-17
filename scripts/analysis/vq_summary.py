"""Vetter queue V05 evaluation summary: held-out DR25 and inverted false alarms, v2.4 (nasa-gpu) vs v2.5 (vetter-queue)."""
import csv, glob, math, sys, collections
OUT = sys.argv[1]
def wilson(k, n, z=1.96):
    if not n: return float('nan'), float('nan')
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h
truth = {}
for r in csv.DictReader(open('data/revet/heldout/heldout_all.csv')):
    truth[(int(r['kic']), round(float(r['period_d']), 6))] = (r['disposition'], r.get('koi', r.get('label', '')))
res = {}
for v in ('v24', 'v25'):
    rows = [r for f in sorted(glob.glob(f'{OUT}/ho_{v}/s*/metrics.csv')) for r in csv.DictReader(open(f))]
    res[v] = {(int(r['kic']), round(float(r['period_d']), 6)): r for r in rows}
    for disp in ('CONFIRMED', 'FALSE POSITIVE'):
        keys = [k for k, d in truth.items() if d[0] == disp]
        got = [res[v][k] for k in keys if k in res[v]]
        p = sum(r.get('pass') == '1' for r in got); lo, hi = wilson(p, len(keys))
        print(f'HO {v} {disp}: {p} pass of {len(keys)} ({len(got)} vetted) = {p / len(keys):.3f} [{lo:.3f}, {hi:.3f}]')
        fc = collections.Counter(x for r in got if r.get('pass') != '1' for x in str(r.get('fails', '')).split())
        print(f'   fails: ' + ', '.join(f'{k}={n}' for k, n in fc.most_common(12)))
        wc = collections.Counter(x for r in got if r.get('pass') == '1' for x in str(r.get('warn', '')).split())
        print(f'   new warns on passes: secondary-occultation={wc["secondary-occultation"]} inconsistent-depths-ttv={wc["inconsistent-depths-ttv"]}')
for disp in ('CONFIRMED', 'FALSE POSITIVE'):
    keys = [k for k, d in truth.items() if d[0] == disp and k in res['v24'] and k in res['v25']]
    for k in keys:
        a, b = res['v24'][k], res['v25'][k]
        if (a.get('pass') == '1') != (b.get('pass') == '1'):
            print(f'HO {disp} change {k[0]} {k[1]} {truth[k][1]}: v24 {a.get("pass")} [{a.get("fails")}] -> v25 {b.get("pass")} '
                  f'[{b.get("fails")}] warn={b.get("warn")} sec_phase={b.get("sec_phase")} occ={b.get("occ_max_frac")} '
                  f'ttv_p={b.get("chi2_p_ttv")} coh={b.get("ttv_coh_p")} rms={b.get("ttv_rms_min")}')
TARGETS = {11904151: 'Kepler-10', 5383248: 'Kepler-96', 11807274: 'Kepler-50', 7434875: 'Kepler-247', 8494142: 'Kepler-145',
           10937029: 'Kepler-553', 4735826: 'K03184', 6021193: 'K02148'}
for k in sorted(res['v25']):
    if k[0] in TARGETS:
        a, b = res['v24'].get(k, {}), res['v25'][k]
        print(f'TARGET {TARGETS[k[0]]} {k}: v24 pass={a.get("pass")} [{a.get("fails")}] v25 pass={b.get("pass")} [{b.get("fails")}] '
              f'warn={b.get("warn")} chi2_p_clip={b.get("chi2_p_clip")} ttv_p={b.get("chi2_p_ttv")} coh={b.get("ttv_coh_p")} '
              f'rms={b.get("ttv_rms_min")} sec_sig={b.get("sec_sig")} sec_ppm={b.get("sec_depth_ppm")} sec_phase={b.get("sec_phase")} '
              f'depth={b.get("depth_ppm")} occ={b.get("occ_max_frac")}')
fa = {}
for v in ('v24', 'v25'):
    rows = [r for f in glob.glob(f'{OUT}/fa_{v}/s*/metrics.csv') for r in csv.DictReader(open(f))]
    fa[v] = {(r['kic'], r['period_d']): r for r in rows}
    k = sum(r.get('pass') == '1' for r in rows); lo, hi = wilson(k, 2235)
    print(f'FA {v}: {k} pass of 2235 ({len(rows)} rows) = {k / 2235:.4f} [{lo:.4f}, {hi:.4f}]')
for k in fa['v25']:
    a, b = fa['v24'].get(k, {}), fa['v25'][k]
    if (a.get('pass') == '1') != (b.get('pass') == '1'):
        print(f'FA change {k}: v24 {a.get("pass")} [{a.get("fails")}] -> v25 {b.get("pass")} [{b.get("fails")}] warn={b.get("warn")}')
