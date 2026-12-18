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
ovr = {r['koi']: r['new_disposition'] for r in csv.DictReader(open('data/revet/heldout/label_overrides.csv'))}
for k, (d, koi) in list(truth.items()):
    if koi in ovr:
        print(f'override {koi}: {d} -> {ovr[koi]}'); truth[k] = (ovr[koi], koi)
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
# secondary-local threshold sweep (v25 rows): rows that pass apart from secondary-local, and would fail at each cut
for disp in ('CONFIRMED', 'FALSE POSITIVE'):
    keys = [k for k, d in truth.items() if d[0] == disp and k in res['v25']]
    line = []
    for cut in (3.0, 3.5, 4.0, 4.5, 5.0, 6.0):
        n = 0
        for k in keys:
            r = res['v25'][k]; fl = set(str(r.get('fails', '') or '').split()) - {'secondary-local'}
            try:
                hit = (float(r['sec_depth_ppm']) > 0.2 * float(r['depth_ppm']) and float(r['sec_sig']) >= 3
                       and float(r['sec_sig_scan']) >= max(cut, float(r['sec_scan_cut'])) and float(r['sec_half_min']) >= 1.5 and 'secondary-occultation' not in str(r.get('warn', '')))
            except (KeyError, TypeError, ValueError):
                hit = False
            n += (not fl) and hit
        line.append(f'{cut}:{n}')
    print(f'SECLOCAL sweep {disp} (otherwise-passing rows that fail): ' + ' '.join(line))
    for k in keys:
        r = res['v25'][k]
        if 'secondary-local' in str(r.get('fails', '')):
            print(f'   secondary-local {disp} {k} {truth[k][1]}: fails={r.get("fails")} sec_sig={r.get("sec_sig")} scan={r.get("sec_sig_scan")} '
                  f'sec_ppm={r.get("sec_depth_ppm")} depth={r.get("depth_ppm")} phase={r.get("sec_phase")}')
for v in ('v24', 'v25'):
    for f in glob.glob(f'{OUT}/tg_{v}/metrics.csv'):
        for r in csv.DictReader(open(f)):
            print(f'TG {v} {r["kic"]} {r["period_d"]}: pass={r.get("pass")} fails=[{r.get("fails")}] warn=[{r.get("warn")}] '
                  f'sec_sig={r.get("sec_sig")} scan={r.get("sec_sig_scan")} cut={r.get("sec_scan_cut")} half={r.get("sec_half_min")} sec_ppm={r.get("sec_depth_ppm")} phase={r.get("sec_phase")} '
                  f'depth={r.get("depth_ppm")} scale={r.get("null_chi2red")} chi2_p_clip={r.get("chi2_p_clip")} ttv_p={r.get("chi2_p_ttv")} '
                  f'coh={r.get("ttv_coh_p")} rms={r.get("ttv_rms_min")} occ={r.get("occ_max_frac")}')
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
