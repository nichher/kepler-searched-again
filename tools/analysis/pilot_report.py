"""Verification report for a stage run on the pods (the 10,000-star pilot, and later the full run).

Usage: pilot_report.py --stage-dir results/STAGE --stars LIST --tce dr25_tce.csv --koi dr25_koi.csv
                       [--ledger ledger.csv] [--passes 6] [--expect S,H,T] [--compare UNPACKED_DIR] --out DIR
Writes DIR/report.md, DIR/figs/*.png and these lists:
  retry.txt       frozen-list stars with no result or a failed/fallback result (input for a retry stage)
  misses.txt      DR25 TCEs not recovered, with their category (pilot_recovery.py --list)
  candidates.csv  detections (det 1) matching no DR25 TCE or KOI, with robustness flags; UNVETTED
Sections: 1 accounting, 2 recovery (FREEZE.md rules, by tools/analysis/pilot_recovery.py), 3 exactness
checks (pod gates, gap-fill fallbacks, optional comparison with a NASA-code rerun of a sample),
4 throughput and cost with the projection to 200,000 and 500,000 stars, 5 detection statistics,
6 new-candidate list."""
import argparse, collections, csv, datetime, glob, math, os, re, statistics, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kr_common as kc

ap = argparse.ArgumentParser()
ap.add_argument('--stage-dir', required=True, nargs='+', help='one or more results/STAGE dirs; for a star in several, the last wins'); ap.add_argument('--stars', required=True)
ap.add_argument('--tce', required=True); ap.add_argument('--koi', required=True)
ap.add_argument('--ledger'); ap.add_argument('--passes', type=int, default=6)
ap.add_argument('--expect', default='10000,860,1696'); ap.add_argument('--compare')
ap.add_argument('--out', required=True)
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(f'{a.out}/figs', exist_ok=True)
uns = []
for i, sd in enumerate(a.stage_dir):
    uns.append(f'{a.out}/unpacked/{i}')
    subprocess.run(['bash', f'{here}/unpack_results.sh', sd, uns[-1]], check=True, stdout=subprocess.DEVNULL)
stars = kc.read_list(a.stars); sset = set(stars)
status, lines = kc.read_results(uns)
tces = kc.read_catalog(a.tce, 'tce', sset); kois = kc.read_catalog(a.koi, 'koi', sset)
R = []                                                   # report lines
def P(s=''): R.append(s)
stages = [os.path.basename(os.path.normpath(d)) for d in a.stage_dir]; stage = '+'.join(stages)
P(f'# Verification report: stage `{stage}`'); P()
P(f'Generated {datetime.datetime.now(datetime.timezone.utc):%Y-%m-%d %H:%M} UTC by `tools/analysis/pilot_report.py`. '
  'Recovery rules: FREEZE.md. Candidates are unvetted detections, not planets.'); P()

# 1. accounting -------------------------------------------------------------------------------
P('## 1. Accounting'); P()
st = collections.Counter(status[k][0] if k in status else 'missing' for k in stars)
extra = [k for k in status if k not in sset]
P(f'Frozen list: {len(stars):,} stars. ' + ', '.join(f'{s}: {n:,}' for s, n in st.most_common()) + '.')
if extra: P(f'**{len(extra)} results for stars not in the frozen list** (first: {extra[:5]}).')
fails = collections.Counter(' '.join(status[k][1:2]) for k in stars if k in status and status[k][0] != 'ok')
if fails: P(); P('Not ok, by stage or reason: ' + ', '.join(f'`{s}` {n}' for s, n in fails.most_common()) + '.')
retry = [k for k in stars if k not in status or status[k][0] != 'ok']
open(f'{a.out}/retry.txt', 'w').write(''.join(f'{k}\n' for k in retry))
P(); P(f'Retry list: {len(retry):,} stars (`retry.txt`).'); P()

# 2. recovery ---------------------------------------------------------------------------------
P('## 2. Recovery of DR25 TCEs (FREEZE.md rules)'); P()
cmd = [sys.executable, f'{here}/pilot_recovery.py', a.tce, '--stars', a.stars, '--results', *uns,
       '--passes', str(a.passes), '--expect', a.expect, '--list']
r = subprocess.run(cmd, capture_output=True, text=True)
if r.returncode: P('```'); P(r.stdout[-2000:] + r.stderr[-2000:]); P('```'); summary = []
else:
    out = r.stdout.splitlines(); summary = [l for l in out if not re.match(r'\s*\d+ +\d+ P=', l)]
    misses = [l for l in out if re.match(r'\s*\d+ +\d+ P=', l) and 'recovered' not in l]
    open(f'{a.out}/misses.txt', 'w').write('\n'.join(misses) + '\n')
    P('```'); P('\n'.join(summary)); P('```'); P(); P(f'{len(misses)} TCEs not recovered: `misses.txt`.')
    done = [l for l in misses if 'missing' not in l and 'fail' not in l]
    n_ok = sum(len(tces.get(k, [])) for k in stars if status.get(k, ['missing'])[0] == 'ok')
    if n_ok: P(f'Among stars searched so far: {n_ok - len(done)} of {n_ok} TCEs recovered ({100 * (n_ok - len(done)) / n_ok:.1f} %).')
    # the same recovery split by what the TCE turned out to be (DR25 KOI disposition, KOI within 1 % in period):
    # most TCEs that never became a KOI are systematics, so this is the number that says whether planets are found
    missed = {}
    for l in misses:
        mm = re.match(r'\s*(\d+)\s+(\d+)\s+P=.*\|\s*(.*)', l)
        if mm: missed[(int(mm.group(1)), int(mm.group(2)))] = mm.group(3).strip()
    grp = collections.Counter(); lost = []
    for k in stars:
        if status.get(k, ['missing'])[0] != 'ok': continue
        for t in tces.get(k, []):
            disp = next((q['disp'] for q in kois.get(k, []) if abs(q['P'] - t['P']) < 0.01 * t['P']), None)
            g = disp if disp in ('CONFIRMED', 'CANDIDATE', 'FALSE POSITIVE') else 'not a KOI'
            rec = (k, t['n']) not in missed
            grp[(g, rec)] += 1
            if not rec and g in ('CONFIRMED', 'CANDIDATE'):
                lost.append(f"{k} TCE {t['n']} P={t['P']:.4f} d MES {t['mes']:.1f} ({g}): {missed[(k, t['n'])]}")
    P(); P('| DR25 disposition of the TCE (searched stars) | recovered | of | % |'); P('|---|---|---|---|')
    for g in ('CONFIRMED', 'CANDIDATE', 'FALSE POSITIVE', 'not a KOI'):
        n1, n0 = grp[(g, True)], grp[(g, False)]
        if n1 + n0: P(f'| {g.lower()} | {n1} | {n1 + n0} | {100 * n1 / (n1 + n0):.1f} |')
    if lost:
        P(); P('Missed confirmed planets and candidates:'); P(); P('\n'.join(f'- {x}' for x in lost))
P()

# 3. exactness --------------------------------------------------------------------------------
P('## 3. Exactness checks'); P()
P('| pod | unit check (bit-exact gap filling) | GPU fold vs CPU | stars |'); P('|---|---|---|---|')
for log in sorted(sum((glob.glob(f'{d}/*/run.log') for d in a.stage_dir), [])):
    t = open(log, errors='replace').read(); pod = os.path.basename(os.path.dirname(log))
    u = re.search(r'unit check exit (\d+)', t); g = re.findall(r'fold gpu check: (\d+) periods;.*?beyond tolerance at (\d+)', t)
    ties = re.search(r'unique-extremum lags differing from the CPU: (\d+)', t)
    n = len(open(f'{os.path.dirname(log)}/expected.txt').read().split()) if os.path.exists(f'{os.path.dirname(log)}/expected.txt') else '?'
    P(f"| {pod} | {'pass' if u and u.group(1) == '0' else 'FAIL' if u else 'not run'} | "
      f"{'pass' if g and g[0][1] == '0' and ties and ties.group(1) == '0' else 'FAIL' if g else 'not run'} | {n} |")
gcalls = gbad = 0
for k in stars:
    s = ' '.join(status.get(k, []))
    m = re.search(r'gapfill calls (\d+) bad (\d+)', s)
    if m: gcalls += int(m.group(1)); gbad += int(m.group(2))
P(); P(f'Gap-filling calls declined by the C port or mismatched (check mode): {gbad} (calls checked: {gcalls}; '
       'in mode c only declines are counted).')
if a.compare:
    cs, cl = kc.read_results([a.compare])
    same = diff = 0; rows = []
    for k in sorted(set(cs) & set(status)):
        b1 = [f for f in lines.get(k, []) if f[0] == 'best']; b2 = [f for f in cl.get(k, []) if f[0] == 'best']
        if not b1 or not b2: continue
        m1, p1, m2, p2 = float(b1[0][3]), float(b1[0][4]), float(b2[0][3]), float(b2[0][4])
        ok = abs(m1 - m2) <= 1e-4 * max(1, abs(m2)) and abs(p1 - p2) <= 1e-6 * p2
        same += ok; diff += not ok
        if not ok: rows.append(f'| {k} | {m1:.4f} | {p1:.6f} | {m2:.4f} | {p2:.6f} |')
    P(); P(f'Comparison with `{a.compare}` (best detection per star; MES within 1e-4, period within 1e-6): '
           f'**{same} identical, {diff} different**.')
    if rows: P(); P('| KIC | MES | period | MES (reference) | period (reference) |'); P('|---|---|---|---|---|'); P('\n'.join(rows[:50]))
P()

# 4. throughput and cost ----------------------------------------------------------------------
P('## 4. Throughput and cost'); P()
def num(s, key):
    m = re.search(key + r' ([0-9.]+)', s); return float(m.group(1)) if m else None
T = collections.defaultdict(list)
for k in stars:
    s = ' '.join(status.get(k, []))
    if not s.startswith('ok'): continue
    for key in ('download', 'stitch', 'search'):
        v = num(s, key + r'(?: )?'); v = num(s, key)
        if v is not None: T[key].append(v)
    for key in ('octave', 'search'):
        m = re.search(r'rss_mb octave (\d+) search (\d+)', s)
        if m: T['rss_octave'].append(int(m.group(1))); T['rss_search'].append(int(m.group(2)))
    for f in lines.get(k, []):
        if f[0] == 'star':
            kv = {f[j]: f[j + 1] for j in range(3, len(f) - 1, 2)}
            for key in ('fold_s', 'gpu_wait_s', 'whiten_s'):
                if key in kv: T[key].append(float(kv[key]))
    T['passes'].append(sum(1 for f in lines.get(k, []) if f[0] == 'tce'))
def med(v): return f'{statistics.median(v):.1f}' if v else 'n/a'
def p90(v): return f'{sorted(v)[int(0.9 * (len(v) - 1))]:.1f}' if v else 'n/a'
P('| per star (ok stars) | median | 90th percentile |'); P('|---|---|---|')
for key, lab in [('download', 'MAST download, s'), ('stitch', 'Octave stitching, s (wall, shared CPUs)'), ('search', 'kr_search, s (wall, incl. GPU wait)'),
                 ('whiten_s', 'whitening CPU, s'), ('fold_s', 'GPU fold, s (all passes)'), ('gpu_wait_s', 'wait for a GPU slot, s'),
                 ('passes', 'search passes'), ('rss_octave', 'Octave peak memory, MB'), ('rss_search', 'kr_search peak memory, MB')]:
    P(f'| {lab} | {med(T[key])} | {p90(T[key])} |')
if T['fold_s'] and T['passes']:
    P(); P(f"GPU fold per pass: {sum(T['fold_s']) / max(1, sum(T['passes'])):.2f} s on average (with 2 searches sharing the GPU).")
pods = []
led = {}
if a.ledger and os.path.exists(a.ledger):
    for r_ in csv.DictReader(open(a.ledger)):
        if r_['stage'] in stages: led[r_['id']] = r_
for d in sorted(sum((glob.glob(f'{x}/*/') for x in a.stage_dir), [])):
    pid = os.path.basename(os.path.normpath(d)).rsplit('-', 1)[-1]
    t = open(f'{d}/run.log', errors='replace').read() if os.path.exists(f'{d}/run.log') else ''
    def when(tag):
        m = re.search(rf'^{tag} (\w+ \w+ +\d+ [\d:]+ \w+ \d+)', t, re.M)
        return datetime.datetime.strptime(m.group(1).replace('  ', ' '), '%a %b %d %H:%M:%S %Z %Y') if m else None
    t0, t1 = when('start'), when('end')
    nres = sum(int(l.split()[3]) for l in open(f'{d}/batches.txt') if len(l.split()) > 3) if os.path.exists(f'{d}/batches.txt') else 0
    lr = led.get(pid); rate = float(lr['rate']) if lr else None
    created = datetime.datetime.strptime(lr['utc'], '%Y-%m-%dT%H:%M:%SZ') if lr else None
    run_h = (t1 - t0).total_seconds() / 3600 if t0 and t1 else None
    billed_h = (t1 - created).total_seconds() / 3600 + 0.1 if t1 and created else None
    pods.append(dict(pod=os.path.basename(os.path.normpath(d)), gpu=lr['gpu'] if lr else '?', rate=rate, stars=nres, run_h=run_h, billed_h=billed_h))
P(); P('| pod | GPU | $/h | stars | run hours | stars/hour | billed hours (est.) | $ (est.) |'); P('|---|---|---|---|---|---|---|---|')
tot_s = tot_c = tot_h = 0
for p in pods:
    sph = p['stars'] / p['run_h'] if p['run_h'] else None
    cost = p['rate'] * p['billed_h'] if p['rate'] and p['billed_h'] else None
    if cost: tot_s += p['stars']; tot_c += cost; tot_h += p['billed_h']
    P(f"| {p['pod']} | {p['gpu']} | {p['rate'] or '?'} | {p['stars']} | {p['run_h'] and round(p['run_h'], 2) or 'running'} | "
      f"{sph and round(sph) or '-'} | {p['billed_h'] and round(p['billed_h'], 2) or '-'} | {cost and round(cost, 2) or '-'} |")
if tot_s:
    per1k = 1000 * tot_c / tot_s
    P(); P(f'Finished pods: {tot_s:,} stars for ${tot_c:.2f} in {tot_h:.1f} pod-hours: **${per1k:.2f} per 1,000 stars**, '
           f'{tot_s / tot_h:.0f} stars per pod-hour.')
    P(f'Projection, one search pass: 200,000 stars ${per1k * 200:,.0f} ({200000 / (tot_s / tot_h):,.0f} pod-hours); '
      f'500,000 stars ${per1k * 500:,.0f}. Budget for the full run: $200 (FREEZE.md: the full run starts only if this fits).')
else: P(); P('No finished pods yet: cost per star not available.')
P()

# 5. detection statistics ---------------------------------------------------------------------
P('## 5. Detection statistics'); P()
best_t, best_n, det_n, junk = [], [], collections.Counter(), 0
for k in stars:
    if status.get(k, ['missing'])[0] != 'ok': continue
    b = [f for f in lines.get(k, []) if f[0] == 'best']
    if b: (best_t if k in tces else best_n).append(float(b[0][3]))
    ps = kc.passes(lines.get(k, []), a.passes); det_n[sum(d['det'] for d in ps)] += 1
    junk += sum(d['det'] and not math.isnan(d['mes_wo']) and d['mes_wo'] < 7.1 for d in ps)
frac = lambda v: f'{100 * sum(x >= 7.1 for x in v) / len(v):.1f} %' if v else 'n/a'
P(f'Best MES >= 7.1: {frac(best_n)} of {len(best_n):,} stars without a DR25 TCE (an upper bound on false alarms per star, '
  f'no vetoes applied); {frac(best_t)} of {len(best_t):,} stars with one.')
P(f'Stars by number of detections (det 1): ' + ', '.join(f'{n}: {c:,}' for n, c in sorted(det_n.items())) + '.')
P(f'Detections carried by a single event (MES without the largest event below 7.1): {junk:,}.')
try:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 3.6))
    bins = [x / 2 for x in range(6, 61)]
    ax.hist([min(x, 30) for x in best_n], bins=bins, alpha=0.7, label='stars without a DR25 TCE')
    ax.hist([min(x, 30) for x in best_t], bins=bins, alpha=0.7, label='stars with a DR25 TCE')
    ax.axvline(7.1, color='k', lw=1, ls='--'); ax.set_xlabel('best MES (pass 1; capped at 30)'); ax.set_ylabel('stars'); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(f'{a.out}/figs/best_mes.png', dpi=110); plt.close(fig)
    P(); P('![best MES](figs/best_mes.png)')
except Exception as e:
    P(f'(figure skipped: {e})')
P()

# 6. candidates -------------------------------------------------------------------------------
P('## 6. Detections matching no DR25 TCE or KOI (unvetted)'); P()
cands = []; at_known = 0
for k in stars:
    if status.get(k, ['missing'])[0] != 'ok': continue
    known = tces.get(k, []) + kois.get(k, [])
    span = kc.lazy_span(k)                                   # v2.6.5: coverage over the quarters this star has
    for d in kc.passes(lines.get(k, []), a.passes):
        if not d['det']: continue
        if any(kc.match(t, d, span) for t in known): at_known += 1; continue    # same signal, its harmonic, or same period
                                                                          # at another phase (e.g. a secondary eclipse)
        robust = d['nev'] >= 3 and d['mes_wo'] >= 7.1 and (math.isnan(d['mes_unmasked']) or d['mes_unmasked'] >= 7.1)
        cands.append(dict(kic=k, pass_=d['ps'], period_d=d['P'], epoch_mjd=d['E'], duration_h=d['dur'], mes=d['mes'], events=d['nev'],
                          max_ses=d['sesmax'], mes_without_max=d['mes_wo'], mes_unmasked=d['mes_unmasked'], robust=int(robust),
                          star_has_dr25=int(k in tces)))
cands.sort(key=lambda c: (-c['robust'], -c['mes']))
with open(f'{a.out}/candidates.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(cands[0].keys()) if cands else ['kic']); w.writeheader(); w.writerows(cands)
nr = sum(c['robust'] for c in cands)
P(f'Detections at the period of a known TCE or KOI (or a harmonic of it) but not matching it, e.g. secondary eclipses: '
  f'{at_known:,}; not listed. Eclipsing binaries without a KOI are not excluded yet (to add: the Kepler EB catalogue).'); P()
P(f'{len(cands):,} detections; {nr:,} pass the simple robustness flags (at least 3 events, MES >= 7.1 without the largest '
  f'event and without earlier masks). Without NASA\'s vetoes most are expected to be noise or systematics: this list is '
  f'the input to vetting, not a result (`candidates.csv`).')
if nr:
    P(); P('| KIC | period (d) | duration (h) | MES | events | MES w/o largest |'); P('|---|---|---|---|---|---|')
    for c in [c for c in cands if c['robust']][:20]:
        P(f"| {c['kic']} | {c['period_d']:.5f} | {c['duration_h']} | {c['mes']:.1f} | {c['events']} | {c['mes_without_max']:.1f} |")
open(f'{a.out}/report.md', 'w').write('\n'.join(R) + '\n')
print('\n'.join(R[:12])); print(f'... report in {a.out}/report.md')
