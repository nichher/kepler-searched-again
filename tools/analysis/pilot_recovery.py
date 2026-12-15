"""Recovery of DR25 TCEs by the rules of FREEZE.md ("How the pilot will be judged", as changed on
2026-12-13). Usage:
  pilot_recovery.py dr25_tce.csv --stars data/lists/pilot10k.txt --results DIR [DIR ...] [--passes 6] [--list]
Each DIR holds status.txt and fold.txt from tools/analysis/unpack_results.sh; for a star found in
several DIRs the last one wins (a retry replaces the earlier result). The denominator is the frozen
star list: a star without a result counts as missing, never as dropped.

A detection is a tce line the search acted on: "det 1" in the line (from 2026-12-13 on); for older
lines, every pass but a final one that stopped the search (below the threshold), and a final pass at
the pass limit when its printed MES is >= the threshold.

Primary rule (ephemeris match): a TCE is recovered by a detection whose period is within 1 % of the
TCE's and whose predicted transits cover at least 75 % of the TCE's predicted transit centres in the
Q1-Q17 span (MJD 54964.0-56423.6): a centre is covered when the nearest predicted transit of the
detection is within half the sum of the two durations. Secondary rule (the rule first written in
FREEZE.md): period within 0.1 % and the transit windows overlapping at the TCE's epoch.
Categories, first applicable wins: missing / failed / fallback; recovered (pass N = earliest
matching pass); ephemeris wrong (period within 1 %, coverage below 75 %); harmonic only (period
within 1 % of 1/3, 1/2, 2 or 3 times the TCE's); pass limit reached without match; no matching
detection."""
import argparse, collections, csv, math, sys

ap = argparse.ArgumentParser()
ap.add_argument('tce_csv')
ap.add_argument('--stars', required=True, help='the frozen star list (one KIC per line)')
ap.add_argument('--results', nargs='+', required=True)
ap.add_argument('--passes', type=int, default=6, help='KR_PASSES of the run (FREEZE: 6)')
ap.add_argument('--thr', type=float, default=7.1)
ap.add_argument('--expect', default='10000,860,1696', help='stars,TCE hosts,TCEs of the frozen list ("" = no check)')
ap.add_argument('--list', action='store_true', help='print every TCE')
a = ap.parse_args()
BKJD_TO_MJD = 2454833.0 - 2400000.5
SPAN = (54964.0, 56423.6)
COVER, PTOL, PTOL2 = 0.75, 0.01, 0.001

stars = []
for line in open(a.stars):
    t = line.strip()
    if t.isdigit(): stars.append(int(t))
if len(set(stars)) != len(stars): sys.exit('the star list has duplicates')
starset = set(stars)
tces = collections.defaultdict(list)
for r in csv.DictReader(open(a.tce_csv)):
    k = int(r['kepid'])
    if k in starset:
        tces[k].append(dict(n=int(r['tce_plnt_num']), P=float(r['tce_period']), E=float(r['tce_time0bk']) + BKJD_TO_MJD,
                            dur=float(r['tce_duration']), mes=float(r['tce_max_mult_ev'])))
if a.expect:
    want = [int(x) for x in a.expect.split(',')]
    got = [len(stars), len(tces), sum(len(v) for v in tces.values())]
    if got != want: sys.exit(f'frozen sample mismatch: stars, TCE hosts, TCEs = {got}, expected {want}')

status, lines = {}, {}
for d in a.results:
    st, ln = {}, collections.defaultdict(list)
    for line in open(f'{d}/status.txt'):
        f = line.split()
        if not f: continue
        k = int(f[0])
        if k in st: sys.exit(f'{d}: two status lines for {k}')
        st[k] = f[1] if f[1] != 'fallback' else 'fallback ' + (f[2] if len(f) > 2 else '?')
    for line in open(f'{d}/fold.txt'):
        f = line.split()
        if f and f[0] == 'tce': ln[int(f[1])].append(f)
    for k in st:
        if k not in starset: sys.exit(f'{d}: result for {k}, which is not in the frozen list')
        status[k] = st[k]; lines[k] = ln.get(k, [])          # a later DIR replaces the star's result

def detections(k):
    out = []
    rows = sorted(lines.get(k, []), key=lambda f: int(f[2]))
    passes = [int(f[2]) for f in rows]
    if passes != list(range(1, len(rows) + 1)): sys.exit(f'{k}: pass numbers {passes}')
    if len(rows) > a.passes: sys.exit(f'{k}: {len(rows)} passes, more than --passes {a.passes}')
    for i, f in enumerate(rows):
        d = dict(ps=int(f[2]), dur=float(f[3]), mes=float(f[4]), P=float(f[5]), E=float(f[6]))
        kv = {f[j]: f[j + 1] for j in range(10, len(f) - 1, 2)} if len(f) > 10 else {}
        if 'det' in kv: det = kv['det'] == '1'
        elif i < len(rows) - 1: det = True                 # the search went on, so it acted on this pass
        else: det = len(rows) == a.passes and d['mes'] >= a.thr
        d['mes_unmasked'] = float(kv['mes_unmasked']) if 'mes_unmasked' in kv else float('nan')
        if det: out.append(d)
    return out

def coverage(t, d):
    k0 = math.ceil((SPAN[0] - t['E']) / t['P']); k1 = math.floor((SPAN[1] - t['E']) / t['P'])
    if k1 < k0: return 0.0
    tol = 0.5 * (t['dur'] + d['dur']) / 24.0
    hit = sum(1 for k in range(k0, k1 + 1)
              if abs((tc := t['E'] + k * t['P']) - (d['E'] + round((tc - d['E']) / d['P']) * d['P'])) <= tol)
    return hit / (k1 - k0 + 1)

def ref_overlap(t, d):
    dt = ((d['E'] - t['E']) / t['P'] + 0.5) % 1.0 - 0.5
    return abs(dt * t['P'] * 24) < 0.5 * (t['dur'] + d['dur'])

def mes_bin(m): return '<7.1' if m < 7.1 else '[7.1,10)' if m < 10 else '[10,20)' if m < 20 else '>=20'
by = collections.defaultdict(lambda: [0, 0, 0])            # TCEs, recovered (primary), recovered (secondary)
cat, rows, maskdep = collections.Counter(), [], 0
for k in stars:
    for t in sorted(tces.get(k, []), key=lambda t: t['n']):
        st = status.get(k, 'missing')
        ds = detections(k) if st == 'ok' else []
        rel = lambda d, r=1.0: abs(d['P'] / (t['P'] * r) - 1)
        prim = [d for d in ds if rel(d) <= PTOL and coverage(t, d) >= COVER]
        sec = any(rel(d) < PTOL2 and ref_overlap(t, d) for d in ds)
        if st != 'ok': c = st.split()[0]
        elif prim:
            first = min(prim, key=lambda d: d['ps']); c = f"recovered pass {first['ps']} mes {first['mes']:.2f}"
            maskdep += first['ps'] > 1 and first['mes_unmasked'] < a.thr
        elif any(rel(d) <= PTOL for d in ds): c = 'ephemeris wrong'
        elif any(rel(d, r) <= PTOL for d in ds for r in (1 / 3, 0.5, 2, 3)): c = 'harmonic only'
        elif len(ds) == a.passes: c = 'pass limit reached without match'
        else: c = 'no matching detection'
        rec = c.startswith('recovered')
        cat['recovered' if rec else c] += 1
        for key in ('all', 'first TCE of the star' if t['n'] == 1 else 'later TCEs', 'DR25 MES ' + mes_bin(t['mes'])):
            by[key][0] += 1; by[key][1] += rec; by[key][2] += (st == 'ok' and sec)
        rows.append(f"{k:>9} {t['n']:>2} P={t['P']:>11.5f} d dur={t['dur']:5.2f} h MES={t['mes']:>8.2f} | {c}")
if a.list: print('\n'.join(rows))
sc = collections.Counter(status.get(k, 'missing').split()[0] for k in stars)
print(f"frozen list {len(stars)} stars: " + ', '.join(f'{s} {n}' for s, n in sc.most_common())
      + f"; {len(tces)} host {sum(len(v) for v in tces.values())} DR25 TCEs")
print(f"{'':<24}{'TCEs':>6} {'recovered':>10} {'(primary)':>9} {'secondary rule':>15}")
for key in ['all', 'first TCE of the star', 'later TCEs', 'DR25 MES [7.1,10)', 'DR25 MES [10,20)', 'DR25 MES >=20', 'DR25 MES <7.1']:
    n, r, s2 = by[key]
    if n: print(f"  {key:<22}{n:>6} {r:>10} {100 * r / n:>8.1f}% {s2:>8} {100 * s2 / n:>5.1f}%")
print('  outcomes: ' + ', '.join(f'{k} {v}' for k, v in cat.most_common()))
print(f'  later-pass recoveries whose MES without earlier masks is below the threshold: {maskdep}')
