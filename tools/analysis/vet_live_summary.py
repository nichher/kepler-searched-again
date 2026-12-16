#!/usr/bin/env python3
"""Progress of the live vetting (scripts/vet_live.sh): branch vet-live against the batches on pilot-results.

Usage (in a clone of the repo): python3 tools/analysis/vet_live_summary.py [--fetch] [--stages "main06 main07"] [--top 60]
  --fetch   git fetch origin vet-live pilot-results first
Prints per stage the batches vetted / claimed (being vetted) / waiting, the candidates vetted and passing, the
vetting rate of the last hour (from the commit messages), and the passing rows (kic, period, depth, snr, n_tr)
by snr. A pass is a candidate for a human look, not a planet."""
import argparse, collections, csv, io, os, re, subprocess, time

ap = argparse.ArgumentParser()
ap.add_argument('--fetch', action='store_true'); ap.add_argument('--stages'); ap.add_argument('--top', type=int, default=60)
ap.add_argument('--live', default='origin/vet-live'); ap.add_argument('--results', default='origin/pilot-results')
a = ap.parse_args()
git = lambda *c: subprocess.run(['git', *c], check=True, capture_output=True, text=True).stdout
if a.fetch:
    git('fetch', '-q', 'origin', 'vet-live', 'pilot-results')
stages = a.stages
if not stages:
    conf = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'vetlive.conf')
    m = re.search(r'^VL_STAGES="([^"]*)"', open(conf).read(), re.M)
    stages = m.group(1)
stages = stages.split()

batches = collections.defaultdict(set)                   # stage -> keys (stage/pod/bNNNN)
for p in git('ls-tree', '-r', '--name-only', a.results, '--', *[f'results/{s}/' for s in stages]).split():
    m = re.match(r'results/(([^/]+)/[^/]+)/batches/(b\d+)\.tgz$', p)
    if m: batches[m.group(2)].add(f'{m.group(1)}/{m.group(3)}')
tree = git('ls-tree', '-r', a.live).splitlines()
outs, claims = {}, {}
for l in tree:
    meta, p = l.split('\t'); sha = meta.split()[2]
    if p.startswith('out/') and p.endswith('.csv'): outs[p[4:-4]] = sha
    elif p.startswith('claims/'): claims[p[7:]] = sha
# read all blobs in one git process (thousands of small CSVs)
shas = list(outs.values()) + list(claims.values())
raw = subprocess.run(['git', 'cat-file', '--batch'], input=''.join(s + '\n' for s in shas).encode(), capture_output=True, check=True).stdout
blob, i = {}, 0
for s in shas:
    hdr_end = raw.index(b'\n', i); size = int(raw[i:hdr_end].split()[2])
    blob[s] = raw[hdr_end + 1:hdr_end + 1 + size].decode(errors='replace'); i = hdr_end + 2 + size

now, stale = time.time(), 90 * 60
rows = []; per = collections.Counter()
print(f'{"stage":10} {"batches":>8} {"vetted":>7} {"claimed":>8} {"waiting":>8} {"cands":>7} {"pass":>5} {"errors":>6}')
for s in stages:
    done = [k for k in batches[s] if k in outs]
    cl = [k for k in batches[s] if k not in outs and k in claims and now - float(blob[claims[k]].split()[1]) < stale]
    n = p = e = 0
    for k in done:
        for r in csv.DictReader(io.StringIO(blob[outs[k]])):
            n += 1; e += r.get('fails', '').startswith('error')
            if r.get('pass') == '1': p += 1; r['batch'] = k; rows.append(r)
    print(f'{s:10} {len(batches[s]):8} {len(done):7} {len(cl):8} {len(batches[s]) - len(done) - len(cl):8} {n:7} {p:5} {e:6}')

# rate: "vetted KEY n=.. pass=.. s=.. procs=.. worker=.." commits of the last hour (needs vet-live's history:
# a shallow fetch shows only the newest commit)
n1 = cpu = 0; workers = set()
for l in git('log', '--since=1.hour', '--format=%s', a.live).splitlines():
    m = re.match(r'vetted \S+ n=(\d+) pass=\d+ s=(\d+) procs=(\d+) worker=(\S+)', l)
    if m: n1 += int(m.group(1)); cpu += int(m.group(2)) * int(m.group(3)); workers.add(m.group(4))
print(f'\nlast hour: {n1} candidates vetted by {len(workers)} workers ({", ".join(sorted(workers))})'
      + (f'; {3600 * n1 / cpu:.0f} candidates per process-hour' if cpu else ''))
print(f'\npassing rows ({len(rows)}), by snr:')
print(f'{"kic":>9} {"period_d":>12} {"depth_ppm":>10} {"snr":>7} {"n_tr":>5}  warn / batch')
def f(x):
    try: return float(x)
    except (TypeError, ValueError): return float('nan')
snr = lambda r: f(r.get('snr')) if f(r.get('snr')) == f(r.get('snr')) else -1e9   # nan last
for r in sorted(rows, key=lambda r: -snr(r))[:a.top]:
    print(f"{r['kic']:>9} {f(r['period_d']):12.5f} {r.get('depth_ppm', ''):>10} {r.get('snr', ''):>7} {r.get('n_tr', ''):>5}  {r.get('warn', '')} {r['batch']}")
