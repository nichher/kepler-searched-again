#!/usr/bin/env python3
"""Pass 3: named VizieR catalogues by plain asu-tsv cone search, trying mirrors in turn."""
import glob, json, os, sys, urllib.parse, urllib.request
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
coords = json.load(open(sorted(glob.glob('results/rv/*/coords.json'))[0]))
coords['ctrl_kepler10'] = (285.67942, 50.24130)
cats = {'III/286': 'APOGEE DR17', 'V/164': 'LAMOST', 'V/156': 'LAMOST', 'V/153': 'LAMOST', 'V/149': 'LAMOST',
        'V/146': 'LAMOST', 'J/AJ/154/107': 'CKS', 'J/AJ/153/71': 'Furlan 2017 imaging', 'J/AJ/155/161': 'Robo-AO KOI',
        'J/ApJS/270/8': 'KGPS', 'J/AJ/156/292': 'CKS-Gaia'}
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'kepler-rv-check/1.0'}), timeout=180).read().decode('utf-8', 'replace')
base = None
for host in ['vizier.cfa.harvard.edu', 'vizier.cds.unistra.fr', 'vizier.nao.ac.jp', 'vizier.china-vo.org', 'vizier.inasan.ru', 'vizieridia.saao.ac.za']:
    for path in ['/viz-bin/asu-tsv', '/viz-bin/asu-txt']:
        u = f'https://{host}{path}?' + urllib.parse.urlencode({'-source': 'I/239/hip_main', '-c': '285.67942 +50.24130', '-c.rs': '60', '-out.max': '2'})
        try:
            t = get(u); print('ok', host, path, len(t)); base = f'https://{host}{path}'; break
        except Exception as e:
            print('fail', host, path, str(e)[:120])
    if base: break
lines = []
for k, (ra, de) in coords.items():
    for cat, lab in cats.items():
        try:
            u = base + '?' + urllib.parse.urlencode({'-source': cat, '-c': f'{ra} {de:+}', '-c.rs': '3', '-out.all': '', '-out.max': '50'})
            t = get(u)
            data = [l for l in t.splitlines() if l and not l.startswith('#')]
            tabs = [l for l in t.splitlines() if l.startswith('#Table')]
            n = max(0, len(data) - 2 * len(tabs))
            lines.append(f'[{k}] {lab} {cat}: ~{n} rows; tables {tabs}')
            if n > 0:
                open(os.path.join(out, f'v3_{k}_{cat.replace("/", "_")}.tsv'), 'w').write(t)
        except Exception as e:
            lines.append(f'[{k}] {lab} {cat}: error {str(e)[:150]}')
        print(lines[-1])
open(os.path.join(out, 'summary3.txt'), 'w').write('\n'.join(lines) + '\n')
