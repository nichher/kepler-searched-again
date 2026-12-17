#!/usr/bin/env python3
"""HARPS pilot, part B, step 1: find a public bulk copy of the HARPS RVs for a blind search.

usage: rvbank_probe.py OUTDIR
Tries the HARPS-RVBank catalogues (Trifonov+2020, J/A+A/636/A74; Perdelwitz+2024, J/A+A/683/A125) on CDS and its
mirrors, the authors' web pages, and DACE's public database. Saves the ReadMe files, file lists and small samples
so the next step can parse the real format. Downloads nothing large.
"""
import json, os, re, sys, urllib.request

out = sys.argv[1]
os.makedirs(out, exist_ok=True)


def get(url, timeout=60, nbytes=None):
    req = urllib.request.Request(url, headers={'User-Agent': 'kepler-harps-pilot/1.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        hdr = dict(r.headers)
        b = r.read(nbytes) if nbytes else r.read()
    return b, hdr


def save(name, data):
    with open(os.path.join(out, name), 'wb' if isinstance(data, bytes) else 'w') as f:
        f.write(data)


log = []
CATS = {'rvbank_v1': 'J/A+A/636/A74', 'rvbank_v2': 'J/A+A/683/A125'}
HOSTS = ['https://cdsarc.cds.unistra.fr/ftp/', 'https://cdsarc.u-strasbg.fr/ftp/', 'http://cdsarc.u-strasbg.fr/ftp/',
         'https://vizier.cfa.harvard.edu/ftp/cats/', 'https://vizier.iucaa.in/ftp/cats/', 'https://vizier.nao.ac.jp/ftp/cats/']
for tag, cat in CATS.items():
    for h in HOSTS:
        url = h + cat + '/ReadMe'
        try:
            b, hdr = get(url)
            save(f'{tag}_ReadMe.txt', b)
            log.append(f'OK {url} {len(b)} bytes')
            txt = b.decode('utf-8', 'replace')
            files = re.findall(r'^\s*(\S+\.(?:dat|csv|fits|txt)(?:\.gz)?)\s+\d+\s+(\d+)', txt, re.M)
            log.append(f'   files: {files[:40]}')
            for fn, nrec in files[:40]:
                for suffix in ('', '.gz'):
                    try:
                        b2, hdr2 = get(h + cat + '/' + fn + suffix, 60, nbytes=4000)
                        save(f'{tag}_{fn}{suffix}.head', b2)
                        log.append(f'   sample {fn}{suffix}: {hdr2.get("Content-Length")} bytes total')
                        break
                    except Exception as e:
                        log.append(f'   no {fn}{suffix}: {e}')
            break
        except Exception as e:
            log.append(f'ERR {url} {e}')

for url in ['https://www2.mpia-hd.mpg.de/homes/trifonov/HARPS_RVBank.html',
            'https://www.mpia.de/homes/trifonov/HARPS_RVBank.html',
            'https://www.hs.uni-hamburg.de/HARPS-RVBank/',
            'https://www.hs.uni-hamburg.de/harps-rvbank/']:
    try:
        b, hdr = get(url)
        name = re.sub(r'\W+', '_', url)[:80] + '.html'
        save(name, b)
        links = re.findall(r'href="([^"]+)"', b.decode('utf-8', 'replace'))
        log.append(f'OK {url}: links {[l for l in links if re.search(r"csv|dat|zip|gz|tar|fits", l, re.I)][:30]}')
    except Exception as e:
        log.append(f'ERR {url} {e}')

# DACE: does the public database allow a bulk HARPS query?
try:
    from dace_query.spectroscopy import Spectroscopy
    r = Spectroscopy.query_database(limit=5, filters={'ins_name': {'contains': ['HARPS']}}, output_format='dict')
    log.append('DACE query_database columns: ' + ', '.join(sorted(r.keys())))
    save('dace_sample.json', json.dumps({a: list(map(str, b)) for a, b in r.items()}))
    r = Spectroscopy.query_database(limit=200000, filters={'ins_name': {'contains': ['HARPS']}},
                                    output_format='dict')
    n = len(next(iter(r.values()))) if r else 0
    objs = set(map(str, r.get('obj_id_catname', [])))
    log.append(f'DACE public HARPS rows (limit 200k): {n}, objects {len(objs)}')
except Exception as e:
    log.append(f'DACE error {e!r}'[:400])

save('probe_log.txt', '\n'.join(log) + '\n')
print('\n'.join(log))
