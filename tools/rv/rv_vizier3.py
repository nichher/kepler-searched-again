#!/usr/bin/env python3
"""Pass 3: named VizieR catalogues by cone search through astroquery, trying mirrors in turn."""
import glob, json, os, sys
import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier, conf
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
coords = json.load(open(sorted(glob.glob('results/rv/*/coords.json'))[0]))
coords['ctrl_kepler10'] = (285.67942, 50.24130)
cats = {'III/286': 'APOGEE DR17', 'V/164': 'LAMOST', 'V/156': 'LAMOST', 'V/153': 'LAMOST', 'V/149': 'LAMOST',
        'V/146': 'LAMOST', 'J/AJ/154/107': 'CKS', 'J/AJ/153/71': 'Furlan 2017 imaging', 'J/AJ/155/161': 'Robo-AO KOI',
        'J/ApJS/270/8': 'KGPS', 'J/AJ/156/292': 'CKS-Gaia'}
lines = []
for server in ['vizier.cfa.harvard.edu', 'vizier.cds.unistra.fr', 'vizier.nao.ac.jp', 'vizier.iucaa.in']:
    conf.server = server
    try:
        Vizier(row_limit=1, timeout=120).query_region(SkyCoord(285.67942, 50.2413, unit='deg'), radius=5*u.arcsec, catalog='I/239/hip_main')
        print('server ok', server); break
    except Exception as e:
        print('server fail', server, str(e)[:150])
v = Vizier(columns=['**', '_r'], row_limit=50, timeout=300)
for k, (ra, de) in coords.items():
    for cat, lab in cats.items():
        try:
            res = v.query_region(SkyCoord(ra, de, unit='deg'), radius=3*u.arcsec, catalog=cat)
            for name in res.keys():
                tb = res[name]
                s = f'[{k}] {lab} {name}: {len(tb)} rows'
                print(s); lines.append(s)
                tb.write(os.path.join(out, f'v3_{k}_{name.replace("/", "_")}.ecsv'), overwrite=True)
            if not res.keys():
                lines.append(f'[{k}] {lab} {cat}: 0 rows')
        except Exception as e:
            lines.append(f'[{k}] {lab} {cat}: error {str(e)[:150]}'); print(lines[-1])
open(os.path.join(out, 'summary3.txt'), 'w').write('\n'.join(lines) + '\n')
