#!/usr/bin/env python3
"""Pass 4: Gaia DR3 parallax/astrophysical parameters and Berger+2020 radii for the targets."""
import csv, glob, io, json, os, sys, urllib.parse, urllib.request
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
coords = json.load(open(sorted(glob.glob('results/rv/*/coords.json'))[0]))
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'kepler-rv-check/1.0'}), timeout=300).read().decode('utf-8', 'replace')
lines = []
for k, (ra, de) in coords.items():
    try:
        q = ("select g.source_id,g.phot_g_mean_mag,g.bp_rp,g.parallax,g.parallax_error,g.ruwe,a.teff_gspphot,a.logg_gspphot,"
             "a.radius_gspphot,a.radius_flame,a.mass_flame,a.distance_gspphot,a.lum_flame from gaiadr3.gaia_source g "
             "left join gaiadr3.astrophysical_parameters a on g.source_id=a.source_id "
             f"where 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{de},{2/3600})) order by g.phot_g_mean_mag")
        t = get('https://gea.esac.esa.int/tap-server/tap/sync?' + urllib.parse.urlencode({'request': 'doQuery', 'lang': 'ADQL', 'format': 'csv', 'query': q}))
        lines.append(f'[{k}] gaia\n{t}')
    except Exception as e:
        lines.append(f'[{k}] gaia error {e}')
    for src in ('J/AJ/159/280/table2', 'J/AJ/159/280'):
        try:
            u = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?' + urllib.parse.urlencode({'-source': src, 'KIC': k, '-out.all': ''})
            t = get(u); lines.append(f'[{k}] berger {src}\n' + '\n'.join(l for l in t.splitlines() if l and not l.startswith('#')))
            break
        except Exception as e:
            lines.append(f'[{k}] berger {src} error {e}')
    print(lines[-2][:500]); print(lines[-1][:800])
open(os.path.join(out, 'stellar4.txt'), 'w').write('\n'.join(lines) + '\n')
