#!/usr/bin/env python3
"""Which Gaia TAP routes work right now? Small tests: ESA plain query, ESA upload (astroquery and raw sync),
VizieR TAP upload (I/355 DR3), GAVO. Prints timings and errors."""
import io, os, time, urllib.parse, urllib.request
from astropy.table import Table
OUT = os.environ.get('OUT', '/tmp/out')
t = Table(rows=[(7287677, 298.0, 42.85), (11259686, 298.26895, 48.91674)], names=('kic', 'ra', 'dec'))
t.write('/tmp/t.xml', format='votable', overwrite=True)

def run(name, f):
    t0 = time.time()
    try:
        r = f(); print(f'== {name}: OK {time.time()-t0:.1f}s\n{str(r)[:800]}')
    except Exception as e:
        print(f'== {name}: FAIL {time.time()-t0:.1f}s {type(e).__name__}: {str(e)[:600]}')

def sync(base, q, upload=False):
    data = {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': q}
    if not upload:
        return urllib.request.urlopen(base + '/sync?' + urllib.parse.urlencode(data), timeout=180).read().decode()
    import requests
    data['UPLOAD'] = 't1,param:t1'
    r = requests.post(base + '/sync', data=data, files={'t1': open('/tmp/t.xml', 'rb')}, timeout=180)
    r.raise_for_status(); return r.text

ESA = 'https://gea.esac.esa.int/tap-server/tap'
run('ESA plain sync', lambda: sync(ESA, 'select top 2 source_id, ruwe from gaiadr3.gaia_source'))
run('ESA DR4 plain', lambda: sync(ESA, 'select top 2 source_id, ruwe from gaiadr4.gaia_source'))
run('ESA cone (no upload)', lambda: sync(ESA, "select source_id, ruwe from gaiadr3.gaia_source where 1=CONTAINS(POINT(ra,dec),CIRCLE(298.26895,48.91674,0.002))"))
q = ("select t.kic, g.source_id, g.ruwe from tap_upload.t1 as t join gaiadr3.gaia_source as g "
     "on 1=CONTAINS(POINT(g.ra,g.dec),CIRCLE(t.ra,t.dec,0.003))")
run('ESA raw sync upload', lambda: sync(ESA, q, True))
def aq():
    from astroquery.gaia import Gaia
    return Gaia.launch_job_async(q, upload_resource='/tmp/t.xml', upload_table_name='t1', verbose=False).get_results()
run('ESA astroquery async upload', aq)
VZ = 'https://tapvizier.cds.unistra.fr/TAPVizieR/tap'
qv = ('select t.kic, g.Source, g.RUWE, g.IPDfmp, g.NSS, g.RVamp from tap_upload.t1 as t join "I/355/gaiadr3" as g '
      'on 1=CONTAINS(POINT(\'ICRS\', g.RA_ICRS, g.DE_ICRS), CIRCLE(\'ICRS\', t.ra, t.dec, 0.003))')
run('VizieR sync upload', lambda: sync(VZ, qv, True))
GAVO = 'https://dc.zah.uni-heidelberg.de/tap'
run('GAVO plain', lambda: sync(GAVO, 'select top 2 * from gaia.dr3lite'))
