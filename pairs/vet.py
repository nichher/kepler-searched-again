import numpy as np,urllib.request,urllib.parse,time,re,io
from gaia import tap
from pair import uv,inv,AS
def deep(ra,de,rad=40):
    """for each candidate: summed Gaia light within 40 arcsec, as a G magnitude, and brightest neighbour"""
    out=[]
    for c in range(0,len(ra),15):
        q=' OR '.join(f"1=CONTAINS(POINT(ra,dec),CIRCLE({r:.5f},{d:.5f},{rad/3600:.5f}))" for r,d in zip(ra[c:c+15],de[c:c+15]))
        b=tap(f"SELECT ra,dec,phot_g_mean_mag,pmra,pmdec,phot_variable_flag FROM gaiadr3.gaia_source WHERE phot_g_mean_mag<18 AND ({q})")
        L=[l.split(',') for l in b.decode().splitlines()[1:]]; G=np.array([[float(l[0]),float(l[1]),float(l[2])] for l in L]).reshape(-1,3); u=uv(G[:,0],G[:,1]); V=[l[5] for l in L]
        for r,d in zip(ra[c:c+15],de[c:c+15]):
            s=np.linalg.norm(u-uv(r,d),axis=1)*AS; k=s<rad; f=(10**(-.4*G[k,2])).sum(); i=np.flatnonzero(k); var=any('VARIABLE' in V[q] and 'NOT' not in V[q] for q in i)
            out.append((-2.5*np.log10(f) if f>0 else 99.,round(s[k].min(),1) if k.any() else 99,var))
    return out
def skybot(ra,de,jd,obs,rs=600,tries=2):
    p=urllib.parse.urlencode({'-ep':f'{jd:.5f}','-ra':f'{ra:.5f}','-dec':f'{de:.5f}','-rs':rs,'-mime':'text','-output':'basic','-observer':obs,'-refsys':'EQJ2000','-from':'plate-pair-study'})
    fl=None
    for k in range(tries):                       # the service drops out now and then (Flag -1)
        try: t=urllib.request.urlopen('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?'+p,timeout=90).read().decode()
        except Exception as e: t=''
        fl=re.search(r'# Flag: *(-?\d+)',t)
        if fl and int(fl[1])>=0: break
        time.sleep(10*(k+1))
    if not fl or int(fl[1])<0: return 'ERR'
    rows=[[y.strip() for y in l.split('|')] for l in t.splitlines() if l and not l.startswith('#')]
    return sorted([(float(x[7]),x[1],float(x[5])) for x in rows if len(x)>7 and x[5] not in('','-')],key=lambda z:z[2])[:3]      # (distance arcsec, name, V)
def simbad(ra,de,r=45):
    q=f"SELECT main_id,otype_txt,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{de}))*3600 d FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{r/3600})) ORDER BY d"
    try: return urllib.request.urlopen('https://simbad.cds.unistra.fr/simbad/sim-tap/sync?'+urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='csv',query=q)),timeout=60).read().decode().splitlines()[1:4]
    except Exception as e: return ['ERR']
