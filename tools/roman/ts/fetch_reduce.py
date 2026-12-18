"""Fetch projected columns of selected Roman L4 catalogs and keep only rows near targets plus the brightest
unflagged stars (for ensemble zero points). Usage: fetch_reduce.py PROG SEL.json TARGETS.csv RADIUS_ARCSEC NBRIGHT OUT.npy"""
import sys,json,csv,time,concurrent.futures as cf,numpy as np
from rcat import fetch
prog,sel,tg,R,NB,out=sys.argv[1],json.load(open(sys.argv[2])),sys.argv[3],float(sys.argv[4]),int(sys.argv[5]),sys.argv[6]
T={t['id']:(float(t['ra']),float(t['dec'])) for t in csv.DictReader(open(tg))}
def red(x):
    try: d=fetch(prog,x['n'])
    except Exception as e: return {'n':x['n'],'err':str(e)[:80]}
    ra,de=d['ra_psf'],d['dec_psf']; ok=np.isfinite(ra)&np.isfinite(de)
    keep=np.zeros(len(ra),bool)
    for t in x['tg']:
        a,b=T[t]; c=np.cos(np.radians(b))
        keep|=ok&(np.hypot((ra-a)*c,de-b)*3600<R)
    f=np.where(ok&(d['psf_flags']==0)&np.isfinite(d['psf_flux']),d['psf_flux'],-np.inf)
    keep[np.argsort(-f)[:NB]]|=np.isfinite(f[np.argsort(-f)[:NB]])
    r={k:v[keep] for k,v in d.items() if isinstance(v,np.ndarray)}
    r.update(n=x['n'],meta=d['meta'],tg=x['tg'],nall=len(ra))
    return r
res=[];t0=time.time()
with cf.ThreadPoolExecutor(32) as ex:
    for i,r in enumerate(ex.map(red,sel)):
        res.append(r)
        if i%500==0: print(i,len(sel),round(time.time()-t0),flush=True)
np.save(out,np.array(res,dtype=object),allow_pickle=True)
print('done',len(res),'errors',sum('err' in r for r in res))
