"""Cross-match per-exposure Roman L4 catalogs into light curves and measure precision."""
import sys,numpy as np
from datetime import datetime
from scipy.spatial import cKDTree
d=list(np.load(sys.argv[1],allow_pickle=True)); out=sys.argv[2]; FL=sys.argv[3] if len(sys.argv)>3 else 'psf_flux'
t=np.array([datetime.fromisoformat(x['t0']).timestamp()/86400 for x in d]); o=np.argsort(t); d=[d[i] for i in o]; t=t[o]
cen=np.array([(np.nanmedian(x['ra_psf']),np.nanmedian(x['dec_psf'])) for x in d])
key=[(round(a*20)/20,round(b*20)/20) for a,b in cen]
from collections import Counter
top=Counter(key).most_common(1)[0][0]; sel=[i for i,k in enumerate(key) if k==top]
d=[d[i] for i in sel]; t=t[sel]
print('using largest pointing group',top,len(sel),'of',len(key))
ref=d[len(d)//2]; good=np.isfinite(ref['ra_psf'])&np.isfinite(ref['dec_psf'])&np.isfinite(ref[FL])&(ref[FL]>0)&(ref['psf_flags']==0)
rra,rdec=ref['ra_psf'][good],ref['dec_psf'][good]
cosd=np.cos(np.radians(np.nanmedian(rdec)))
tree=cKDTree(np.c_[rra*cosd,rdec])
F=np.full((len(rra),len(d)),np.nan);E=F.copy()
for j,x in enumerate(d):
    ok=np.isfinite(x['ra_psf'])&np.isfinite(x['dec_psf'])&np.isfinite(x[FL])&(x['psf_flags']==0)
    dist,idx=tree.query(np.c_[x['ra_psf'][ok]*cosd,x['dec_psf'][ok]],distance_upper_bound=0.08/3600)
    m=np.isfinite(dist)
    F[idx[m],j]=x[FL][ok][m];E[idx[m],j]=x[FL+'_err'][ok][m]
# ensemble zero point per exposure from bright, well-covered stars
cov=np.isfinite(F).mean(1); med=np.nanmedian(F,1)
cand=np.where(cov>0.8)[0]
if len(cand)<5: sys.exit('too few well-covered stars for a zero point')
br=np.zeros(len(med),bool); br[cand[np.argsort(-med[cand])][:max(5,len(cand)*3//10)]]=True
zp=np.nanmedian(F[br]/med[br,None],0)
Fn=F/zp/med[:,None]
rms=1.4826*np.nanmedian(np.abs(Fn-np.nanmedian(Fn,1)[:,None]),1)
np.savez_compressed(out,t=t,ra=rra,dec=rdec,F=Fn.astype(np.float32),med=med,cov=cov,rms=rms,zp=zp)
print('stars',len(rra),'epochs',len(d),'span_d',round(t[-1]-t[0],2),'zp_scatter',round(float(np.nanstd(zp)),4))
for lo,hi in [(1e5,1e9),(3e4,1e5),(1e4,3e4),(3e3,1e4),(1e3,3e3)]:
    s=(med>=lo)&(med<hi)&(cov>0.8)
    if s.sum(): print(f'flux {lo:.0e}-{hi:.0e}: n={s.sum()} median rms per 66s exp = {1e6*np.nanmedian(rms[s]):.0f} ppm')
