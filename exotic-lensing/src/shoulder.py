"""Does detrending make false bright shoulders? Transits (no shoulders) and nothing else, put in raw SAP of quiet TESS stars; same shape test after 4 treatments."""
import sys,json,os; sys.path.insert(0,'./src')
import numpy as np, search as S, run as R, fetch as F, fast
from scipy.ndimage import median_filter
from scipy.interpolate import LSQUnivariateSpline
K,T=F.lists(); rng=np.random.default_rng(99); out=open('./out/shoulder.jsonl','a'); dt=1/48.; nok=0
def filt(y,g,h): yy=np.interp(np.arange(len(y)),np.where(g)[0],y[g]); return y/median_filter(yy,int(h/dt)|1,mode='nearest')
def spl(y,g,k):
    x=np.where(g)[0].astype(float); y0=y[g]; m=np.ones(len(x),bool)
    for _ in range(3):
        kn=np.arange(x[0]+k/dt,x[-1]-k/dt,k/dt); kn=np.array([q for q in kn if ((x[m]>q-k/dt)&(x[m]<q+k/dt)).sum()>8]); s=LSQUnivariateSpline(x[m],y0[m],kn,k=3); r=y0-s(x); sd=1.4826*np.median(abs(r-np.median(r))); m=abs(r)<3*sd
    return y/s(np.clip(np.arange(len(y)),x[0],x[-1]))
for a in T[2000:2400]:
    if nok>=int(sys.argv[1]): break
    if not F.tess(a): continue
    p=F.D+f't{a[0]}_{a[1]}.npz'; tel,sg=S.load(p); os.remove(p); sg=[s for s in sg if len(s['g'])>400]
    if not sg: continue
    s=sg[0]; n0=S.noise(s['y'],s['g'])
    if n0>.01: continue
    nok+=1
    for _ in range(3):
        W=float(np.exp(rng.uniform(np.log(2.5/24),np.log(1.2)))); t0=s['t0']+rng.uniform(.25,.75)*len(s['g'])*dt; t=s['t0']+np.arange(len(s['g']))*dt; sn=float(np.exp(rng.uniform(np.log(15),np.log(150)))); q=dict(t0=t0,T=W,b=float(rng.uniform(0,.8)),d=min(.3,sn*n0/np.sqrt(W/dt))); m=R.shape('T',q,t,dt); y=s['y']*(1+m); rec=dict(T=W,sn=sn,d=q['d'])
        g=s['g']
        for nm,yy in (('joint',y),('median1d',filt(y,g,1.)),('median2d',filt(y,g,2.)),('spline0.5d',spl(y,g,.5))):
            z=dict(s); z['y']=np.where(g,yy,1); w=S.window(z,t0,W,dt); 
            if len(w[0])<16 or (abs(w[0])<W/2).sum()<.7*W/w[3]: continue
            f=S.fits(*w,W); x=min('EN',key=lambda k:f[k][0]); riv=min(f[k][0] for k in f if k not in 'EN'); nu=max(1,f[x][0]/max(1,len(w[0])-7)); rec[nm]=(round((riv-f[x][0])/nu,2),x,round(f[x][0]/max(1,len(w[0])-7),2))
        out.write(json.dumps(rec)+'\n'); out.flush()
