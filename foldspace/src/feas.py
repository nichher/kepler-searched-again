import sys; sys.path.insert(0,'/home/claude/foldspace/src')
import numpy as np, csv, json, fast
rng=np.random.default_rng(1)
PC=3.0856776e13; RS=6.957e5; YR=365.25*86400; GMC2=1.47663  # km per Msun
# ---- template energy after removing a local quadratic baseline over +-W; E(kind,rho,u0) with time in tE
RHO=fast.RH
def ugrid(r): return np.concatenate([np.linspace(0,1.3*(r+2),22),(r+2)*np.array([1.5,2,2.7])])
def energy(k,r):
    out=[]; dur=[]
    for u0 in ugrid(r):
        span=5*(max(r,1)+1.5); t=np.linspace(-span,span,1201); s=fast.curve(k,fast.ir(r),t,u0)
        X=np.vstack([np.ones_like(t),t/span,(t/span)**2]).T; s=s-X@np.linalg.lstsq(X,s,rcond=None)[0]
        e=(s*s).sum()*(t[1]-t[0]); out.append(e); c=np.cumsum(s*s)/(s*s).sum(); dur.append(t[np.searchsorted(c,.975)]-t[np.searchsorted(c,.025)])
    return np.array(out),np.array(dur)
TAB={k:[energy(k,r) for r in RHO] for k in 'ENP'}
def uT(k,rho,need):
    """largest u0 with energy>=need (need = (SNR sigma)^2/tE); returns uT, typical duration/tE; arrays"""
    i=np.clip(np.searchsorted(RHO,rho),0,len(RHO)-1); i=np.where((i>0)&(np.abs(np.log(RHO[i-1]/rho))<np.abs(np.log(RHO[i]/rho))),i-1,i)
    o=np.zeros(len(rho)); d=np.ones(len(rho))
    for j in np.unique(i):
        m=np.where(i==j)[0]; e,du=TAB[k][j]; u=ugrid(RHO[j]); ok=e[None,:]>=need[m,None]
        any_=ok.any(1); last=len(u)-1-ok[:,::-1].argmax(1); o[m]=np.where(any_,u[last],0); d[m]=du[0]
    o[rho>RHO[-1]*1.3]=0
    return o,d
# ---- stars
def kep():
    b={}
    for l in open('data/b.txt'):
        p=l.split('\t')
        if len(p)>=5 and p[0].strip().isdigit():
            try: b[int(p[0])]=(float(p[1]),float(p[2]))
            except ValueError: pass
    R=[];D=[];s=[];T=[]
    for r in csv.DictReader(open('data/ks.csv')):
        try: c=[float(r[x]) for x in('rrmscdpp03p0','rrmscdpp06p0','rrmscdpp12p0')]; sp=float(r['dataspan'])*float(r['dutycycle'])
        except ValueError: continue
        k=int(r['kepid'])
        if k in b and min(c)>0: R.append(b[k][0]);D.append(b[k][1]);s.append(c);T.append(sp/365.25)
    return np.array(R),np.array(D),np.array(s),np.array(T)
def tess():
    R=[];D=[];M=[]
    n=0
    for r in csv.DictReader(open('data/tess_sample.csv')):
        n+=1
        try: a=(float(r['rad']),float(r['d']),float(r['Tmag']))
        except ValueError: continue
        R.append(a[0]);D.append(a[1]);M.append(a[2])
    R,D,M=map(np.array,(R,D,M)); f=10**(.2*(M-10))
    s1=np.sqrt(60**2+(200*f)**2+(35*f*f)**2)  # ppm in 1 h, approximate TESS noise model
    return R,D,np.c_[s1/3**.5,s1/6**.5,np.hypot(s1/12**.5,60)],n,len(R)
def rate(k,size,R,D,cd,v,dmin,dmax,snr=10,nx=12):
    """size: throat km (E) or |M| Msun. returns per-star  rate/n in pc^3/yr  and rate-weighted median duration (h)"""
    tot=np.zeros(len(R)); DU=[];W=[]
    for x in (np.arange(nx)+.5)/nx:
        if k=='E': RE=(np.pi/4*x*(1-x)*D*PC*size**2)**(1/3)
        else: RE=np.sqrt(4*GMC2*size*x*(1-x)*D*PC)
        rho=R*RS*x/RE; tE=RE/v/3600.   # h
        _,d=uT(k,rho,np.zeros(len(R))+1e-30); dh=d*tE
        sig=np.where(dh<3,cd[:,0]*np.sqrt(3.),np.where(dh<6,cd[:,1]*np.sqrt(6.),cd[:,2]*np.sqrt(12.)))*1e-6  # ppm*sqrt(h)
        sig=np.where(dh>12,sig*np.sqrt(dh/12),sig)   # red noise: CDPP stops improving beyond 12 h
        need=snr**2*sig**2/tE; u,_=uT(k,rho,need); u=np.where((dh>=dmin)&(dh<=dmax),u,0)
        g=2*u*RE*v*YR/PC**2*D/nx; tot+=g; DU.append(dh);W.append(g)
    DU=np.concatenate(DU);W=np.concatenate(W)
    if W.sum()==0: return tot,[np.nan]*3
    o=np.argsort(DU); c=np.cumsum(W[o])/W.sum(); return tot,[DU[o][min(np.searchsorted(c,q),len(o)-1)] for q in(.05,.5,.95)]
if __name__=='__main__':
    KR,KD,KS,KT=kep(); TR,TD,TS,nall,nok=tess(); sy=sum(json.load(open('data/qlp_nstars.json')).values())*27.4/365.25*.8*nok/nall
    print('Kepler stars',len(KR),'median R,D,cdpp6',np.median(KR),np.median(KD),np.median(KS[:,1]),'star-years %.3g'%KT.sum())
    print('TESS sample',nok,'of',nall,'median R,D',np.median(TR),np.median(TD),'usable star-years %.3g'%sy)
    res=[]
    for v in(220.,40.):
      for k,S in(('E',10.**np.arange(-2,8)),('N',10.**np.arange(-13,1.)),('P',10.**np.arange(-13,1.))):
        for s in S:
            a,d=rate(k,s,KR,KD,KS,v,1.5,240); NK=(a*KT).sum()
            b,e=rate(k,s,TR,TD,TS,v,.5,72); NT=b.mean()*sy
            p1=(a*KT).sum()/KT.sum()*4000/ (4/1.) if 0 else 0
            r=dict(v=v,kind=k,size=s,n95K=3/NK if NK else None,n95T=3/NT if NT else None,n95pilot=3/(a.mean()*1000*3.5+b.mean()*1000*27.4*.8/365.25) if NK+NT else None,durK=d,durT=e); res.append(r)
            f=lambda z:'%9.2g'%z if z else '        -'
            print(v,k,'%7.0e'%s,'n95 Kepler',f(r['n95K']),'TESS all QLP',f(r['n95T']),'pilot',f(r['n95pilot']),'dur h K %.2g/%.2g/%.2g'%tuple(d),'T %.2g/%.2g/%.2g'%tuple(e),flush=True)
    json.dump(res,open('out/feas.json','w'),default=float)
