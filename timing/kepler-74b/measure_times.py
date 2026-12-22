"""Second, separate implementation for Kepler-74 b (shares no code with core.py): unbinned 2-min data, batman evaluated directly with the
geometry of Wang et al. 2026 (Rp/R*=0.08904, b=0.696, T14=0.1284 d), linear+quadratic baselines, flat prior +-3 h, several apertures from raw
pixels, a model-free symmetry timing, and bootstrap by transit. -> k74_raw.json"""
import json,glob,numpy as np,batman,sys
P,T0=7.34071420,134.345774   # Kepler-only ephemeris (own fit); DR25 7.340714946/134.3457036 differs by <1 min here
M=1440.
pm=batman.TransitParams(); pm.t0=0; pm.per=P; pm.rp=.08904; pm.ecc=0; pm.w=90; pm.u=[.35,.22]; pm.limb_dark='quadratic'; b=.696
from scipy.optimize import brentq
def T14(a): i=np.arccos(b/a); return P/np.pi*np.arcsin(np.sqrt((1+pm.rp)**2-b*b)/a/np.sin(i))
pm.a=brentq(lambda a:T14(a)-.1284,3,60); pm.inc=np.degrees(np.arccos(b/pm.a)); xg=np.linspace(-.12,.12,4801); mg=batman.TransitModel(pm,xg,supersample_factor=5,exp_time=2/M).light_curve(pm)
mod=lambda x:np.interp(x,xg,mg,left=1,right=1)
D={}
for fn in sorted(glob.glob('k74pix/s*.npz')):
    z=np.load(fn); s=int(fn.split('s')[-1][:-4]); t=z['t']; F=np.nan_to_num(z['f'].astype(float)); yy,xx=np.mgrid[:11,:11]; r=np.hypot(xx-z['x0'],yy-z['y0']); q=(z['ql']==0)&np.isfinite(z['pdc'])&(z['pdc']!=0); L=dict(pdc=z['pdc'],sap=z['sap'],ap1=F[:,r<1.0].sum(1) if (r<1).sum()>1 else F[:,r<1.3].sum(1),ap15=F[:,r<1.6].sum(1),ap2=F[:,r<2.3].sum(1))
    n=np.round((t-T0)/P).astype(int)
    for e in np.unique(n):
        m=(n==e)&q; x=t[m]-T0-P*e; near=np.abs(x)<.35
        if near.sum()<200: continue
        D[(e,s)]=(x[near],{k:v[m][near]/np.nanmedian(v[m][near]) for k,v in L.items()})
def curve(x,f,g,deg,hw,freeA=True):
    """delta chi2 improvement vs no transit, depth scale A per shift; window fixed around -30 min"""
    c0=-30/M; w=(np.abs(x-c0)<hw)&np.isfinite(f); x,f=x[w],f[w]
    d=np.diff(f); sg=1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(2); ok=np.abs(f-np.median(f))<6*sg+.02; x,f=x[ok],f[ok]
    B=np.vander((x-c0)/hw,deg+1); Q,_=np.linalg.qr(B); y=f-Q@(Q.T@f); n=[];DD=[]
    for s in g: h=mod(x-s)-1; h=h-Q@(Q.T@h); n.append(h@y); DD.append(h@h)
    return np.array(n)/sg**2,np.array(DD)/sg**2,len(x)
g=np.arange(-180,181,1.)/M; out={}
def summarise(keys,lab,deg,hw):
    N=sum(C[(k,lab,deg,hw)][0] for k in keys); Q=sum(C[(k,lab,deg,hw)][1] for k in keys); G=np.where(N>0,N*N/Q,0); i=np.argmax(G); p=np.polyfit(g[max(i-6,0):i+7],G[max(i-6,0):i+7],2); t=-p[1]/2/p[0]; i0=np.argmin(abs(g)); return dict(dt=t*M,e=M/np.sqrt(-p[0]) if p[0]<0 else 99,snr=np.sqrt(G[i]),A=N[i]/Q[i],dchi_vs0=float((2*N[i]-Q[i])-(2*N[i0]-Q[i0])),A0=N[i0]/Q[i0])
C={}
for k,(x,L) in D.items():
    for lab in L:
        for deg,hw in ((1,.2),(2,.2),(2,.3)): 
            if lab!='pdc' and (deg,hw)!=(2,.3) and (deg,hw)!=(1,.2): continue
            r=curve(x,L[lab],g,deg,hw); C[(k,lab,deg,hw)]=r
# coverage: need data across [-75,+75] min both hypotheses
use=[k for k,(x,_) in D.items() if all(((x>a/M)&(x<c/M)).sum()>=.6*(c-a)/2 for a,c in ((-160,-100),(-100,-40),(-40,20),(20,70),(70,130)))]
print('transits with full coverage of both hypotheses',len(use),'of',len(D))
print('epoch sec  dt   e  snr depth/K  dchi2(best-0)  [pdc,quad .3d]'); rows=[]
for k in sorted(use):
    s=summarise([k],'pdc',2,.3); s2=summarise([k],'ap15',1,.2); rows.append([int(k[0]),k[1],T0+P*k[0]+s['dt']/M+2454833,s['dt'],s['e'],s['snr'],s['A'],s['dchi_vs0'],s2['dt'],s2['snr'],s['A0']]); print(k[0],k[1],'%.1f %.1f %.1f %.2f %.1f | own ap: %.1f %.1f | depth at 0: %.2f'%(s['dt'],s['e'],s['snr'],s['A'],s['dchi_vs0'],s2['dt'],s2['snr'],s['A0']))
out['transits']=rows
S={'2021':(40,41),'2022':(54,55),'2024':(73,83),'all':(40,83)}
rs=np.random.default_rng(3)
for y,(a,c) in S.items():
    K=[k for k in use if a<=k[1]<=c]; 
    for lab,deg,hw in (('pdc',2,.3),('pdc',2,.2),('pdc',1,.2),('sap',2,.3),('ap1',2,.3),('ap15',2,.3),('ap2',2,.3),('ap15',1,.2)):
        s=summarise(K,lab,deg,hw); bs=np.array([summarise([K[i] for i in rs.integers(0,len(K),len(K))],lab,deg,hw)['dt'] for _ in range(300)]); s['boot']=[float(np.percentile(bs,q)) for q in(16,50,84)]; s['P0']=float((bs>-5).mean()); out[f'{y}_{lab}_{deg}_{hw}']=s; print(y,lab,deg,hw,len(K),'dt %.1f+-%.1f snr %.1f A %.2f dchi2(best-0) %.0f boot %.0f/%.0f/%.0f frac>-5min %.3f'%(s['dt'],s['e'],s['snr'],s['A'],s['dchi_vs0'],*s['boot'],s['P0']))
# model-free: stacked light curve in 10-min bins and mirror symmetry
for y,(a,c) in S.items():
    X=[];Y=[]
    for k in use:
        if a<=k[1]<=c: x,L=D[k]; f=L['pdc']; o=(np.abs(x+30/M)>.09)&(np.abs(x)<.3); p=np.polyfit(x[o],f[o],2); X.append(x);Y.append(f/np.polyval(p,x))
    X=np.concatenate(X)*M;Y=np.concatenate(Y); ed=np.arange(-190,191,20); bm=[(Y[(X>=u)&(X<u+20)].mean()-1)*1e6 for u in ed[:-1]]; be=[Y[(X>=u)&(X<u+20)].std()/np.sqrt(((X>=u)&(X<u+20)).sum())*1e6 for u in ed[:-1]]; out['stack_'+y]=[(ed[:-1]+10).tolist(),bm,be]; print(y,'stack ppm',list(zip((ed[:-1]+10).tolist(),np.round(bm).astype(int).tolist())),'+-',round(np.mean(be)))
    c_=np.arange(-90,61,2.); 
    m=[ (lambda d:np.average(d,weights=None))([ (Y[(X>u-j-10)&(X<=u-j)].mean()-Y[(X<u+j+10)&(X>=u+j)].mean())**2 for j in range(0,90,10)]) for u in c_]; W=np.array([1-Y[np.abs(X-u)<64].mean() for u in c_]); print('   deepest 128-min box centred at',c_[np.argmax(W)],'min; box depth there %.0f, at 0: %.0f ppm'%(W.max()*1e6,W[np.argmin(abs(c_))]*1e6)); out['box_'+y]=float(c_[np.argmax(W)])
json.dump(out,open('k74_raw.json','w'),default=float)
