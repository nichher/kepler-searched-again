"""Same rate code, other surveys. 95% limits (3 expected events), 100% efficiency. SNR 10 = something is seen; SNR 80 = shape can be told from ordinary events. Uniform lens density."""
import sys,json; sys.path.insert(0,'./src')
import numpy as np, os; os.chdir('.')
import feas as Q
rng=np.random.default_rng(4); N=600
def cd(sig,npd,fl): return np.c_[tuple(np.hypot(sig/np.sqrt(npd*h/24),fl)*1e6 for h in (3,6,12))]
def mix(f):
    a=np.array(f)[rng.choice(len(f),N,p=np.array([x[0] for x in f])/sum(x[0] for x in f))]; return a[:,1]*np.exp(rng.normal(0,.15,N)),a[:,2]*np.exp(rng.normal(0,.12,N)),a[:,3]
# f = (fraction of stars, radius Rsun, distance pc, noise per epoch)
Sv={'Roman':dict(f=[(.006,10,8000,.002),(.018,3,8000,.003),(.135,1.2,8000,.006),(.30,.8,8000,.02),(.54,.5,8000,.07)],npd=119,fl=2e-4,n=2.1e8,yr=6*70.5/365.25,dmin=.7,dmax=480),
 'OGLE-IV':dict(f=[(.05,10,8000,.008),(.15,2,8000,.03),(.8,1.1,8000,.12)],npd=1.5,fl=3e-3,n=3.5e8,yr=8*.65,dmin=48,dmax=24*150),
 'MOA-II':dict(f=[(.15,10,8000,.01),(.35,2,8000,.04),(.5,1.1,8000,.15)],npd=10,fl=4e-3,n=5e7,yr=9*.6,dmin=8,dmax=24*100)}
res=[]
for nm,s in Sv.items():
    R,D,sg=mix(s['f']); c=cd(sg,s['npd'],s['fl'])
    for k,Z in (('E',10.**np.arange(0,8)),('N',10.**np.arange(-8,1.))):
        for z in Z:
            o=dict(survey=nm,kind=k,size=z)
            for snr in (10,80):
                a,d=Q.rate(k,z,R,D,c,220.,s['dmin'],s['dmax'],snr=snr); L=a.mean()*s['n']*s['yr']; o[f'n{snr}']=3/L if L>0 else None; o[f'd{snr}']=d[1]
            res.append(o); print(nm,k,'%.0e'%z,*[('%.2g'%o[f'n{x}'] if o[f'n{x}'] else '-') for x in (10,80)],'dur h %.3g'%o['d10'],flush=True)
json.dump(res,open('out/compare.json','w'),default=float)
