"""Precision after a simple PCA (common-mode) detrend, binned precision, and a crude box search for eclipses."""
import sys,numpy as np
z=np.load(sys.argv[1]); t=z['t']; F=z['F'].astype(float); med=z['med']; cov=z['cov']
use=(cov>0.9)&np.isfinite(med)
X=F[use]-1; X=np.where(np.isfinite(X),X,0)
br=med[use]>np.nanpercentile(med[use],80)
u,s,vt=np.linalg.svd(X[br]-X[br].mean(1,keepdims=True),full_matrices=False)
V=vt[:4]; coef=X@V.T; R=X-coef@V
def robust(a): return 1.4826*np.median(np.abs(a-np.median(a,1,keepdims=True)),1)
r0=robust(X); r1=robust(R)
nb=int(round((1/24)/np.median(np.diff(t))))  # 1 h bins
nbin=R.shape[1]//nb
Rb=R[:,:nbin*nb].reshape(R.shape[0],nbin,nb).mean(2); rb=robust(Rb)
m=med[use]
for lo,hi in [(1e5,1e9),(3e4,1e5),(1e4,3e4),(3e3,1e4)]:
    s_=(m>=lo)&(m<hi)
    print(f'{lo:.0e}-{hi:.0e} n={s_.sum()} raw {1e6*np.median(r0[s_]):.0f} ppm, PCA {1e6*np.median(r1[s_]):.0f} ppm, 1-h bins {1e6*np.median(rb[s_]):.0f} ppm (white-noise expectation {1e6*np.median(r1[s_])/np.sqrt(nb):.0f})')
# box search: running 1-h mean dips
k=nb; cs=np.cumsum(np.c_[np.zeros(len(R)),R],1); run=(cs[:,k:]-cs[:,:-k])/k
sig=-run.min(1)/(r1/np.sqrt(k)); depth=-run.min(1)
o=np.argsort(-sig)
print('epochs',R.shape[1],'span_d',round(t[-1]-t[0],2),'bin size',nb)
print('top dip candidates (index, flux, 1-h depth ppm, sigma):')
for i in o[:10]: print(i, round(float(m[i])), round(1e6*depth[i]), round(float(sig[i]),1))
print('n with >8 sigma 1-h dips:', int((sig>8).sum()), 'of', len(sig))
