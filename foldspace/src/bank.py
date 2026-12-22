"""Greedy template bank per kind; shapes in units where the 95%-energy duration (after local baseline) = 1."""
import sys; sys.path.insert(0,'/home/claude/foldspace/src')
import numpy as np, lens, pickle
W=3.0          # half window in units of T
def dur95(k,rho,u0):
    sp=4*(max(rho,1)+1.5); t=np.linspace(-sp,sp,1601); s=lens.curve(k,t,u0,rho)-1
    X=np.vstack([np.ones_like(t),(t/sp)**2]).T; r=s-X@np.linalg.lstsq(X,s,rcond=None)[0]
    c=np.cumsum(r*r); c/=c[-1]; return t[np.searchsorted(c,.975)]-t[np.searchsorted(c,.025)]
def shape(k,rho,u0,D,tt,ex):   # tt in units of T; ex exposure in units of T
    return lens.curve(k,tt*D,u0,rho,ex*D,ns=9)-1
def build(match=.94,seed=3,n=250):
    rng=np.random.default_rng(seed); tt=np.linspace(-W,W,241); X=np.vstack([np.ones_like(tt),tt,tt*tt]).T; Q=np.linalg.qr(X)[0]; B={}
    for k in 'EPN':
        B[k]=[]; V=[]
        for i in range(n):
            rho=[.1,.3,.6,1,1.5,2,3,4.5,7,10][i%10]
            lim=rho+2.0 if k!='N' else rho+2.3
            u0=[0,.25,.5,.75,.95][(i//10)%5]*lim if i<50 else rng.uniform(0,lim)
            D=dur95(k,rho,u0); s=shape(k,rho,u0,D,tt,1/20.); s=s-Q@(Q.T@s); nn=np.sqrt((s*s).sum())
            pk=abs(shape(k,rho,u0,D,tt,1/20.)).max()
            if pk<2e-3: continue           # full unblended signal below 0.2%: never detectable at SNR 10 for most stars
            s=s/nn
            if not V or max(float(v@s) for v in V)<match: V.append(s); B[k].append((k,rho,u0,D,pk))
            if i>=60 and i%50==49 and False: break
        print(k,len(B[k]),flush=True)
    return B
if __name__=='__main__':
    B=build(); pickle.dump(B,open('/home/claude/foldspace/out/bank.pkl','wb')); 
    for k in B:
        for b in B[k]: print(b)
