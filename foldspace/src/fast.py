import numpy as np
_z=np.load('/home/claude/foldspace/out/tab.npz'); RH,U,T=_z['RH'],_z['U'],_z['T']; G,W=np.polynomial.legendre.leggauss(7)
def ir(rho): return int(np.clip(round((np.log(rho)-np.log(RH[0]))/(np.log(RH[1])-np.log(RH[0]))),0,len(RH)-1))
def A(k,i,u): return np.interp(u,U[i],T['ENP'.index(k)][i])        # beyond 400 constant: A-1<1e-5
def curve(k,i,t,u0,ex=0.):
    """t in tE, exposure ex in tE; exposure averaged A-1"""
    if ex<=0: return A(k,i,np.hypot(t,u0))-1
    tt=t[:,None]+ex/2*G; return (A(k,i,np.hypot(tt,u0))*W).sum(1)/2-1
