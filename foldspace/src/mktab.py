"""global table A(kind,rho,v) on v=u/(rho+1)-like stretched grid; used by fits and injections. checked by interpolation test."""
import sys; sys.path.insert(0,'/home/claude/foldspace/src')
import numpy as np, lens
RH=np.geomspace(.04,40,44); S={}
def grid(r):
    e=[0,1,2,abs(r-1),abs(r-2),r,r+1,r+2]; g=np.concatenate([np.linspace(0,r+6,420),np.geomspace(r+6,400,60)]+[x+s*np.geomspace(1e-4*max(r,.1),.3*max(r,.3),14) for x in e for s in (-1,1)])
    g=np.unique(g[(g>=0)&(g<=400)]); return np.interp(np.linspace(0,1,720),np.linspace(0,1,len(g)),g)
U=np.array([grid(r) for r in RH]); T=np.array([[lens.Avec(k,U[i],r) for i,r in enumerate(RH)] for k in 'ENP'])
np.savez('/home/claude/foldspace/out/tab.npz',RH=RH,U=U,T=T)
