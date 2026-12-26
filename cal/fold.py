"""Line fold on a cell map (cells of 32 voxels, about 0.28 to 0.30 mm). Same statistic as linefold2/final.py: strips of 4 cells, 4 mm running mean removed,
one sine of 4.5 to 8.5 mm, slope -6..+6 %, power over the mean power of the side bands. Null: the unit's own rows in 2.3 mm blocks, shuffled."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
SW=4; NW=128; SL=np.arange(-6,7)/100.
class WF:
    def __init__(s,h,mm,w=NW):
        s.h,s.w,s.ns,s.mm=h,w,w//SW,mm; L=h*mm; s.f=np.arange(1/16.,1/2.4,1/(4*L)); s.y=(np.arange(h)-(h-1)/2)*mm; s.E=np.exp(-2j*np.pi*s.y[:,None]*s.f).astype(np.complex64)
        s.x=(np.arange(s.ns)-(s.ns-1)/2)*SW*mm; s.ph=np.exp(2j*np.pi*SL[:,None,None]*s.x[None,:,None]*s.f).astype(np.complex64); s.inb=np.where((1/s.f>=4.5)&(1/s.f<=8.5))[0]; lf=np.log(s.f)
        d=np.abs(lf[s.inb][:,None]-lf[None]); W=((d>=.25)&(d<=.6)).astype(np.float32); s.W=(W/W.sum(1,keepdims=True)).T; s.b=int(round(2.3/mm)); s.nb=h//s.b
        s.Eb=np.exp(-2j*np.pi*(np.arange(s.b)*mm)[:,None]*s.f).astype(np.complex64); s.Es=np.exp(-2j*np.pi*s.y[:s.nb*s.b:s.b][:,None]*s.f).astype(np.complex64)
    def prof(s,A,M):
        m=M.reshape(s.h,s.ns,SW).sum(2).T.astype(np.float32); v=np.where(M,A,0).reshape(s.h,s.ns,SW).sum(2).T.astype(np.float32); g=4/s.mm
        b=gaussian_filter1d(v,g,axis=1,mode='constant')/np.maximum(gaussian_filter1d(m,g,axis=1,mode='constant'),1e-6); return np.where(m>=SW/2,v/np.maximum(m,1)-b,0).astype(np.float32)
    def ratio(s,C): return C[...,s.inb]/np.maximum(C@s.W,1e-12)
    def score(s,p):
        a=(p.astype(np.complex64)@s.E); S=np.einsum('skf,kf->sf',s.ph,a); R=s.ratio(np.abs(S)**2); i,j=np.unravel_index(R.argmax(),R.shape); f0=s.f[s.inb[j]]
        # score unchanged; period, slope and phase are read where the POWER peaks near that period (the ratio favours too steep slopes when the signal is strong)
        c=np.where(np.abs(np.log(s.f/f0))<=.06)[0]; k=np.abs(S[:,c])**2; i,j=np.unravel_index(k.argmax(),k.shape); q=c[j]; return float(R.max()),float(1/s.f[q]),float(SL[i]),float(np.angle(S[i,q])/2/np.pi)
    def null(s,p,n,rng):
        X=np.einsum('kbt,tf->kbf',p[:,:s.nb*s.b].reshape(s.ns,s.nb,s.b).astype(np.complex64),s.Eb,optimize=True); X=np.einsum('skf,kbf->sbf',s.ph,X,optimize=True); o=np.empty(n,np.float32)
        for i in range(n): o[i]=s.ratio(np.abs(np.einsum('sbf,bf->sf',X,s.Es[rng.permutation(s.nb)]))**2).max()
        return o
def one_sheet(xyz,M,step=32.,tol=1.5):
    """keep the largest piece whose neighbouring cells are also neighbours in space (wrap-jump guard)"""
    h,w=M.shape; i=np.arange(h*w).reshape(h,w); A=[];B=[]
    for a,b in((np.s_[:-1,:],np.s_[1:,:]),(np.s_[:,:-1],np.s_[:,1:])):
        d=np.sqrt(((xyz[a]-xyz[b])**2).sum(-1)); g=M[a]&M[b]&(d<step*tol); A.append(i[a][g]); B.append(i[b][g])
    A,B=np.concatenate(A),np.concatenate(B); c=connected_components(coo_matrix((np.ones(len(A),np.uint8),(A,B)),shape=(h*w,h*w)),directed=False)[1].reshape(h,w)
    if not M.any(): return M
    n=np.bincount(c[M]); return M&(c==n.argmax())
def phase_at(u,y,x):
    """line phase (cycles) of unit u at sheet position y (mm), x (mm); line crest where phase = 0"""
    return (u['phase']+(y-u['cy']-u['slope']*(x-u['cx']))/u['per'])%1
def same_lines(a,b,tol=1/6.,dper=.05):
    if abs(np.log(a['per']/b['per']))>dper: return False
    y,x=(a['cy']+b['cy'])/2,(a['cx']+b['cx'])/2; return abs((phase_at(a,y,x)-phase_at(b,y,x)+.5)%1-.5)<=tol
