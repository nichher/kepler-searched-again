"""Finite-source light curves. kinds: 'E' Ellis wormhole, 'N' negative point mass, 'P' positive point mass.
All lengths in angular Einstein radii. y = source-lens separation, rho = source radius.
Ellis lens eq. (Abe 2010 eq 8-9): beta=th-1/th^2 (th>0), beta=th+1/th^2 (th<0).
N: beta=th+1/th (Safonova+ 2001)   P: beta=th-1/th."""
import numpy as np
LD=(0.40,0.25)                       # quadratic limb darkening (solar-type, Kepler/TESS-like)
GX,GW=np.polynomial.legendre.leggauss(24)
def Apt(k,y):
    y=np.asarray(y,float)
    if k=='P': return (y*y+2)/(y*np.sqrt(y*y+4))
    if k=='N':
        o=np.zeros_like(y); m=y>2; q=y[m]; o[m]=(q*q-2)/(q*np.sqrt(q*q-4)); return o
    # Ellis: solve monotone branches by Newton. outer th^3-b th^2-1=0 (th>=1); inner s=-th: s^3+b s^2-1=0 (0<s<=1)
    th=np.maximum(1+y/3,y); s=1/np.sqrt(1+y)
    for _ in range(40):
        th=th-(th**3-y*th**2-1)/(3*th**2-2*y*th)
        s=s-(s**3+y*s**2-1)/(3*s**2+2*y*s)
    # A=|th/b dth/db|; db/dth = 1+2/th^3 (outer); inner b=-s+1/s^2, |db/ds|=1+2/s^3
    return th/(y*(1+2/th**3))+s/(y*(1+2/s**3))
def I(r2):
    mu=np.sqrt(np.clip(1-r2,0,1)); return 1-LD[0]*(1-mu)-LD[1]*(1-mu)**2
FN=np.pi*(1-LD[0]/3-LD[1]/6)          # disc flux for unit radius
PX,PW=np.polynomial.legendre.leggauss(40)
def _ring(u,y,rho):
    """integral of I over angle on ring of radius y about the lens"""
    if u<1e-12: return 2*np.pi*I((y/rho)**2)*(y<rho)
    c=(u*u+y*y-rho*rho)/(2*u*np.maximum(y,1e-300)); pm=np.arccos(np.clip(c,-1,1))
    # phi = pm*sin(pi/2 * x) softens the sqrt limb
    x=(PX+1)/2; ph=pm[:,None]*np.sin(np.pi/2*x)[None,:]; w=pm[:,None]*(np.pi/2*np.cos(np.pi/2*x)*PW/2)[None,:]
    r2=(u*u+y[:,None]**2-2*u*y[:,None]*np.cos(ph))/rho**2
    return 2*(I(r2)*w).sum(1)
def Afs(k,u,rho):
    """finite source magnification, scalar u"""
    u=abs(float(u))
    if rho<=0: return float(Apt(k,np.array([max(u,1e-9)]))[0])
    lo=max(0,u-rho); hi=u+rho; br=[lo,hi]
    for b in (abs(rho-u),u,2.0 if k=='N' else 1.0,1.5,2.5,0.3,0.05,4,8):
        if lo<b<hi: br.append(b)
    br=np.unique(br); br=np.unique(np.concatenate([np.linspace(a,b,4) for a,b in zip(br[:-1],br[1:])])); t=0.
    for a,b in zip(br[:-1],br[1:]):
        if k=='N':
            if b<=2: continue
            a=max(a,2.); ta,tb=np.arccosh(a/2),np.arccosh(b/2); g=(ta+tb)/2+(tb-ta)/2*GX; y=2*np.cosh(g)
            t+=((tb-ta)/2*GW*(y*y-2)*_ring(u,y,rho)).sum()
        else:
            # y=a+(b-a)*(1-cos)/2 clusters nodes at ends
            z=(GX+1)/2; y=a+(b-a)*(1-np.cos(np.pi*z))/2; w=(b-a)*np.pi/2*np.sin(np.pi*z)*GW/2
            t+=(w*y*Apt(k,y)*_ring(u,y,rho)).sum()
    return t/(FN*rho**2)
def curve(k,t,u0,rho,texp=0.,ns=15):
    """t in units of tE; texp in the same units; exposure averaged"""
    ut=np.linspace(0,max(6,abs(t).max()+texp),1); 
    if texp>0:
        g,w=np.polynomial.legendre.leggauss(ns); tt=t[:,None]+texp/2*g[None,:]; W=w/2
    else: tt=t[:,None]; W=np.ones(1)
    u=np.hypot(tt,u0); f=table(k,rho,u.max()); return (f(u)*W).sum(1)
_T={}
import ctypes as _c
_L=_c.CDLL('/home/claude/foldspace/src/lensc.so'); _P=np.ctypeslib.ndpointer(float)
_L.setgl.argtypes=[_c.c_int,_P,_P,_c.c_int,_P,_P]; _L.setgl(24,GX,GW,40,PX,PW); _L.Avec.argtypes=[_c.c_int,_c.c_int,_P,_c.c_double,_P]
def Avec(k,u,rho):
    u=np.ascontiguousarray(u,float); o=np.empty_like(u); _L.Avec('ENP'.index(k),len(u),u,float(rho),o); return o
def table(k,rho,um):
    um=max(um,rho+12.)*1.001; key=(k,round(float(rho),8))
    if key in _T and _T[key][0][-1]>=um: g,v=_T[key]
    else:
        e=[rho,2.,abs(rho-2),rho+2,1.,rho+1,abs(rho-1),0.]
        g=np.unique(np.concatenate([np.linspace(0,min(um,rho+8),500),np.geomspace(rho+8,um,60) if um>rho+8 else [um]]+[x+s*np.geomspace(1e-4*max(rho,.1),max(rho,.3)*.3,18) for x in e for s in (-1,1)]))
        g=g[(g>=0)&(g<=um)]; v=Avec(k,g,rho); _T[key]=(g,v)
    return lambda u:np.interp(u,g,v)
