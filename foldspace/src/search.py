"""One-time lensing search. Stage 1: matched filter with JOINT local quadratic baseline on raw flux (no detrending before it).
Stage 2: exotic template vs ordinary rivals, same joint baseline, chi2 difference. Everything in ppm-free relative flux."""
import sys; sys.path.insert(0,'/home/claude/foldspace/src')
import numpy as np, ctypes as C, pickle, fast
from scipy.optimize import minimize
L=C.CDLL('/home/claude/foldspace/src/engine2.so'); Pd=np.ctypeslib.ndpointer(float); Pf=np.ctypeslib.ndpointer(np.float32); Pi=np.ctypeslib.ndpointer(np.int32)
L.search.argtypes=[C.c_int,Pd,Pd,C.c_int,C.c_int,Pd,Pi,C.c_double,C.c_double,C.c_int,C.c_int,Pf,Pf,Pi]; L.signed_.argtypes=[C.c_int,Pd,Pd,C.c_int,Pd,Pf]
BANK=pickle.load(open('/home/claude/foldspace/out/bank.pkl','rb')); W=3.0; AMAX=1.1; MINFILL=.7
KEPD=0.02043358
CFG={'k':dict(dt=KEPD,T=2/24*1.4**np.arange(15)),      # 2 h .. 9.3 d
     't':dict(dt=1/48.,T=2/24*1.4**np.arange(10))}      # 2 h .. 1.7 d (13.7 d orbits)
_tc={}
def templates(dt,T):
    b=max(1,int(T/(8*dt))); d=b*dt; H=int(np.ceil(W*T/d)); key=(round(dt,6),round(T,6))
    if key not in _tc:
        tt=np.arange(-H,H+1)*d/T; X=np.vander(tt/W,3); Q=np.linalg.qr(X)[0]; out=[];kind=[];core=[]
        for k in 'EPN':
            for (_,rho,u0,D,pk) in BANK[k]:
                s=fast.curve(k,fast.ir(rho),tt*D,u0,d/T*D); out.append(s);kind.append(k);core.append(int(np.ceil(H/6)))
        _tc[key]=(b,d,H,np.ascontiguousarray(out,float),np.array(kind),np.array(core,np.int32))
    return _tc[key]
def load(path):
    """-> dict tel, list of segments (t0, y raw rel flux, w good) on a uniform grid; aux arrays on the same grid"""
    z=np.load(path); tel=path.split('/')[-1][0]; t,f,p,q,n=z['t'],z['f'].astype(float),z['p'].astype(float),z['q'],z['n']; dt=CFG[tel]['dt']; segs=[]
    if tel=='k': good=((q&1130799)==0)&np.isfinite(p)&(p!=0); keys=n
    else: good=q==0; keys=np.cumsum(np.r_[0,np.diff(t)>.4])*0+np.r_[0,np.cumsum(np.diff(t)>1.0)]
    for s in np.unique(keys):
        m=(keys==s)&good&np.isfinite(f)&(f!=0)
        if m.sum()<60: continue
        tt=t[m]; t0=tt[0]; i=np.round((tt-t0)/dt).astype(int); N=i[-1]+1; c=np.bincount(i,minlength=N).astype(float); g=c>=max(1,.5*np.median(c[c>0]))
        def grid(a,med=True):
            a=np.where(np.isfinite(a),a,0); v=np.bincount(i,a,minlength=N)/np.maximum(c,1); return v
        y=grid(f[m]); md=np.median(y[g])
        if md<=0: continue
        pp=grid(p[m]); mp=np.median(pp[g]); segs.append(dict(t0=t0,y=np.where(g,y/md,1),g=g,p=np.where(g,pp/mp if mp>0 else 1,1),x=grid(z['x'][m]),yc=grid(z['y'][m]),b=grid(z['b'][m])/md,n=int(n[m][0])))
    return tel,segs
def noise(y,g):
    d=np.diff(y)[g[1:]&g[:-1]]; 
    if len(d)<20: return np.inf
    return 1.4826*np.median(abs(d-np.median(d)))/np.sqrt(2)
def clean(y,g,sg):
    """drop single-bin outliers (cosmic rays): a point >6 sigma from both neighbours' mean while the neighbours agree"""
    g=g.copy(); m=np.zeros(len(y),bool); a=.5*(y[:-2]+y[2:]); m[1:-1]=(abs(y[1:-1]-a)>6*sg*1.22)&(abs(y[2:]-y[:-2])<4*1.41*sg)&g[1:-1]&g[2:]&g[:-2]; return g&~m
def rebin(y,g,b):
    if b==1: return y,g.astype(float)
    N=len(y)//b*b; c=g[:N].reshape(-1,b).sum(1).astype(float); s=(y[:N]*g[:N]).reshape(-1,b).sum(1); return np.where(c>0,s/np.maximum(c,1),1),np.where(c>=.5*b,c/b,0)
def stage1(tel,segs,key='y',thr=8.,sign=1,maxper=3):
    """returns list of peaks per segment-kind: (snr_norm,snr,kind,T,seg,tc,amp,itpl,R)"""
    dt=CFG[tel]['dt']; pk=[]
    for si,s in enumerate(segs):
        y=1+sign*(s[key]-1); sg=noise(y,s['g']); 
        if not np.isfinite(sg) or sg<=0: continue
        g=clean(y,s['g'],sg)
        for T in CFG[tel]['T']:
            b,d,H,tp,kind,core=templates(dt,T); yb,wb=rebin(y,g,b); n=len(yb)
            if n<2*H: continue
            yb=np.ascontiguousarray(yb-1); w=np.ascontiguousarray(wb*b/sg**2); K=len(tp)
            for kd in 'EPN':
                ix=np.where(kind==kd)[0]; o=np.empty(n,np.float32); a=np.empty(n,np.float32); ki=np.empty(n,np.int32)
                L.search(n,yb,w,K,H,tp,core,AMAX,MINFILL,int(ix[0]),int(ix[-1]+1),o,a,ki)
                q=np.empty(n,np.float32); r0=int(ix[0]); 
                j0=int(np.argmax(o)); 
                if o[j0]<thr: continue
                L.signed_(n,yb,w,H,tp[ki[j0]].copy(),q); v=q[(q!=0)]; R=max(1.,1.4826*np.median(abs(v-np.median(v)))) if len(v)>30 else 1.
                o=o/R
                for _ in range(maxper):
                    j=int(np.argmax(o))
                    if o[j]<thr: break
                    v2=abs(q)/R; far=abs(np.arange(n)-j)>H/W*2; nrep=int(((v2>.5*o[j])&far&(v2>=np.roll(v2,1))&(v2>=np.roll(v2,-1))).sum())
                    pk.append((float(o[j]),float(o[j]*R),kd,float(T),si,float(s['t0']+(j*b+(b-1)/2)*dt),float(a[j]),int(ki[j]),float(R),nrep)); o[max(0,j-H//2):j+H//2+1]=0
    return pk
def dedupe(pk):
    pk=sorted(pk,reverse=True); out=[]
    for p in pk:
        if not any(p[2]==q[2] and p[4]==q[4] and abs(p[5]-q[5])<max(p[3],q[3]) for q in out): out.append(p)
    return out
# ---------- stage 2
def lsq(M,X,y,w,lo=0,hi=np.inf):
    """best chi2 for y = X c + a*M with lo<=a<=hi. M: (m,n) shapes"""
    sw=np.sqrt(w); Q=np.linalg.qr(X*sw[:,None])[0]; r=y*sw; r=r-Q@(Q.T@r); c0=r@r; Mw=M*sw; Mr=Mw-(Mw@Q)@Q.T; D=(Mr*Mr).sum(1)+1e-300; N=Mr@r; a=np.clip(N/D,lo,hi); return c0-2*a*N+a*a*D,a
def window(s,tc,T,dt,key='y',sign=1,wn=3.,sgR=1.):
    y=1+sign*(s[key]-1); sg=noise(y,s['g']); g=clean(y,s['g'],sg); b=max(1,int(T/(16*dt))); yb,wb=rebin(y,g,b); t=s['t0']+(np.arange(len(yb))*b+(b-1)/2)*dt
    m=(abs(t-tc)<wn*T)&(wb>0); return t[m]-tc,yb[m]-1,wb[m]*b/(sg*sgR)**2,b*dt
def nm(f,x0s,dx,n=140):
    best=None
    for x0 in x0s:
        S=np.vstack([x0]+[np.array(x0)+np.eye(len(x0))[i]*dx[i] for i in range(len(x0))]); r=minimize(f,x0,method='Nelder-Mead',options=dict(initial_simplex=S,maxfev=n,xatol=1e-4,fatol=1e-2))
        if best is None or r.fun<best.fun: best=r
    return best
def fits(t,y,w,ex,T,kinds='ENP',rivals=True,amin=.3):
    """returns dict name->(chi2,params). exotic a in [amin,1.05]"""
    X=np.vander(t/(3*T),3); out={}; h=max(ex,1e-9)
    t0g=np.array([-.3,-.15,0,.15,.3])*T
    for k in kinds:
        cand=[]
        for i in range(2,len(fast.RH),4):
            r=fast.RH[i]
            for u0 in np.array([0,.5,.85,1.02])*(r+ (1. if k!='N' else 2.)):
                hw=np.sqrt(max((r+(1.5 if k!='N' else 2.3))**2-u0*u0,.3))   # half duration in tE
                for sc in (.6,1.,1.6):
                    tE=T/2/hw*sc; M=np.array([fast.curve(k,i,(t-q)/tE,u0,h/tE) for q in t0g]); c,a=lsq(M,X,y,w,amin,1.05); j=c.argmin(); cand.append((c[j],i,t0g[j],np.log(tE),u0))
        cand.sort(key=lambda z:z[0]); best=None; seen=set()
        for c,i,q,lt,u0 in cand[:12]:
            if i in seen: continue
            seen.add(i)
            if len(seen)>3: break
            for ii in (i-2,i,i+2):
                if not 0<=ii<len(fast.RH): continue
                f=lambda z:lsq(fast.curve(k,ii,(t-z[0])/np.exp(z[1]),abs(z[2]),h/np.exp(z[1]))[None],X,y,w,amin,1.05)[0][0] if abs(z[1])<20 else 1e30
                r=nm(f,[(q,lt,u0)],(.1*T,.15,.15*(fast.RH[ii]+.5)),110)
                if best is None or r.fun<best[0]: best=(float(r.fun),ii,*map(float,r.x))
        ii=best[1]; a=lsq(fast.curve(k,ii,(t-best[2])/np.exp(best[3]),abs(best[4]),h/np.exp(best[3]))[None],X,y,w,amin,1.05)[1][0]
        out[k]=(best[0],dict(rho=float(fast.RH[ii]),t0=best[2],tE=float(np.exp(best[3])),u0=abs(best[4]),amp=float(a)))
    if not rivals: return out
    fine=np.linspace(-.5,.5,5)*h if h<.5*T else np.linspace(-.5,.5,9)*h
    av=lambda g,q:np.mean([g(t+d-q) for d in fine],0)
    inf=np.inf
    def fam(name,g,x0s,dx,n=160):
        f=lambda z:lsq(av(lambda x:g(x,z),z[0])[None],X,y,w,-inf,inf)[0][0]; r=nm(f,x0s,dx,n); out[name]=(float(r.fun),[float(v) for v in r.x])
    ex_=lambda v:np.exp(np.clip(v,-30,30))
    fam('trap',lambda x,z:np.maximum(0,1-np.minimum(1,abs(x)/ex_(z[1]))**ex_(z[2])),[(q,np.log(T*s),p) for q in (-.2*T,0,.2*T) for s in (.35,.6,1.) for p in (.7,2.)],(.1*T,.2,.4))
    fam('flare',lambda x,z:np.where(x<0,ex_(x/ex_(z[1])),ex_(-x/ex_(z[2]))),[(q,np.log(T*r),np.log(T*d)) for q in (-.3*T,0,.3*T) for r,d in ((.05,.3),(.3,.05),(.2,.2))],(.1*T,.4,.4))
    fam('step',lambda x,z:(x>0)*ex_(-x/ex_(z[1])),[(q,np.log(T*d)) for q in (-.5*T,-.25*T,0,.25*T,.5*T) for d in (.3,1.,5.,50.)],(.05*T,.4),90)
    fam('gauss',lambda x,z:ex_(-.5*(x/ex_(z[1]))**2),[(q,np.log(T*s)) for q in (-.2*T,0,.2*T) for s in (.12,.25,.5)],(.1*T,.2),90)
    # stellar variability: sinusoid (phase linear -> two columns) of free period
    f=lambda z:lsq(np.zeros((1,len(t))),np.c_[X,np.cos(6.283185*t/ex_(z[0])),np.sin(6.283185*t/ex_(z[0]))],y,w)[0][0]; r=min((nm(f,[(np.log(T*s),)],(.1,),40) for s in (.7,1.,1.5,2.2,3.5)),key=lambda r:r.fun); out['sin']=(float(r.fun),[float(r.x[0])])
    return out
# ---------- C version of fits (same grid, same starts; python version kept as fits_py for the cross check)
fits_py=fits
Lc=C.CDLL('/home/claude/foldspace/src/fitc.so'); _U=np.ascontiguousarray(fast.U,float); _T=np.ascontiguousarray(fast.T,float); Lc.settab.argtypes=[C.c_int,C.c_int,Pd,Pd,Pd,Pd]; Lc.settab(len(fast.RH),_U.shape[1],_U,_T,fast.G.copy(),fast.W.copy())
Lc.scan.argtypes=[C.c_int,C.c_int,Pd,Pd,Pd,C.c_double,C.c_double,C.c_double,C.c_double,C.c_int,Pd,Pd]; Lc.nmfit.restype=C.c_double; Lc.nmfit.argtypes=[C.c_int,C.c_int,C.c_int,Pd,Pd,Pd]+[C.c_double]*4+[C.c_int,Pd,Pd,C.c_int,C.POINTER(C.c_double)]
def fits(t,y,w,ex,T,kinds='ENP',rivals=True,amin=.3):
    t,y,w=[np.ascontiguousarray(a,float) for a in (t,y,w)]; n=len(t); h=max(ex,1e-9); out={}
    def go(fam,i,x0,dx,mf,lo=-np.inf,hi=np.inf):
        x=np.array(x0,float); x=np.r_[x,np.zeros(3-len(x))]; a=C.c_double(); c=Lc.nmfit(fam,i,n,t,y,w,h,T,lo,hi,len(x0),x,np.r_[np.array(dx,float),np.zeros(3-len(dx))],mf,C.byref(a)); return c,x[:len(x0)],a.value
    for k in kinds:
        fam='ENP'.index(k); pts=[]
        for i in range(2,len(fast.RH),3):
            r=fast.RH[i]; l=2.3 if k=='N' else 1.5; e=2. if k=='N' else 1.
            for u0 in np.array([0,.3,.6,.85,1.02])*(r+e):
                hw=np.sqrt(max((r+l)**2-u0*u0,.3))
                for sc in (.45,.65,.9,1.25,1.7):
                    for q in (-.3,-.15,0,.15,.3): pts.append((i,q*T,np.log(T/2/hw*sc),u0))
        pts=np.array(pts,float); o=np.empty(len(pts)); Lc.scan(fam,n,t,y,w,h,T,amin,1.05,len(pts),pts,o); best=None; seen=[]
        for j in np.argsort(o):
            i=int(pts[j,0])
            if seen.count(i)>=2: continue
            seen.append(i)
            if len(seen)>10: break
            for ii in {max(0,i-1),i,min(len(fast.RH)-1,i+1)}:
                r=go(fam,ii,pts[j,1:],(.1*T,.15,.15*(fast.RH[ii]+.5)),220,amin,1.05)
                if best is None or r[0]<best[0]: best=(r[0],ii,r[1],r[2])
        out[k]=(best[0],dict(rho=float(fast.RH[best[1]]),t0=float(best[2][0]),tE=float(np.exp(best[2][1])),u0=float(abs(best[2][2])),amp=best[3]))
    if not rivals: return out
    lg=np.log
    R={'trap':(3,[(q,lg(T*s),p) for q in (-.2*T,0,.2*T) for s in (.35,.6,1.) for p in (0.,.7,2.)],(.1*T,.2,.4)),
       'flare':(4,[(q,lg(T*r),lg(T*d)) for q in (-.4*T,-.2*T,0,.2*T,.4*T) for r,d in ((.02,.3),(.3,.02),(.2,.2),(.05,1.),(1.,.05))],(.1*T,.4,.4)),
       'step':(5,[(q,lg(T*d)) for q in np.linspace(-1,1,17)*.8*T for d in (.3,1.,5.,50.)],(.05*T,.4)),
       'gauss':(6,[(q,lg(T*s)) for q in (-.2*T,0,.2*T) for s in (.12,.25,.5)],(.1*T,.2)),
       'sin':(7,[(lg(T*s),) for s in (.5,.7,1.,1.5,2.2,3.5)],(.1,))}
    for a,(fam,x0s,dx) in R.items():
        b=min((go(fam,0,x,dx,260) for x in x0s),key=lambda r:r[0]); out[a]=(b[0],[float(v) for v in b[1]])
    return out
