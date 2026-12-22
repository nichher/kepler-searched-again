"""run.py kep|tess START N OUT : fetch -> search (real, flipped, scrambled) + injections -> jsonl; light curves are deleted after use."""
import sys,os,json,time,zlib; sys.path.insert(0,'/home/claude/foldspace/src')
import numpy as np, search as S, fetch as F, fast, concurrent.futures as cf
THR=10.; NTOP=4; NREP=2
def key(tel): return 'p' if tel=='k' else 'y'       # Kepler: PDCSAP for detection, SAP must agree. TESS QLP: raw SAP only.
def chi(M,X,y,w): c,a=S.lsq(M[None],X,y,w,-np.inf,np.inf); return c[0],a[0]
def vet(tel,s,p,sign=1):
    sn,_,kd,T,si,tc,amp,it,R,_n=p; dt=S.CFG[tel]['dt']; k=key(tel); t,y,w,ex=S.window(s,tc,T,dt,k,sign,sgR=R)
    if len(t)<12: return None
    o=dict(S=sn,kind=kd,T=T,seg=s['n'],tc=tc,R=R,n=len(t)); E=S.fits(t,y,w,ex,T,kd,rivals=False); c,q=E[kd]; X=np.vander(t/(3*T),3); base=S.lsq(np.zeros((1,len(t))),X,y,w)[0][0]
    m=fast.curve(kd,fast.ir(q['rho']),(t-q['t0'])/q['tE'],q['u0'],ex/q['tE']); o.update(chi=c,base=base,**{'q_'+a:b for a,b in q.items()})
    def reg(series):
        z=dict(s); z['tmp']=1+series; tt,yy,ww,_=S.window(z,tc,T,dt,'tmp',1,sgR=1.); mm=np.interp(tt,t,m); XX=np.vander(tt/(3*T),3)
        if len(tt)<12 or not np.isfinite(ww).all(): return 0.,0.
        c1,a=chi(mm,XX,yy,ww); c0=S.lsq(np.zeros((1,len(tt))),XX,yy,ww)[0][0]; return float(a),float(np.sign(a)*np.sqrt(max(c0-c1,0)/max(1,c1/max(1,len(tt)-4))))
    if tel=='k': a,ss=reg(sign*(s['y']-1)); o.update(sap_ratio=a/q['amp'],sap_S=ss)
    b=max(1,int(T/(16*dt))); yb,wb=S.rebin(s['b'],s['g'],b); tb=s['t0']+(np.arange(len(yb))*b+(b-1)/2)*dt-tc; B=np.interp(t,tb[wb>0],yb[wb>0]); B=B-B.mean()
    XB=np.c_[X,B/(np.std(B)+1e-12)]; Z=np.zeros((1,len(t))); e0=S.lsq(Z,X,y,w)[0][0]-chi(m,X,y,w)[0]; e1=S.lsq(Z,XB,y,w)[0][0]-chi(m,XB,y,w)[0]; o['bkg_keep']=float(e1/max(e0,1e-9))
    o['cx'],o['cxS']=reg(s['x']-np.median(s['x'][s['g']])); o['cy'],o['cyS']=reg(s['yc']-np.median(s['yc'][s['g']]))
    G=S.fits(t,y,w,ex,T,''.join(x for x in 'ENP' if x!=kd)); kk='E' if kd=='N' else 'N'
    if G[kk][0]<c: o.update(kind2=kk,chi=G[kk][0],**{'q_'+a:b for a,b in G[kk][1].items()})
    riv={a:v[0] for a,v in G.items() if a not in 'EN'}; o['riv']={a:round(v,2) for a,v in riv.items()}; b=min(riv,key=riv.get); o['best_riv']=b
    o['chinu']=o['chi']/max(1,len(t)-7); o['D']=(riv[b]-o['chi'])/max(1,o['chinu']); return o
def choose(pk):
    """distinct-in-time list over all kinds; E/N triggers only, few repeats, top NTOP"""
    d=[]
    for p in sorted(pk,reverse=True):
        if not any(p[4]==q[4] and abs(p[5]-q[5])<max(p[3],q[3]) for q in d): d.append(p)
    out=[]
    for p in d[:12]:
        if p[0]<THR: break
        en=[q for q in pk if q[2] in 'EN' and q[4]==p[4] and abs(q[5]-p[5])<max(p[3],q[3])]
        nsim=sum(q[0]>=.5*p[0] for q in d)-1
        if en and nsim<=NREP: out.append((max(en),nsim))
    return out[:NTOP],d
def searchall(tel,segs,sign=1,pk=None,only=None):
    pk=S.stage1(tel,segs,key(tel),8.,sign) if pk is None else pk; ch,d=choose(pk); r=[]
    for e,ns in ch:
        if only and not(e[4]==only[0] and abs(e[5]-only[1])<max(e[3],only[2])): continue
        o=vet(tel,segs[e[4]],e,sign)
        if o: o['nsim']=ns; r.append(o)
    return pk,d,r
def scramble(segs,k,rng):
    from scipy.ndimage import median_filter
    out=[]
    for s in segs:
        z=dict(s); y=np.interp(np.arange(len(s['g'])),np.where(s['g'])[0],s[k][s['g']]); r=y-median_filter(y,97,mode='nearest'); n=6; N=len(y)//n*n; o=rng.permutation(N//n); ix=(o[:,None]*n+np.arange(n)).ravel(); y2=np.ones(len(y)); g2=s['g'].copy(); y2[:N]=1+r[:N][ix]; g2[:N]=s['g'][:N][ix]; z[k]=np.where(g2,y2,1); z['y']=z[k]; z['g']=g2; out.append(z)
    return out
def shape(kind,q,t,dt):
    if kind in 'ENP': return fast.curve(kind,fast.ir(q['rho']),(t-q['t0'])/q['tE'],q['u0'],dt/q['tE'])
    x=t[:,None]+dt/2*fast.G-q['t0']
    if kind=='T':   # transit: small dark disc, quadratic limb darkening, NO shoulders
        z=np.sqrt((x/(q['T']/2))**2*(1-q['b']**2)+q['b']**2); mu=np.sqrt(np.clip(1-z*z,0,1)); return -((q['d']*np.where(z<1,1-.4*(1-mu)-.25*(1-mu)**2,0))*fast.W).sum(1)/2
    return ((q['d']*np.where(x>0,np.exp(-np.clip(x,0,None)/q['T']),0))*fast.W).sum(1)/2      # F: flare
def inject(tel,segs,pk,kind,rng):
    dt=S.CFG[tel]['dt']; L=np.array([len(s['g']) for s in segs]); si=int(rng.choice(len(segs),p=L/L.sum())); s=segs[si]; t0=s['t0']+rng.uniform(0,L[si])*dt; Tm=(6. if tel=='k' else 1.5); T=float(np.exp(rng.uniform(np.log(2.5/24),np.log(Tm)))); t=s['t0']+np.arange(L[si])*dt; q=dict(t0=t0); sg=S.noise(s[key(tel)],s['g'])
    if kind in 'ENP':
        l=2.3 if kind=='N' else 1.5; rho=float(np.exp(rng.uniform(np.log(.1),np.log(20)))); u0=float(rng.uniform(0,rho+l)); hw=np.sqrt(max((rho+l)**2-u0*u0,.3)); q.update(rho=float(fast.RH[fast.ir(rho)]),u0=u0,tE=T/2/hw)
    else: q.update(T=T,b=float(rng.uniform(0,.9)),d=min(.5,float(np.exp(rng.uniform(np.log(10),np.log(100))))*sg/np.sqrt(T/dt)))
    m=shape(kind,q,t,dt); z=dict(s); z['y']=s['y']*(1+m); z['p']=s['p']*(1+m)
    w=(abs(t-t0)<3*T)&s['g']; se=0.
    if w.sum()>12: X=np.vander((t[w]-t0)/(3*T),3); r=m[w]-X@np.linalg.lstsq(X,m[w],rcond=None)[0]; se=float(np.sqrt((r*r).sum())/sg)
    sg2=list(segs); sg2[si]=z; new=[p[:4]+(si,)+p[5:] for p in S.stage1(tel,[z],key(tel),8.)]; pk2=[p for p in pk if p[4]!=si]+new
    r=searchall(tel,sg2,pk=pk2,only=(si,t0,T))[2]; near=[p[0] for p in new if abs(p[5]-t0)<max(T,p[3])]
    return dict(ik=kind,q=q,T=T,dep=float(abs(m).max()),Sexp=se,Srec=max(near) if near else 0.,pk=max(r,key=lambda o:o['S']) if r else None)
def star(path,tel,sid,nex,nord):
    t=time.process_time(); rng=np.random.default_rng(zlib.crc32(sid.encode())+7); tel,segs=S.load(path)
    if not segs: return dict(id=sid,bad=1)
    out=dict(id=sid,nseg=len(segs),days=float(sum(s['g'].sum() for s in segs)*S.CFG[tel]['dt']),sig=float(np.median([S.noise(s[key(tel)],s['g']) for s in segs])))
    pk,d,r=searchall(tel,segs); out['real']=r; out['times']=[(round(p[5],2),round(p[3],2),segs[p[4]]['n'],round(p[0],1)) for p in d if p[0]>=8]; out['P']=[tuple(p[:6]) for p in pk if p[2]=='P' and p[0]>=THR][:3]
    out['flip']=searchall(tel,segs,-1)[2]; out['scr']=searchall(tel,scramble(segs,key(tel),rng))[2] if tel=='t' or rng.random()<.35 else None
    out['inj']=[inject(tel,segs,pk,k,rng) for k in list(rng.permutation(list('EENNP')))[:nex]+list(rng.permutation(list('TTF')))[:nord]]; out['sec']=round(time.process_time()-t,1); return out
def job(a):
    tel,path,sid,keep=a
    try: r=star(path,tel,sid,*((2,2) if tel=='t' else (1,1)))
    except Exception as e: r=dict(id=sid,err=repr(e)[:200])
    if not keep and os.path.exists(path): os.remove(path)
    return r
if __name__=='__main__':
    import multiprocessing as mp
    a,n,out=int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; keep=len(sys.argv)>5; K,T=F.lists(); tel=sys.argv[1][0]; L=(K if tel=='k' else T)[a:a+n]; done={json.loads(l)['id'] for l in open(out)} if os.path.exists(out) else set()
    nm=lambda x:f'k{x}' if tel=='k' else f't{x[0]}_{x[1]}'; L=[x for x in L if nm(x) not in done]; CH=40
    with mp.Pool(int(os.environ.get('NP','2'))) as P, cf.ThreadPoolExecutor(8) as ex:
        for c in range(0,len(L),CH):
            cur=list(ex.map(F.kep if tel=='k' else F.tess,L[c:c+CH])); J=[(tel,F.D+nm(x)+'.npz',nm(x),keep) for x,ok in zip(L[c:c+CH],cur) if ok]
            with open(out,'a') as f:
                for x,ok in zip(L[c:c+CH],cur):
                    if not ok: f.write(json.dumps(dict(id=nm(x),miss=1))+'\n')
                for r in P.imap_unordered(job,J): f.write(json.dumps(r,default=float)+'\n'); f.flush()
