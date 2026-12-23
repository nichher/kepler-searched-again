"""pair.py A B -> candidates present on both plates, absent from Gaia. Local astrometric refinement against Gaia."""
import sys,numpy as np,json,glob,os
from scipy.spatial import cKDTree
from ext import H,D
def uv(r,d): r,d=np.radians(r),np.radians(d); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
def inv(u): u=u/np.linalg.norm(u,axis=-1,keepdims=True); return np.degrees(np.arctan2(u[...,1],u[...,0]))%360,np.degrees(np.arcsin(u[...,2]))
AS=np.degrees(1)*3600
def gaia(ra,de,rad,yr,deep=False):
    c=uv(ra,de); G=[]
    for f in sorted(glob.glob(os.environ.get('HP_GAIA','/dev/shm/hp/gp')+'/[0-9][0-9][0-9].npy')):
        g=np.load(f); G.append(g[(uv(g['ra'],g['de'])@c)>np.cos(np.radians(rad))])
    if deep:
        import gaiadeep; from gaiaall import slices
        for k in slices(ra,de,rad): g=gaiadeep.read(k); G.append(g[(uv(g['ra'],g['de'])@c)>np.cos(np.radians(rad))])
    g=np.concatenate(G); dt=yr-2016.; g['de']+=np.nan_to_num(g['pd'])*dt/3.6e6; g['ra']+=np.nan_to_num(g['pr'])*dt/3.6e6/np.cos(np.radians(g['de'])); return g
def qscale(pid):
    """all matching radii were set on 6.33 arcsec/pixel plates; coarser scans get proportionally larger ones"""
    from ext import wcs
    w=wcs(pid)[0]; px=float(np.sqrt(abs(np.linalg.det(w.wcs.cd))))*3600; return max(1.,px/6.33),px
def refine(pid,g,tag=''):
    QS,px=qscale(pid)
    z=np.load(H+f'src/{pid}{tag}.npz'); s=z['s']; u=uv(z['ra'],z['de']); gu=uv(g['ra'],g['de']); b=g['g']<11.7; T=cKDTree(gu[b]); xy=s[:,:2].astype(float); br=s[:,2]>np.median(s[:,2])
    # coarse step: the archive solution can be off by many arcmin in parts of a plate; per tile, find the common offset to bright catalogue stars
    ny,nx=z['shape']; nt=12; tx=np.minimum((xy[:,0]/nx*nt).astype(int),nt-1); ty=np.minimum((xy[:,1]/ny*nt).astype(int),nt-1); gb=gu[g['g']<11.0]; TG=cKDTree(gb); TI=[]
    top=np.argsort(-s[:,2]); 
    big=0.; ntl=0
    for ps in range(6):
        TI=[]
        for a in range(nt):
            for c in range(nt):
                k=top[(tx[top]==a)&(ty[top]==c)][:160]
                if len(k)<25: continue
                u0=u[k].mean(0); u0/=np.linalg.norm(u0); e=np.cross([0,0,1.],u0); e/=np.linalg.norm(e); n=np.cross(u0,e); W=np.radians(12/60)
                dx=[]; 
                for q,l in zip(k,TG.query_ball_point(u[k],W)):
                    if l: v=gb[l]-u[q]; dx.append(np.stack([v@e,v@n],1))
                if not dx: continue
                dx=np.concatenate(dx)*AS; hh,ex,ey=np.histogram2d(dx[:,0],dx[:,1],bins=int(72/max(1,QS*.75)),range=[[-720,720]]*2); hh=hh[:-1,:-1]+hh[1:,:-1]+hh[:-1,1:]+hh[1:,1:]; i,j=np.unravel_index(hh.argmax(),hh.shape); pk=hh[i,j]
                if pk<max(12,5*np.median(hh)+6): continue
                m0=np.array([ex[i+1],ey[j+1]]); w=np.hypot(*(dx-m0).T)<25*QS; m0=np.median(dx[w],axis=0); TI.append((xy[k,0].mean(),xy[k,1].mean(),*m0))
        TI=np.array(TI)
        if len(TI)<12: break
        mx=float(np.hypot(TI[:,2],TI[:,3]).max()); big=max(big,mx); done=len(TI)<=ntl and mx<30; ntl=len(TI)
        tt=cKDTree(TI[:,:2]); dd,ii=tt.query(xy[:],8); c0=TI[ii,:2].mean(1); 
        # local plane through the 8 nearest solved tiles (extrapolates into unsolved ones)
        X=np.concatenate([(TI[ii,:2]-xy[:,None])/nx,np.ones(ii.shape+(1,))],2); w=1/(dd/nx+.1)**2; XtW=np.swapaxes(X,1,2)*w[:,None]; M=XtW@X+np.diag([3e-1,3e-1,0]); o=np.linalg.solve(M,XtW@TI[ii,2:])[:,2]/AS
        e=np.stack([-u[:,1],u[:,0],0*u[:,0]],1); e/=np.linalg.norm(e,axis=1,keepdims=True); n=np.cross(u,e); u=u+o[:,:1]*e+o[:,1:]*n; u/=np.linalg.norm(u,axis=1,keepdims=True)
        if done: break
    for it,(r,nn) in enumerate(((60,41),(40,31),(25,21),(20,15))):
        d,i=T.query(u,distance_upper_bound=r*QS/AS); m=np.isfinite(d)&br
        off=gu[b][i[m]]-u[m]; t=cKDTree(xy[m]); _,j=t.query(xy,nn); u=u+np.median(off[j],axis=1); u/=np.linalg.norm(u,axis=1,keepdims=True)
    d,i=T.query(u,distance_upper_bound=60*QS/AS); m=np.isfinite(d)&br; res=d[m]*AS
    GM=14.5 if g['g'].max()>13.3 else 13.2      # faint end of the star list in use
    dA=cKDTree(gu).query(u)[0]*AS<15*QS; bs=s[:,2]>np.percentile(s[:,2],30); TB=cKDTree(xy[bs]); reg=dA[bs][TB.query(xy,40)[1]].mean(1)>=.6     # region where the refined solution works
    # depth: G at which half of isolated catalogue stars inside the plate are found
    t=cKDTree(u); dd,_=t.query(gu); dd*=AS; ins=np.zeros(len(gu),bool)
    dn,ni=t.query(gu,6); ins=(dn[:,5]*np.degrees(1)<1.0)&reg[ni].all(1)
    fr=[(m0,((dd[(g['g']>=m0)&(g['g']<m0+.25)&ins]<20*QS).mean())) for m0 in np.arange(8,GM,.25)]
    ok=[m0 for m0,qq in fr if qq>=.5]; dep=max(ok)+.125 if ok else np.nan
    # flux scale -> G magnitude
    d,i=cKDTree(gu).query(u); mt=d*AS<15*QS; 
    gc=gu[g['g']<min(GM,(dep if dep==dep else 13)+1.5)]; nr=cKDTree(gc).query(u)[0]*AS
    return dict(GM=GM,q=QS,px=px,s=s,u=u,gu=gu,res=np.percentile(res,[50,90]),depth=dep,fr=fr,near=nr,near_all=d*AS,ng=i,mt=mt,shape=z['shape'],tiles=ntl,maxoff=big,reg=reg,TB=TB,rb=dA[bs])
def shapes(P):
    s=P['s'];st=P['mt']&(P['s'][:,8]<np.percentile(s[P['mt'],8],75)); P['r0']=np.median(s[st,9]); el=s[:,4]/np.maximum(s[:,5],.1); P['e0']=np.percentile(el[st],95)
    ny,nx=P['shape']; x,y=s[:,0],s[:,1]; edge=np.minimum.reduce([x,y,nx-x,ny-y])
    return (s[:,9]>.4*P['r0'])&(s[:,9]<1.6*P['r0'])&(el<max(1.6,P['e0']))&(edge>250)
def match(A,B,rm=20,shift=(0,0),starclear=45):
    """pairs of non-catalogue sources; shift (arcsec E,N) applied to B for controls"""
    a=np.flatnonzero(A['good']&(A['near']>starclear)); b=np.flatnonzero(B['good']&(B['near']>starclear)); ub=B['u'][b]
    if shift!=(0,0):
        r,d=inv(ub); ub=uv(r+shift[0]/3600/np.cos(np.radians(d)),d+shift[1]/3600)
    t=cKDTree(ub); L=t.query_ball_point(A['u'][a],rm/AS); return [(a[i],b[j]) for i,l in enumerate(L) for j in l],len(a),len(b)
def calib(P):
    """G-equivalent magnitude of every source, from matched stars, with a local (position) correction"""
    s=P['s']; lf=-2.5*np.log10(np.maximum(s[:,2],1)); G=P['g']['g'][P['ng']]; m=P['mt']&(G>7)
    o=np.argsort(lf[m]); x=lf[m][o]; y=G[m][o]; n=max(len(x)//80,20); bx=np.array([np.median(c) for c in np.array_split(x,n)]); by=np.maximum.accumulate(np.array([np.median(c) for c in np.array_split(y,n)]))
    r=G[m]-np.interp(lf[m],bx,by); T=cKDTree(s[m,:2])
    def f(flux,xy): _,j=T.query(xy,60); return np.interp(-2.5*np.log10(np.maximum(flux,1)),bx,by)+np.median(r[j],axis=1)
    P['gf']=f; P['Geq']=f(s[:,2],s[:,:2]); P['Gsc']=1.48*np.median(abs(G[m]-P['Geq'][m]))
