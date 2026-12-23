"""Planted flashes: copies of real stars of known G, put at the same true sky place on both scans, then re-detected by the same code."""
import numpy as np,sep,os
from astropy.io import fits
from scipy.spatial import cKDTree
from ext import K,B,D
from pair import uv,inv,AS
def tomap(P):
    """true sky -> pixel, by a local affine fit to the 12 nearest matched stars"""
    m=np.flatnonzero(P['mt']&(P['s'][:,7]==0)&(P['s'][:,2]>np.median(P['s'][:,2]))); g=P['gu'][P['ng'][m]]; T=cKDTree(g); xy=P['s'][m,:2].astype(float)
    def f(u):
        d,i=T.query(u,12); r0,d0=inv(u); e=np.array([-np.sin(np.radians(r0)),np.cos(np.radians(r0)),0]); n=np.cross(u,e)
        q=g[i]; X=np.stack([q@e,q@n,np.ones(12)],1); keep=np.ones(12,bool)
        for _ in range(3):
            c,*_=np.linalg.lstsq(X[keep],xy[i][keep],rcond=None); r=np.hypot(*(xy[i]-X@c).T); keep=r<max(6,2.5*np.median(r))
            if keep.sum()<5: return None
        return c[2] if d[-1]<np.radians(3) else None
    return f
def plant(pid,P,U,mags,rng,tag,half=22,box=170):
    """returns for each planted flash the recovered row (x,y,...,r50) or nan"""
    h=fits.open(D+pid+'.fits.fz')[1]; ny,nx=h.shape; f=tomap(P); out=np.full((len(U),11),np.nan,np.float32); G=P['g']; gu=P['gu']; T=cKDTree(gu); xy=np.full((len(U),2),np.nan)
    dn=T.query(gu[:],2)[0][:,1]*AS if len(gu) else None
    for j,(u,m) in enumerate(zip(U,mags)):
        c=f(u)
        if c is None or not(box<c[0]<nx-box and box<c[1]<ny-box): continue
        near=np.array(T.query_ball_point(u,np.radians(4))); near=near[(abs(G['g'][near]-m)<.15)&(dn[near]>70)]
        if len(near)==0: continue
        src=None
        for q in near[np.argsort(((gu[near]-u)**2).sum(1))[:6]]:
            s=f(gu[q])
            if s is not None and half+5<s[0]<nx-half-5 and half+5<s[1]<ny-half-5: src=s;break
        if src is None: continue
        sx,sy=np.round(src).astype(int); st=np.asarray(h.section[sy-half:sy+half+1,sx-half:sx+half+1]).astype(np.float32)
        rr=np.hypot(*np.mgrid[-half:half+1,-half:half+1]); st=st-np.median(st[rr>half*.75]); st*=np.clip((half-rr)/4,0,1)
        x,y=np.round(c).astype(int); x0,y0=(x-box)//2*2,(y-box)//2*2; a=np.asarray(h.section[y0:y0+2*box,x0:x0+2*box]).astype(np.float32)
        a[y-y0-half:y-y0+half+1,x-x0-half:x-x0+half+1]+=st
        a=a.reshape(box,2,box,2).mean((1,3)); a=np.ascontiguousarray(a); b=sep.Background(a,bw=64,bh=64); r=b.rms(dtype=np.float32); r=np.maximum(r,.3*b.globalrms); a-=b.back(dtype=np.float32)
        try: o=sep.extract(a,2.5,err=r,minarea=5,filter_kernel=K,deblend_nthresh=16,deblend_cont=.01)
        except Exception: continue
        X,Y=o['x']*2+.5+x0,o['y']*2+.5+y0; xy[j]=c+[sx*0,0]; k=np.hypot(X-(x+src[0]-sx),Y-(y+src[1]-sy)) if len(o) else np.array([99])
        out[j,0]=-1     # tried
        if len(o) and k.min()<4:
            i=k.argmin(); r50,_=sep.flux_radius(a,o['x'][i:i+1],o['y'][i:i+1],np.minimum(6*np.maximum(o['a'][i:i+1],1.),30),.5,normflux=np.maximum(o['flux'][i:i+1],1),subpix=3)
            out[j]=[X[i],Y[i],o['flux'][i],o['peak'][i],o['a'][i],o['b'][i],o['npix'][i],o['flag'][i],o['cpeak'][i],r50[0],0]
            out[j,10]=np.hypot(X[i]-c[0],Y[i]-c[1])
    return out
