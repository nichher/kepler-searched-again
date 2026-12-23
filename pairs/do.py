"""do.py LISTFILE N0 N1 : full test of pairs in listed order. Streams scans, deletes them, writes res/NAME.json + stamps.
LISTFILE csv columns: name,A,B,ra,de,rad,jd,ov,obs"""
import sys,os,json,time,hashlib,warnings,numpy as np,pandas as pd
warnings.filterwarnings('ignore')
from dl import fetch
import ext
from pair import *
from plant import plant
from vet import deep,skybot
from gaiaall import need
from astropy.io import fits
CUT,RM,CLEAR,EXC,NPL=0.3,15,45,0.8,200
N=pd.read_csv(H+'ngc_s.csv'); NU=uv(N.ra.values,N.de.values)
def shape_ok(P,s,G):
    rg=P['rb'][P['TB'].query(np.nan_to_num(s[:,:2]).astype(float),40)[1]].mean(1)>=.6
    ny,nx=P['shape']; e=np.minimum.reduce([s[:,0],s[:,1],nx-s[:,0],ny-s[:,1]]); el=s[:,4]/np.maximum(s[:,5],.1)
    return (s[:,9]>.4*P['r0'])&(s[:,9]<1.7*np.interp(G,*P['rG']))&(el<max(2.0,P['e0']))&(e>250)&rg
def base(jd,s1,s2):
    """vector site B minus site A in km, sky frame, at the middle of the shared exposure"""
    from astropy.coordinates import EarthLocation; from astropy.time import Time; import astropy.units as un
    from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='ignore'
    LOC={'Dona Ana, NM':(32.291441,-106.755664,1200),'Soledad, NM':(32.304418,-106.594162,1200)}
    t=Time(jd,format='jd'); q=[EarthLocation.from_geodetic(LOC[s][1]*un.deg,LOC[s][0]*un.deg,LOC[s][2]*un.m).get_gcrs(t).cartesian.xyz.to_value(un.km) for s in(s1,s2)]; return q[1]-q[0]
HMIN=5000.   # nearest distance searched with two sites, km
def match2(A,B,bv,shift=(0,0),RM=15,CLEAR=45):
    a=np.flatnonzero(A['good']&(A['near']>CLEAR)); b=np.flatnonzero(B['good']&(B['near']>CLEAR)); ub=B['u'][b]
    if shift!=(0,0): r,d=inv(ub); ub=uv(r+shift[0]/3600/np.cos(np.radians(d)),d+shift[1]/3600)
    mx=np.linalg.norm(bv)/HMIN*AS; L=cKDTree(ub).query_ball_point(A['u'][a],(mx+RM)/AS); out=[]
    for i,l in enumerate(L):
        if not l: continue
        u=A['u'][a[i]]; p=-(bv-(bv@u)*u); n=np.linalg.norm(p); e=p/n; v=(ub[l]-u)*AS; al=v@e; pe=np.linalg.norm(v-al[:,None]*e,axis=1); far=n/HMIN*AS
        out+=[(a[i],b[l[k]],float(al[k])) for k in range(len(l)) if pe[k]<=RM and -RM<=al[k]<=far+RM and np.hypot(pe[k],max(0,-al[k],al[k]-far))<=RM]
    return out,len(a),len(b)
def displaced(P,u,G,RM):
    """a catalogue star of like brightness close by that has no image of its own on this plate: the 'new' source is that star, misplaced by the plate solution"""
    T=cKDTree(P['gu']); S=cKDTree(P['u']); u=np.atleast_2d(u); out=[]
    for x,m in zip(u,np.atleast_1d(G)):
        k=np.array(T.query_ball_point(x,6*RM/AS),int); k=k[abs(P['g']['g'][k]-m)<1.3] if len(k) else k; hit=False
        for i in k:
            s=np.array(S.query_ball_point(P['gu'][i],RM/AS),int)
            if not len(s) or not (abs(P['Geq'][s]-P['g']['g'][i])<1.3).any(): hit=True
        out.append(hit)
    return np.array(out,bool)
def stamp(pid,x,y,h=30):
    a=fits.open(D+pid+'.fits.fz')[1]; ny,nx=a.shape; x,y=int(x),int(y); return np.asarray(a.section[max(0,y-h):min(ny,y+h+1),max(0,x-h):min(nx,x+h+1)]).astype(np.int16)
D=ext.D
def one(r):
    t0=time.time(); R=dict(r._asdict()); need(r.ra,r.de,r.rad); PP=[]
    import fcntl
    for p in(r.A,r.B):
        with open(D+'dl.lock','w') as lk: fcntl.flock(lk,fcntl.LOCK_EX); fetch(p)      # one download at a time
        ext.run(p)
    yr=2000+(r.jd-2451545)/365.25; g=gaia(r.ra,r.de,r.rad,yr)
    A,B=[refine(p,g) for p in(r.A,r.B)]
    deep_list=max(A['depth'],B['depth'])>=12.8       # the plates go as deep as the bright star list: use the longer one
    if deep_list:
        import gaiadeep; from gaiaall import slices
        gaiadeep.fill(slices(r.ra,r.de,r.rad)); g=gaia(r.ra,r.de,r.rad,yr,True); A,B=[refine(p,g) for p in(r.A,r.B)]
    R['deep_list']=bool(deep_list)
    for P in(A,B): P['depth']=min(P['depth'],P['GM']-.35)     # never trust sources near the end of the star list
    for P,p in((A,r.A),(B,r.B)): P['g']=g; shapes(P); calib(P); P['pid']=p; mt=P['mt']; gx=np.arange(7,14.6,.5); qq=[P['s'][mt&(abs(P['Geq']-x)<.25),9] for x in gx]; v=[(x,np.median(z)) for x,z in zip(gx,qq) if len(z)>=15]; P['rG']=([x for x,_ in v],np.maximum([z for _,z in v],P['r0']))    # normal star size at each brightness
    if not(min(A['depth'],B['depth'])>8): raise RuntimeError(f"no usable depth {A['depth']} {B['depth']}")
    QS=max(A['q'],B['q']); RM,CLEAR=15*QS,45*QS; R.update(px=[A['px'],B['px']],q=QS)
    lim=min(A['depth'],B['depth'])-CUT; R.update(regA=float(A['reg'].mean()),regB=float(B['reg'].mean()),depthA=A['depth'],depthB=B['depth'],resA=A['res'].tolist(),resB=B['res'].tolist(),nA=len(A['s']),nB=len(B['s']),scA=A['Gsc'],scB=B['Gsc'],lim=lim)
    for P in(A,B): P['good']=shape_ok(P,P['s'],P['Geq'])&(P['Geq']<P['depth']-CUT)
    two=isinstance(r.site2,str) and r.site1!=r.site2
    if two: bv=base(r.jd,r.site1,r.site2); mm,na,nb=match2(A,B,bv,(0,0),RM,CLEAR); m=[(i,j) for i,j,_ in mm]; alo=[x for *_,x in mm]
    else: m,na,nb=match(A,B,RM,(0,0),CLEAR); alo=[0.]*len(m)
    R['two_site']=two; R.update(uncA=na,uncB=nb,raw=len(m))
    sh=[(k*np.cos(q),k*np.sin(q)) for k in((2000,3000,4000) if two else (240*QS,480*QS,720*QS)) for q in np.arange(8)*np.pi/4]; cs=[(match2(A,B,bv,s,RM,CLEAR)[0] if two else match(A,B,RM,s,CLEAR)[0]) for s in sh]; R['shift']=[len(c) for c in cs]
    # shared sky area: random points falling inside both scans
    rng=np.random.default_rng(int(hashlib.sha256(r.name.encode()).hexdigest()[:8],16)); n=4000; c=1-np.cos(np.radians(r.rad)); z=1-c*rng.random(n); ph=2*np.pi*rng.random(n); q=np.sqrt(1-z*z); k0=uv(r.ra,r.de); e1=np.cross([0,0,1.],k0); e1/=np.linalg.norm(e1); e2=np.cross(k0,e1); U=z[:,None]*k0+q[:,None]*(np.cos(ph)[:,None]*e1+np.sin(ph)[:,None]*e2)
    ins=np.ones(n,bool)
    for P in(A,B): t=cKDTree(P['u'][P['mt']&P['reg']]); ins&=t.query(U,6)[0][:,5]<np.radians(1.0)
    R['area']=float(ins.mean()*2*np.pi*c*np.degrees(1)**2); U=U[ins][:NPL]; mg=rng.uniform(8,lim+.8,len(U))
    pa,pb=plant(r.A,A,U,mg,rng,''),plant(r.B,B,U,mg,rng,''); ok=np.isfinite(pa[:,1])&np.isfinite(pb[:,1])&(pa[:,10]<30)&(pb[:,10]<30); tried=np.isfinite(pa[:,0])&np.isfinite(pb[:,0])
    dn=cKDTree(A['gu'][A['g']['g']<min(A['GM'],max(A['depth'],B['depth'])+1.5)]).query(U)[0]*AS; ga=np.full(len(U),99.);gb=ga.copy()
    if ok.any(): ga[ok]=A['gf'](pa[ok,2],pa[ok,:2]); gb[ok]=B['gf'](pb[ok,2],pb[ok,:2])
    ok&=(dn>CLEAR)&(ga<A['depth']-CUT)&(gb<B['depth']-CUT)&shape_ok(A,np.nan_to_num(pa),ga)&shape_ok(B,np.nan_to_num(pb),gb); ok&=~displaced(A,U,np.where(ok,ga,99.),RM)&~displaced(B,U,np.where(ok,gb,99.),RM); R['plant']=[(round(float(a),2),bool(b),bool(c)) for a,b,c in zip(mg,tried,ok)]
    rr=[]
    if m:
        ra,de=inv(A['u'][[i for i,_ in m]]); Dp=deep(ra,de,40*QS); rb,db=inv(B['u'][[j for _,j in m]]); Db=deep(rb,db,40*QS) if two else Dp
        for (i,j),a,d,x,xb,al in zip(m,ra,de,Dp,Db,alo):
            ex=float(min(x[0]-A['Geq'][i],xb[0]-B['Geq'][j])) if two else float(x[0]-max(A['Geq'][i],B['Geq'][j])); s=np.linalg.norm(NU-uv(a,d),axis=1); w=N.iloc[s.argmin()]; ngc=float(s.min()*AS); lab='star' if ex<EXC else ''
            if not lab and (displaced(A,A['u'][i],A['Geq'][i],RM)[0] or displaced(B,B['u'][j],B['Geq'][j],RM)[0]): lab='star displaced'
            if not lab and ngc<max(40*QS,.25*60*(w.maj if w.maj==w.maj else 0)): lab='nebula/galaxy '+w['name']
            if not lab:
                sk=skybot(float(a),float(d),r.jd,r.obs,300)
                print('   skybot',round(float(a),3),round(float(d),3),sk,flush=True)
                if sk=='ERR': lab='?asteroid check failed'
                elif sk and any(v[2]<max(A['depth'],B['depth'])+1.2 and v[0]<120 for v in sk): lab='asteroid '+str([v for v in sk if v[0]<120][0])
            if not lab and x[2] : lab='variable star'
            c=dict(along=al,ra=float(a),de=float(d),GA=float(A['Geq'][i]),GB=float(B['Geq'][j]),gaia40=float(x[0]),nearest=float(x[1]),sep=float(np.linalg.norm(A['u'][i]-B['u'][j])*AS),r50=[float(A['s'][i,9]/A['r0']),float(B['s'][j,9]/B['r0'])],el=[float(A['s'][i,4]/A['s'][i,5]),float(B['s'][j,4]/B['s'][j,5])],xyA=A['s'][i,:2].tolist(),xyB=B['s'][j,:2].tolist(),label=lab or 'UNEXPLAINED')
            if not lab or lab[0]=='?':
                f=f'{r.name}_{len(rr)}'; np.savez_compressed(H+'stamps/'+f+'.npz',a=stamp(r.A,*c['xyA']),b=stamp(r.B,*c['xyB'])); c['stamp']=f
            rr.append(c)
    R['cand']=rr; R['secs']=round(time.time()-t0); json.dump(R,open(H+f'res/.{r.name}.tmp','w')); os.replace(H+f'res/.{r.name}.tmp',H+f'res/{r.name}.json')
    for p in(r.A,r.B):
        for e in('.fits.fz','.json'):
            if os.path.exists(D+p+e): os.remove(D+p+e)
        os.remove(H+f'src/{p}.npz')
    pl=np.array([(a,c) for a,b,c in R['plant']]); 
    print(time.strftime('%H:%M:%S',time.gmtime()),r.name,r.A,r.B,'depth',A['depth'],B['depth'],'area',round(R['area']),'raw',R['raw'],'shift',np.mean(R['shift']).round(2),'planted<lim',round(pl[pl[:,0]<lim-.3,1].mean(),2),'UNEXPL',[ (round(c['ra'],3),round(c['de'],3),round(c['GA'],1),round(c['GB'],1),c['label']) for c in rr if c['label'][0] in 'U?'],'aster',[c['label'][9:] for c in rr if c['label'].startswith('ast')],R['secs'],'s',flush=True)
if __name__=='__main__':
    os.makedirs(H+'res',exist_ok=True); os.makedirs(H+'stamps',exist_ok=True); L=pd.read_csv(sys.argv[1],dtype={'obs':str}).iloc[int(sys.argv[2]):int(sys.argv[3])]
    if len(sys.argv)>5: L=L.iloc[int(sys.argv[4])::int(sys.argv[5])]      # worker k of n; restart with the same line, finished pairs are skipped
    for r in L.itertuples(index=False):
        if os.path.exists(H+f'res/{r.name}.json'): continue
        if os.path.exists(H+'failed.txt') and sum(l.split()[1]==r.name for l in open(H+'failed.txt'))>=3: continue     # dropped after three failures
        try: one(r)
        except (Exception,SystemExit) as e:
            import traceback; print(r.name,'FAILED',repr(e)[:300],traceback.format_exc()[-500:],flush=True); open(H+'failed.txt','a').write(f'{time.time():.0f} {r.name} {e!r}\n')
            for p in(r.A,r.B):
                for q in(D+p+'.fits.fz',D+p+'.json',D+p+'.fits.fz.part'):
                    if os.path.exists(q): os.remove(q)
