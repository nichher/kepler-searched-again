"""Roman commissioning time series, one detector: L4 per-exposure catalogs -> cross-matched light curves ->
frame rejection, ensemble zero point + common-mode detrend -> box search (BLS where the cadence allows, single-event
box scan otherwise) on the light curves and on flipped copies (false-alarm control) -> per-star diagnostics.
usage: ts_det.py PROG DET NAMES.txt OUTDIR [FILT]     (NAMES.txt: one L4 catalog name per line)
env: TS_WORKERS (BLS processes, default nproc), TS_MAXSTARS (debug), TS_INJ=1 (also inject-and-recover)"""
import sys,os,json,time,re,concurrent.futures as cf,multiprocessing as mp
import numpy as np
from datetime import datetime,timezone
from scipy.spatial import cKDTree
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from rcat import fetch
prog,det,names,out=sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4]; filt=sys.argv[5] if len(sys.argv)>5 else 'f146'
os.makedirs(out,exist_ok=True); T0=time.time()
def log(*a):
    print(f'[{time.time()-T0:7.0f}s]',*a,flush=True)
ns=[l.strip() for l in open(names) if re.search(rf'_wfi{det:02d}_{filt}_cat\.parquet$',l.strip())]
log(prog,det,filt,'catalogs',len(ns))
COLS=['ra_psf','dec_psf','psf_flux','psf_flux_err','aper04_flux','psf_flags']
FMIN=10**((31.4-float(os.environ.get('TS_MAGMAX','25.5')))/2.5)  # drop sources fainter than TS_MAGMAX (AB) to save memory
def get(n):
    try:
        d=fetch(prog,n,COLS)
        ok=np.isfinite(d['ra_psf'])&np.isfinite(d['dec_psf'])&np.isfinite(d['psf_flux'])&(d['psf_flux']>FMIN)
        r={k:d[k][ok].astype(np.float64 if k in('ra_psf','dec_psf') else np.int8 if k=='psf_flags' else np.float32) for k in COLS}
        r['psf_flags']=(d['psf_flags'][ok]!=0).astype(np.int8)
        r['meta']=d['meta']; r['n']=n; return r
    except Exception as e: return {'n':n,'err':str(e)[:80]}
cache=os.environ.get('TS_CACHE')
if cache and os.path.exists(cache): cats=list(np.load(cache,allow_pickle=True))
else:
    with cf.ThreadPoolExecutor(int(os.environ.get('TS_THREADS','32'))) as ex: cats=list(ex.map(get,ns))
    if cache: np.save(cache,np.array(cats,dtype=object),allow_pickle=True)
bad=[c['n'] for c in cats if 'err' in c]; cats=[c for c in cats if 'err' not in c]
log('fetched',len(cats),'failed',len(bad))
# ---- times: mid-exposure, BJD_TDB at the detector centre
from astropy.time import Time
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.coordinates import EarthLocation
geo=EarthLocation.from_geocentric(0,0,0,unit=u.m)
tutc=Time([c['meta']['start_time'] for c in cats],format='isot',scale='utc',location=geo)+np.array([float(c['meta']['exposure_time']) for c in cats])/2*u.s
cen=SkyCoord(np.nanmedian(cats[0]['ra_psf'])*u.deg,np.nanmedian(cats[0]['dec_psf'])*u.deg)
bjd=(tutc.tdb+tutc.light_travel_time(cen)).jd  # Earth-centred (Roman at L2: <=5 s error)
o=np.argsort(bjd); cats=[cats[i] for i in o]; bjd=bjd[o]
qual=np.array([c['meta'].get('engineering_quality','OK')=='OK' for c in cats])
ptg=[(round(float(c['meta']['p_target_ra'])/0.02),round(float(c['meta']['p_target_dec'])/0.02),round(float(c['meta']['p_pa_v3'])/2)) for c in cats]
from collections import Counter
groups=[g for g,nn in Counter(ptg).most_common() if nn>=20]
log('pointing groups with >=20 epochs:',[(g,Counter(ptg)[g]) for g in groups])
def mag(f): return 31.4-2.5*np.log10(np.maximum(f,1e-3))
SEGS=[]
EBN=int(os.environ.get('TS_EBINJ','0')); EBP={}; EBLC={}
CLIP=os.environ.get('TS_DETREND','')=='clip'
SCANV=os.environ.get('TS_SCAN',''); SCAN2=SCANV in ('v2','v3')  # default: original unclipped projection
srows=[]; dlist=[]; injall=[]
COLNAMES=['ra','dec','mag','cov','rms','snr','P','t0','D','dep','snr_f','P_f','t0_f','D_f','dep_f','oddeven_sig','sec_sig','n_in','n_tr','se_snr','se_t0','se_D','se_dep','se_snr_f','se_t0_f','se_D_f','se_dep_f','group','i','ap']
summary=dict(prog=prog,det=det,filt=filt,ncat=len(ns),nfetched=len(cats),nfailed=len(bad),groups=[])
star_rows=[]; keep_lc={}
def box_scan(t,f,w,durs):
    """single-event box scan: max over centres and durations of the in-box mean deficit / its error."""
    best=(0,0,0,0)
    for D in durs:
        for tc in t:
            m=np.abs(t-tc)<D/2
            if m.sum()<3: continue
            dep=-np.average(f[m],weights=w[m]); err=1/np.sqrt(w[m].sum()); s=dep/err
            if s>best[0]: best=(s,dep,tc,D)
    return best
def pgrid(pmin,pmax,dmin,base):
    r=1+dmin/(3*base); n=int(np.log(pmax/pmin)/np.log(r))+1
    return pmin*r**np.arange(n)
BLS_G={}
def bls_idx(k):
    g=BLS_G; f=g['R'][k]; return bls_one((g['t'],f.astype(float),g['rms'][k]*np.ones(len(f))))
def bls_one(args):
    t,f,e=args
    from astropy.timeseries import BoxLeastSquares
    ok=np.isfinite(f)&np.isfinite(e)&(e>0)
    t,f,e=t[ok],f[ok],e[ok]
    if len(t)<50: return None
    base=t.max()-t.min(); res={}
    for sgn,key in ((1,'n'),(-1,'f')):
        y=1+sgn*(f-1); b=BoxLeastSquares(t,y,e); best=None
        for (p0,p1,durs) in SEGS:
            p0=max(p0,1.05*durs.max())
            if p1<=p0: continue
            r=b.power(pgrid(p0,p1,durs[0],base),durs,objective='snr')
            i=int(np.nanargmax(r.depth_snr))
            if best is None or r.depth_snr[i]>best[0]: best=(float(r.depth_snr[i]),float(r.period[i]),float(r.transit_time[i]),float(r.duration[i]),float(r.depth[i]))
        if best is None: return None
        snr,P,t0,D,dep=best; res[key]=dict(snr=snr,P=P,t0=t0,D=D,dep=dep)
        try:
            if True:  # same diagnostics for the real and the flipped light curve
                st=b.compute_stats(P,D,t0)
                de=np.array(st['depth_odd']); dv=np.array(st['depth_even'])
                res[key]['oddeven_sig']=float(abs(de[0]-dv[0])/np.hypot(de[1],dv[1])) if np.all(np.isfinite([de[1],dv[1]])) and de[1]>0 and dv[1]>0 else np.nan
                ph=np.array(st['depth_phased']); res[key]['sec_sig']=float(ph[0]/ph[1]) if np.isfinite(ph[1]) and ph[1]>0 else np.nan
                intr=np.abs(((t-t0+0.5*P)%P)-0.5*P)<D/2
                res[key]['n_in']=int(intr.sum()); res[key]['n_tr']=int(len(np.unique(np.round((t[intr]-t0)/P)))) if intr.any() else 0

        except ValueError:
            res[key].update(oddeven_sig=np.nan,sec_sig=np.nan,n_in=-1,n_tr=-1)
    return res
for gidx,g in enumerate(groups):
    idx=[i for i,p in enumerate(ptg) if p==g and qual[i]]
    sub=[cats[i] for i in idx]; tt=bjd[idx]
    nrows=np.array([len(c['psf_flux']) for c in sub])
    r0=sub[int(np.argsort(nrows)[len(nrows)//2])]
    sel=(r0['psf_flags']==0)
    rra,rde=r0['ra_psf'][sel],r0['dec_psf'][sel]; cosd=np.cos(np.radians(np.median(rde)))
    tree=cKDTree(np.c_[rra*cosd,rde]); ns_=len(rra); ne=len(sub)
    F=np.full((ns_,ne),np.nan,np.float32); A=F.copy(); DX=F.copy(); DY=F.copy(); FL=np.zeros((ns_,ne),np.int8)
    for j,c in enumerate(sub):
        dist,ii=tree.query(np.c_[c['ra_psf']*cosd,c['dec_psf']],distance_upper_bound=0.08/3600)
        m=np.isfinite(dist)
        # keep closest match per reference star
        oo=np.argsort(dist[m])[::-1]; src=np.where(m)[0][oo]; tgt=ii[m][oo]
        F[tgt,j]=c['psf_flux'][src]; A[tgt,j]=c['aper04_flux'][src]
        DX[tgt,j]=((c['ra_psf'][src]-rra[tgt])*cosd*3.6e6).astype(np.float32); DY[tgt,j]=((c['dec_psf'][src]-rde[tgt])*3.6e6).astype(np.float32)
        FL[tgt,j]=(c['psf_flags'][src]!=0)
    for i_ in idx: cats[i_]=None
    del sub
    F[FL==1]=np.nan; A[FL==1]=np.nan; A[~(A>0)]=np.nan
    cov=np.isfinite(F).mean(1); med=np.nanmedian(F,1)
    well=np.where(cov>0.8)[0]
    if len(well)<20: log('group',g,'too few stars'); continue
    br=well[np.argsort(-med[well])][:max(20,len(well)//4)]
    br=br[5:] if len(br)>40 else br  # skip the very brightest (saturation)
    zp=np.nanmedian(F[br]/med[br,None],0)
    # frame rejection: zero point outliers and frames with few matches
    fm=np.isfinite(F[well]).mean(0)
    zr=np.abs(zp-np.nanmedian(zp))/(1.4826*np.nanmedian(np.abs(zp-np.nanmedian(zp)))+1e-9)
    goodf=(fm>0.7)&(zr<6)&np.isfinite(zp)
    blocks=np.cumsum(np.r_[0,np.diff(tt)>0.25])
    def detrend(F,br=br):
        med=np.nanmedian(F,1); zp=np.nanmedian(F[br]/med[br,None],0)
        Fn=(F/zp[None,:]/med[:,None]).astype(np.float32); Fn[:,~goodf]=np.nan
        # common-mode detrend: 3 PCA components from bright well-covered stars, per contiguous block
        R=Fn.copy()
        for bkk in np.unique(blocks):
            cc=np.where((blocks==bkk)&goodf)[0]
            if len(cc)<15: continue
            X=Fn[:,cc]-1; Xb=X[br]; vb=np.isfinite(Xb).all(1)
            if vb.sum()<10: continue
            u_,s_,vt=np.linalg.svd(Xb[vb]-Xb[vb].mean(1,keepdims=True),full_matrices=False); V=vt[:3]
            Xz=np.where(np.isfinite(X),X,0); coef=(Xz@V.T)/np.maximum((np.isfinite(X).astype(float)@(V.T**2)),1e-9)
            if CLIP:  # iteratively clipped fit: points >3 sigma below (eclipses) or >5 sigma above the model do not set the coefficients
                for _ in range(3):
                    rr=X-coef@V; sg=1.4826*np.nanmedian(np.abs(rr-np.nanmedian(rr,1,keepdims=True)),1,keepdims=True)
                    w=(np.isfinite(rr)&(rr>-3*sg)&(rr<5*sg)).astype(np.float32); del rr
                    coef=((Xz*w)@V.T)/np.maximum((w@(V.T**2)),1e-9); del w
            R[:,cc]=(X-coef@V+1).astype(np.float32)
            R[:,cc]/=np.nanmedian(R[:,cc],1)[:,None]
        return R,1.4826*np.nanmedian(np.abs(R-np.nanmedian(R,1)[:,None]),1)
    EBI=None
    if EBN:  # TS_EBINJ: eclipsing-binary injection into RAW fluxes (psf and aperture), same detrend/selection/search
        if gidx==0:
            rng=np.random.default_rng(1000+det); m0=mag(med); cand=np.where((cov>0.6)&np.isfinite(m0))[0]; pick=[]
            for lo in np.arange(16,23,0.5):  # stratified in magnitude
                cc=cand[(m0[cand]>=lo)&(m0[cand]<lo+0.5)]
                if len(cc): pick+=list(rng.choice(cc,min(len(cc),EBN//14),replace=False))
            pick=np.array(pick); n_=len(pick)
            Pq=np.exp(rng.uniform(np.log(0.25),np.log(30),n_)); Dq=np.exp(rng.uniform(np.log(1/24),np.log(8/24),n_)); Dq=np.minimum(Dq,0.25*Pq)
            EBP.update(ra=rra[pick],dec=rde[pick],P=Pq,D=Dq,t0=2461370+rng.uniform(0,1,n_)*Pq,dep=10**rng.uniform(np.log10(0.003),np.log10(0.6),n_),
                       sec=rng.uniform(0,1,n_),ing=rng.uniform(0.15,0.5,n_),res={})
            ii=pick; okm=np.ones(n_,bool)
        else:
            dd_,ii=tree.query(np.c_[EBP['ra']*cosd,EBP['dec']],distance_upper_bound=0.08/3600); okm=np.isfinite(dd_); ii=np.where(okm,ii,0)
        def ebmod(t):
            out=np.ones((len(ii),len(t)),np.float32)
            for k in range(len(ii)):
                P_,t0_,D_,a_=EBP['P'][k],EBP['t0'][k],EBP['D'][k],EBP['ing'][k]
                for ph0,dp in ((0.0,EBP['dep'][k]),(0.5,EBP['dep'][k]*EBP['sec'][k])):
                    x=np.abs(((t-t0_-ph0*P_+0.5*P_)%P_)-0.5*P_)/(D_/2)
                    out[k]*=(1-dp*np.clip((1-x)/a_,0,1)).astype(np.float32)
            return out
        Mi=ebmod(tt); nbr=len(br); brl=np.arange(nbr)
        Rpi,rpi=detrend(np.vstack([F[br],F[ii]*Mi]),brl); Rai,rai=detrend(np.vstack([A[br],A[ii]*Mi]),brl)
        Rpi,rpi,Rai,rai=Rpi[nbr:],rpi[nbr:],Rai[nbr:],rai[nbr:]
        ua=np.isfinite(rai)&((rai<rpi)|~np.isfinite(rpi)); Ri=np.where(ua[:,None],Rai,Rpi)
        ri=1.4826*np.nanmedian(np.abs(Ri-np.nanmedian(Ri,1)[:,None]),1)
        EBI=(ii,okm&(cov[ii]>0.6)&np.isfinite(ri)&(ri>0),Ri,ri,Mi); del Rpi,Rai
    Rp,rp=detrend(F); Ra,ra_=detrend(A); del A
    useap=np.isfinite(ra_)&((ra_<rp)|~np.isfinite(rp))
    R=np.where(useap[:,None],Ra,Rp); del Ra,Rp
    rms=1.4826*np.nanmedian(np.abs(R-np.nanmedian(R,1)[:,None]),1)
    use=np.where((cov>0.6)&np.isfinite(rms)&(rms>0))[0]
    mx=os.environ.get('TS_MAXSTARS')
    if mx: use=use[np.argsort(-med[use])][:int(mx)]
    dt=np.median(np.diff(tt)); span=tt.max()-tt.min(); nbk=len(np.unique(blocks[goodf]))
    # 1-h binned precision (within blocks)
    nb=max(1,int(round((1/24)/dt))) if dt<0.03 else 1
    gi={'group':str(g),'n_epochs':int(ne),'n_good':int(goodf.sum()),'span_d':float(span),'cadence_min':float(dt*1440),
        'n_blocks':int(nbk),'n_aper':int(useap.sum()),'n_ref':int(ns_),'n_lc':int(len(use)),'zp_mad':float(np.nanmedian(np.abs(zp-1)))}
    log('group',gi)
    # ---- search
    durs=np.array([0.5,1,2,3,4.5])/24
    dense=(goodf.sum()>=150)
    tg=tt[goodf]
    # single-event box scan for every star (running windows of k epochs; windows spanning a gap are skipped)
    def se_scan(Rs,rs,chunk=4000):
        if len(rs)>chunk:
            parts=[se_scan(Rs[a:a+chunk],rs[a:a+chunk]) for a in range(0,len(rs),chunk)]
            return {k:np.concatenate([q[k] for q in parts]) for k in (1,-1)}
        if SCAN2:  # v2 (p2p noise; rejected: flipped null explodes) / v3: one-sided baselines and noise from the upper (dips) or lower (flipped) tail
            Rf=Rs.astype(float); q=np.nanpercentile(Rf,[5,20,80,95],axis=1)
            if SCANV=='v2':
                rs=np.maximum(1.4826*np.nanmedian(np.abs(np.diff(Rf,axis=1)),1)/np.sqrt(2),1e-5); bh=np.nanpercentile(Rf,85,axis=1); bl=np.nanpercentile(Rf,15,axis=1); rsl=rs
            else:  # Gaussian-consistent: sigma=(P95-P80)/0.8035, base=P80-0.8416 sigma (mirror for flipped); unaffected while >=20% of points are out of eclipse
                rs=np.maximum((q[3]-q[2])/0.8035,1e-5); rsl=np.maximum((q[1]-q[0])/0.8035,1e-5); bh=q[2]-0.8416*rs; bl=q[1]+0.8416*rsl
            FZ={1:Rf/bh[:,None]-1,-1:Rf/bl[:,None]-1}; del Rf
        else: FZ={1:Rs.astype(float)-1}; FZ[-1]=FZ[1]; rsl=rs
        SG={1:rs,-1:rsl}; se={1:np.zeros((len(rs),4)),-1:np.zeros((len(rs),4))}; CW={}; CF={}
        for g_ in (1,-1):
            W=(np.isfinite(FZ[g_])/np.maximum(SG[g_],1e-6)[:,None]**2)
            CW[g_]=np.cumsum(np.c_[np.zeros(len(rs)),W],1); CF[g_]=np.cumsum(np.c_[np.zeros(len(rs)),W*np.where(np.isfinite(FZ[g_]),FZ[g_],0)],1)
        del FZ,W
        for D in durs[:3]:
            j0=np.arange(len(tg)); j1=np.searchsorted(tg,tg+D,side='left')  # window = epochs in [t_j, t_j+D)
            npts=j1-j0; okw=npts>=3
            for sgn in (1,-1):
                ws=CW[sgn][:,j1]-CW[sgn][:,j0]; valid=okw[None,:]&(ws>0)
                fs=CF[sgn][:,j1]-CF[sgn][:,j0]
                dep=np.where(valid,-fs/np.maximum(ws,1e-30),0); sg=dep*np.sqrt(ws)
                x=np.where(valid,sgn*sg,-np.inf); j=np.argmax(x,1); v=x[np.arange(len(rs)),j]
                B=se[sgn]; upd=v>B[:,0]
                tc=0.5*(tg[j]+tg[np.maximum(j1[j]-1,j)])
                B[upd]=np.c_[v[upd],sgn*dep[np.arange(len(rs)),j][upd],tc[upd],np.full(upd.sum(),D)]
        return se
    se=se_scan(R[use][:,goodf],rms[use])
    if EBI is not None:
        ii,oki,Ri,ri,Mi=EBI; SEI=se_scan(Ri[:,goodf],np.where(oki,ri,1.0)); sei=SEI[1]
        if os.environ.get('TS_EBLC'): EBLC[f'lc{gidx}']=Ri[:,goodf].astype(np.float32); EBLC[f't{gidx}']=tg.astype(np.float64); EBLC[f'fsnr{gidx}']=SEI[-1][:,0].astype(np.float32)
        ing=(Mi[:,goodf]<1-0.0001)
        lowi=Ri[:,goodf]<0.6; isoi=np.sum(lowi[:,1:-1]&~lowi[:,:-2]&~lowi[:,2:],1)/np.maximum(lowi.sum(1),1)
        # recovered dip must coincide with injected eclipse (primary or secondary)
        tcs=sei[:,2]; hit=np.array([bool(ing[k][np.argmin(np.abs(tg-tcs[k]))]) if tcs[k]>0 else False for k in range(len(ii))])
        EBP['res'][gidx]=dict(ok=oki.tolist(),mag=mag(med[ii]).tolist(),rms=ri.tolist(),se_snr=np.where(oki,sei[:,0],0).tolist(),se_dep=sei[:,1].tolist(),
            hit=hit.tolist(),n_in=ing.sum(1).tolist(),n_lo=lowi.sum(1).tolist(),iso=isoi.tolist(),span=[float(tg.min()),float(tg.max())])
        del EBI,Ri
    if os.environ.get('TS_INJ') and len(use)>50:
        rng=np.random.default_rng(det*100+gidx); ni=min(1500,len(use)); ii=rng.choice(use,ni,replace=False)
        dep_i=10**rng.uniform(-3.3,-1,ni); D_i=rng.choice([1/24,2/24],ni); P_i=rng.uniform(0.1,max(0.11,min(0.35,span/2)),ni); t0_i=tg.min()+rng.uniform(0,1,ni)*P_i
        if not dense: P_i=np.full(ni,np.inf); t0_i=rng.uniform(tg.min()+D_i/2,tg.max()-D_i/2)
        ph=np.where(np.isfinite(P_i)[:,None],((tg[None,:]-t0_i[:,None]+0.5*np.where(np.isfinite(P_i),P_i,1)[:,None])%np.where(np.isfinite(P_i),P_i,1)[:,None])-0.5*np.where(np.isfinite(P_i),P_i,1)[:,None],tg[None,:]-t0_i[:,None])
        Ri=R[ii][:,goodf]*(1-dep_i[:,None]*(np.abs(ph)<D_i[:,None]/2))
        sei=se_scan(Ri,rms[ii])[1]
        inj=dict(mag=mag(med[ii]).tolist(),rms=rms[ii].tolist(),dep=dep_i.tolist(),D=D_i.tolist(),P=P_i.tolist(),se_snr=sei[:,0].tolist(),
                 se_hit=[bool(np.any(np.abs((tc-t0_i[k]+0.5*P_i[k])%P_i[k]-0.5*P_i[k])<D_i[k]) if np.isfinite(P_i[k]) else abs(tc-t0_i[k])<D_i[k]) for k,tc in enumerate(sei[:,2])])
        if dense:
            SEGS=[(0.08,min(0.5,min(span/2,20.0)),np.array([0.5,1,1.5])/24)]
            BLS_G.update(R=Ri,t=tg,rms=rms[ii])
            with mp.Pool(int(os.environ.get('TS_WORKERS',os.cpu_count()))) as pool: ri=list(pool.imap(bls_idx,range(ni),chunksize=50))
            BLS_G.clear()
            inj['bls_snr']=[r['n']['snr'] if r else 0 for r in ri]; inj['bls_P']=[r['n']['P'] if r else 0 for r in ri]
        injall.append(inj)
    if dense:
        pmax=min(span/2,20.0)
        SEGS=[(0.08,min(0.5,pmax),np.array([0.5,1,1.5])/24)]+([(0.5,pmax,np.array([1,2,3,4.5])/24)] if pmax>0.5 else [])
        BLS_G.update(R=R[use][:,goodf],t=tg,rms=rms[use])  # inherited by the forked workers (no pickling of light curves)
        with mp.Pool(int(os.environ.get('TS_WORKERS',os.cpu_count()))) as pool: res=list(pool.imap(bls_idx,range(len(use)),chunksize=50))
        BLS_G.clear()
    else: res=[None]*len(use)
    SE=[{'n':dict(snr=se[1][k][0],dep=se[1][k][1],t0=se[1][k][2],D=se[1][k][3],P=np.nan),'f':dict(snr=se[-1][k][0],dep=se[-1][k][1],t0=se[-1][k][2],D=se[-1][k][3],P=np.nan)} for k in range(len(use))]
    def diag(i,ev,sgn):
        P,t0,D=ev['P'],ev['t0'],ev['D']
        if np.isfinite(P): intr=np.abs(((tg-t0+0.5*P)%P)-0.5*P)<D/2
        else: intr=np.abs(tg-t0)<D/2
        d={}
        if intr.sum()<2: return d
        dx=DX[i,goodf]; dy=DY[i,goodf]
        def sx(a):
            o_=np.isfinite(a)
            return (np.mean(a[intr&o_])-np.mean(a[~intr&o_]))/(np.std(a[~intr&o_])/np.sqrt(max((intr&o_).sum(),1))+1e-9) if (intr&o_).sum()>=2 and (~intr&o_).sum()>=5 else np.nan
        d['cen_sig']=float(np.hypot(sx(dx),sx(dy)))
        d['cen_shift_mas']=float(np.hypot(np.nanmean(dx[intr])-np.nanmean(dx[~intr]),np.nanmean(dy[intr])-np.nanmean(dy[~intr])))
        lf=lowfrac if sgn>0 else highfrac
        d['sys_frac']=float(np.nanmean(lf[intr])); d['sys_base']=float(np.nanmedian(lf))
        nbs=[]
        for j in tree.query_ball_point([rra[i]*cosd,rde[i]],3/3600):
            if j==i or not (rms[j]>0): continue
            fj=R[j,goodf]; ni=np.isfinite(fj[intr]).sum()
            if ni<2: continue
            dj=sgn*(np.nanmean(fj[~intr])-np.nanmean(fj[intr]))
            nbs.append([round(float(np.hypot((rra[j]-rra[i])*cosd,rde[j]-rde[i])*3600),2),round(float(mag(med[j])-mag(med[i])),2),float(dj),round(float(dj/(rms[j]/np.sqrt(ni))),1)])
        d['nbrs']=nbs
        return d
    lo_=np.zeros(goodf.sum()); hi_=np.zeros(goodf.sum()); nn_=np.zeros(goodf.sum())
    for a in range(0,len(use),4000):
        Z=(R[use[a:a+4000]][:,goodf]-1)/rms[use[a:a+4000],None]; lo_+=np.nansum(Z<-3,0); hi_+=np.nansum(Z>3,0); nn_+=np.isfinite(Z).sum(0)
    lowfrac=lo_/np.maximum(nn_,1); highfrac=hi_/np.maximum(nn_,1); del Z
    DIAG=float(os.environ.get('TS_DIAG_SNR','6'))
    for k,i in enumerate(use):
        r=res[k]; q=SE[k]
        nan=dict(snr=np.nan,P=np.nan,t0=np.nan,D=np.nan,dep=np.nan)
        n=r['n'] if r else nan; f_=r['f'] if r else nan
        srows.append([float(rra[i]),float(rde[i]),float(mag(med[i])),float(cov[i]),float(rms[i]),n['snr'],n['P'],n['t0'],n['D'],n['dep'],
                     f_['snr'],f_['P'],f_['t0'],f_['D'],f_['dep'],n.get('oddeven_sig',np.nan),n.get('sec_sig',np.nan),n.get('n_in',-1),n.get('n_tr',-1),
                     q['n']['snr'],q['n']['t0'],q['n']['D'],q['n']['dep'],q['f']['snr'],q['f']['t0'],q['f']['D'],q['f']['dep'],gidx,int(i),int(useap[i])])
        for ev,sgn,tag in ((n,1,'n'),(f_,-1,'f'),(q['n'],1,'se_n'),(q['f'],-1,'se_f')):
            if ev['snr']>=DIAG:
                dd=diag(i,ev,sgn); dd.update(kind=tag,group=gidx,i=int(i),ra=float(rra[i]),dec=float(rde[i]),mag=float(mag(med[i])),rms=float(rms[i]),**{k_:(float(v) if v==v else None) for k_,v in ev.items() if not isinstance(v,(list,dict))})
                dlist.append(dd)
    # keep light curves of the strongest events and the flipped-control top for inspection
    sn=np.array([max(r['n']['snr'] if r else 0,q['n']['snr']) for r,q in zip(res,SE)])
    top=list(np.argsort(-sn)[:150])
    KS=os.environ.get('TS_KEEP_SNR')   # optional: also keep every star whose single-event SNR >= this (times as BJD-2461000)
    if KS: top=sorted(set(top)|set(np.where(np.array([q['n']['snr'] for q in SE])>=float(KS))[0].tolist()))
    for k in top:
        i=use[k]; keep_lc[f'{g[0]}_{g[1]}_{i}']=np.c_[tg-(2461000 if KS else 0),R[i,goodf],DX[i,goodf],DY[i,goodf]].astype(np.float32)
    gi['bls']=bool(dense); summary['groups'].append(gi)
    # precision table
    m_=mag(med[use]); prec=[]
    for lo in np.arange(14,26,0.5):
        s=(m_>=lo)&(m_<lo+0.5)
        if s.sum()>=5:
            rb=np.nan
            if nb>1:
                Rg=R[use][s][:,goodf]; Rb=[]
                for bkk in np.unique(blocks[goodf]):
                    c_=np.where(blocks[goodf]==bkk)[0]; k_=len(c_)//nb
                    if k_>=3: Rb.append(np.nanmean(Rg[:,c_[:k_*nb]].reshape(len(Rg),k_,nb),2))
                if Rb:
                    Rb=np.concatenate(Rb,1); rb=float(np.nanmedian(1.4826*np.nanmedian(np.abs(Rb-np.nanmedian(Rb,1)[:,None]),1)))
            prec.append((float(lo+0.25),int(s.sum()),float(np.nanmedian(rms[use][s])),rb))
    gi['precision']=prec; gi['bin_n']=nb
json.dump(summary,open(f'{out}/summary.json','w'),indent=1)
np.savez_compressed(f'{out}/stars.npz',cols=np.array(srows,dtype=np.float64),names=np.array(COLNAMES))
json.dump(dlist,open(f'{out}/events.json','w'))
if injall: json.dump(injall,open(f'{out}/inj.json','w'))
if EBLC: np.savez_compressed(f'{out}/ebinj_lc.npz',**EBLC)
if EBN and EBP: json.dump({k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in EBP.items()},open(f'{out}/ebinj.json','w'))
if os.environ.get('TS_ONLYINJ'): sys.exit(0)
np.savez_compressed(f'{out}/lc_top.npz',**keep_lc)
log('done stars',len(srows),'events',len(dlist))
