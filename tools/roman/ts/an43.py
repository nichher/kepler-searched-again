"""usage: an43.py RED.npy KOIS.csv - OUTPREFIX TARGETS.csv   (env A_SHIFTS=N: N shifted-ephemeris controls)
Program 1043: per-filter light curves of Kepler KOI hosts, predicted transits from Kepler ephemerides,
recovered depths per filter, chromaticity test, neighbour (which source varies) test."""
import sys,os,json,csv,re,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','bulge'))
from match import match_host   # MAI-2 job 19 #2: nearest source, not the brightest
import chrom                    # MAI-2 job 19 #1: correlated-noise errors + control-calibrated p-values
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy import stats
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
import astropy.units as u
red=list(np.load(sys.argv[1],allow_pickle=True)); kois=list(csv.DictReader(open(sys.argv[2]))); extra=sys.argv[3] if len(sys.argv)>3 else None
out=sys.argv[4] if len(sys.argv)>4 else 'an43'
red=[r for r in red if 'err' not in r]
print('catalogs',len(red))
geo=EarthLocation.from_geocentric(0,0,0,unit=u.m)
filt=np.array([r['n'].split('_')[3] for r in red]); det=np.array([int(r['n'].split('_')[2][3:]) for r in red])
tutc=Time([r['meta']['start_time'] for r in red],format='isot',scale='utc',location=geo)+np.array([float(r['meta']['exposure_time']) for r in red])/2*u.s
cen=SkyCoord(294.3*u.deg,46.4*u.deg); bjd=(tutc.tdb+tutc.light_travel_time(cen)).jd   # <1 s variation over the field
gkey=np.array([f"{f}_{d}_{round(float(r['meta']['p_target_ra'])/0.01)}_{round(float(r['meta']['p_target_dec'])/0.01)}_{round(float(r['meta']['p_pa_v3'])/2)}" for f,d,r in zip(filt,det,red)])
print('filters',dict(zip(*np.unique(filt,return_counts=True))),'groups',len(set(gkey)),'BJD span',bjd.min()-2454833,bjd.max()-bjd.min())
# ---- per-group zero points from bright stars
zp=np.full(len(red),np.nan); zs=np.full(len(red),np.nan)
for g in set(gkey):
    ii=np.where(gkey==g)[0]
    ref=red[ii[len(ii)//2]]; s=(ref['psf_flags']==0)&(ref['aper04_flux']>0)
    cosd=np.cos(np.radians(46.4)); tr=cKDTree(np.c_[ref['ra_psf'][s]*cosd,ref['dec_psf'][s]]); rf=ref['aper04_flux'][s]
    M=np.full((s.sum(),len(ii)),np.nan)
    for k,j in enumerate(ii):
        r=red[j]; d,q=tr.query(np.c_[r['ra_psf']*cosd,r['dec_psf']],distance_upper_bound=0.1/3600); m=np.isfinite(d)&(r['psf_flags']==0)
        M[q[m],k]=r['aper04_flux'][m]
    med=np.nanmedian(M,1); covg=np.isfinite(M).mean(1)
    b=(covg>=0.7)&(med>0); b&=med<np.nanpercentile(med[b],98) if b.sum()>20 else b
    if b.sum()<5: continue
    Q=M[b]/med[b,None]; zp[ii]=np.nanmedian(Q,0); zs[ii]=1.4826*np.nanmedian(np.abs(Q/zp[ii][None,:]-1),0)
okc=np.isfinite(zp)&(zs<3*np.nanmedian(zs))
gs={g:int(okc[gkey==g].sum()) for g in set(gkey)}; okc&=np.array([gs[g]>=8 for g in gkey])
print('catalogs kept after zp-scatter and group-size cuts',okc.sum(),'of',len(okc),'median zp scatter',np.nanmedian(zs))
zp[~okc]=np.nan
print('zp finite',np.isfinite(zp).mean(),'zp robust scatter',1.4826*np.nanmedian(np.abs(zp-np.nanmedian(zp))))
# ---- KOI ephemerides
hosts=defaultdict(list)
for k in kois: hosts[k['kepid']].append(k)
T={}
for r in csv.DictReader(open(sys.argv[5])): T[r['id']]=(float(r['ra']),float(r['dec']))
def lc_for(ra0,de0,rad=1.0):
    """per-catalog nearest-source photometry around a sky position; refine position first."""
    c=np.cos(np.radians(de0)); pos=[]
    for j,r in enumerate(red):
        d=np.hypot((r['ra_psf']-ra0)*c,r['dec_psf']-de0)*3600
        if not len(d): continue
        mh=match_host(ra0,de0,r['ra_psf'],r['dec_psf'],None,rad=rad)
        if mh['index'] is not None and not mh['ambiguous']:
            k=mh['index']; pos.append((r['ra_psf'][k],r['dec_psf'][k]))
    if not pos: return None
    ra1,de1=np.median(np.array(pos),0)
    rows=[]
    for j,r in enumerate(red):
        d=np.hypot((r['ra_psf']-ra1)*c,r['dec_psf']-de1)*3600
        if not len(d): continue
        k=np.argmin(d)
        if d[k]<0.12 and 16<r['x_psf'][k]<4072 and 16<r['y_psf'][k]<4072: rows.append((j,r['aper04_flux'][k],r['psf_flux'][k],r['aper04_flux_err'][k],r['psf_flags'][k],d[k]))
    return ra1,de1,np.array(rows)
def norm(rows,col):
    j=rows[:,0].astype(int); f=rows[:,col]/zp[j]; g=gkey[j]; n=np.full(len(f),np.nan)
    for gg in set(g):
        m=(g==gg)&np.isfinite(f)
        if m.sum()>=5: n[m]=f[m]/np.nanmedian(f[m])
    return j,n
res={}; lcs={}
for kid,ks in hosts.items():
    if kid not in T: continue
    o=lc_for(*T[kid])
    if o is None or len(o[2])<10: res[kid]=dict(status='no data'); continue
    ra1,de1,rows=o
    j,na=norm(rows,1); _,npf=norm(rows,2)
    t=bjd[j]; fl=filt[j]
    # choose photometry per filter by robust scatter
    best={}
    for f in np.unique(fl):
        m=fl==f; ra_=1.4826*np.nanmedian(np.abs(na[m]-1)); rp_=1.4826*np.nanmedian(np.abs(npf[m]-1))
        best[f]=('aper',ra_) if (ra_<=rp_ or not np.isfinite(rp_)) else ('psf',rp_)
    y=np.array([na[i] if best[fl[i]][0]=='aper' else npf[i] for i in range(len(j))])
    lcs[kid]=dict(t=t,f=fl,y=y)
    sat=float(np.mean(rows[:,4]!=0))
    hr=dict(ra=ra1,dec=de1,sep_kic=float(np.hypot((ra1-T[kid][0])*np.cos(np.radians(de1)),de1-T[kid][1])*3600),n=len(j),flagged_frac=sat,
            rms={f:float(v[1]) for f,v in best.items()},phot={f:v[0] for f,v in best.items()},kois={})
    import os
    SH=[0.0]+(list(np.linspace(0.1,0.9,int(os.environ.get('A_SHIFTS','0')))) if os.environ.get('A_SHIFTS') else [])
    hr['ctrl']={}
    for shift in SH:
     for k in ks:
         P=float(k['koi_period']); T0=float(k['koi_time0bk'])+2454833+shift*float(k['koi_period'])
         eP=max(abs(float(k['koi_period_err1'] or 0)),abs(float(k['koi_period_err2'] or 0))); eT=max(abs(float(k['koi_time0bk_err1'] or 0)),abs(float(k['koi_time0bk_err2'] or 0)))
         dur=float(k['koi_duration'])/24
         N=np.round((t-T0)/P); Tc=T0+N*P; sig=np.sqrt(eT**2+(N*eP)**2)
         dt=t-Tc; intr=np.abs(dt)<0.4*dur; oot=np.abs(dt)>0.75*dur
         kr=dict(disp=k['koi_disposition'],P=P,dur_h=dur*24,kep_depth=float(k['koi_depth'] or 'nan'),sigT_h=float(np.median(sig)*24) if len(sig) else None,
                 n_in=int(intr.sum()),n_tr=int(len(set(N[intr]))),timing_ok=bool(np.median(sig)<0.25*dur))
         dep={}
         gg=gkey[j]
         for f in np.unique(fl):
             m=fl==f
             # out-of-transit reference from the SAME normalisation groups (visits) as the in-transit points,
             # so visit offsets do not enter the depth; error from the scatter of n_in-point block means
             # (correlated noise), not the white per-frame scatter
             gin=set(gg[m&intr]); mo=m&oot&np.isin(gg,list(gin))
             yi=y[m&intr]; yi=yi[np.isfinite(yi)]; okk=np.isfinite(y)&mo; yo=y[okk]
             if len(yi)>=1 and len(yo)>=5:
                 e_,meas_=chrom.depth_err(yo,len(yi),groups=gg[okk])
                 dep[f]=(float(1e6*(np.median(yo)-np.mean(yi))),float(1e6*e_),int(len(yi)),bool(meas_))
         kr['depth']=dep
         if dep:
             d=np.array([v[0] for v in dep.values()]); e=np.array([v[1] for v in dep.values()]); w=1/e**2
             mu=np.sum(w*d)/w.sum(); kr['depth_all']=(float(mu),float(1/np.sqrt(w.sum())))
             bl=[dep[f] for f in ('f062','f087') if f in dep]; rd=[dep[f] for f in ('f184','f213') if f in dep]
             if bl and rd:
                 wb=np.array([1/x[1]**2 for x in bl]); db=np.sum(wb*np.array([x[0] for x in bl]))/wb.sum(); eb=1/np.sqrt(wb.sum())
                 wr=np.array([1/x[1]**2 for x in rd]); dr=np.sum(wr*np.array([x[0] for x in rd]))/wr.sum(); er=1/np.sqrt(wr.sum())
                 kr['blue_red']=(float(db),float(eb),float(dr),float(er))
         # neighbour test: every source within 12" (stored rows go to 40") during the same in-transit epochs
         if intr.sum()>=2 and kr['timing_ok']:
             nb=[]; jin=set(j[intr]); 
             c=np.cos(np.radians(de1)); seen=[]
             r0=red[j[0]]
             cand=[]
             for jj in list(j[intr])[:1]+list(j[oot])[:1]:
                 r=red[jj]; d=np.hypot((r['ra_psf']-ra1)*c,r['dec_psf']-de1)*3600
                 for q in np.where((d>0.3)&(d<12))[0]: cand.append((r['ra_psf'][q],r['dec_psf'][q]))
             for (a,b) in cand:
                 if any(np.hypot((a-x)*c,b-y_)*3600<0.3 for x,y_ in seen): continue
                 seen.append((a,b))
                 rws=[]
                 for jj in np.r_[j[intr],j[oot]]:
                     r=red[jj]; d=np.hypot((r['ra_psf']-a)*c,r['dec_psf']-b)*3600
                     if len(d) and d.min()<0.12: q=np.argmin(d); rws.append((jj,r['aper04_flux'][q],r['psf_flux'][q]))
                 if len(rws)<8: continue
                 rws=np.array(rws); jn,yn=norm(np.c_[rws,np.zeros((len(rws),3))],1)
                 ii_=np.isin(jn,j[intr]); 
                 if ii_.sum()<2 or (~ii_).sum()<5: continue
                 yo=yn[~ii_]; s_=1.4826*np.nanmedian(np.abs(yo-np.nanmedian(yo)))
                 dd=(np.nanmedian(yo)-np.nanmean(yn[ii_])); ee=s_*np.sqrt(1/ii_.sum()+1/(~ii_).sum())
                 fmag=-2.5*np.log10(np.nanmedian(rws[:,1])/np.nanmedian(rows[:,1]))
                 nb.append(dict(sep=float(np.hypot((a-ra1)*c,b-de1)*3600),dmag=float(fmag),depth_ppm=float(1e6*dd),err_ppm=float(1e6*ee),sig=float(dd/ee) if ee>0 else 0))
             kr['nbrs']=sorted(nb,key=lambda x:-x['sig'])[:5]
         kn_=k['kepoi_name']
         if shift==0: hr['kois'][kn_]=kr
         elif kr['timing_ok'] and kr['n_in']>0: hr['ctrl'].setdefault(kn_,[]).append(dict(shift=float(shift),depth_all=kr.get('depth_all'),depth={f:v[0] for f,v in kr['depth'].items()},nbr_maxsig=max([n['sig'] for n in kr.get('nbrs',[])],default=None),n_in=kr['n_in']))
    # chromaticity: per-filter depths vs their mean with correlated-noise errors, calibrated on this host's own
    # shifted-ephemeris controls (A_SHIFTS); without >= 10 controls the test is reported as uncalibrated
    for kn_,kr in hr['kois'].items():
        dep=kr.get('depth') or {}
        if len(dep)<3: continue
        fs=sorted(dep); C=[[c['depth'].get(f,np.nan) for f in fs] for c in hr['ctrl'].get(kn_,[])]
        kr['chrom']=chrom.chrom_test([dep[f][0] for f in fs],[dep[f][1] for f in fs],np.array(C) if len(C) else None)
        kr['chrom']['filters']=fs
    res[kid]=hr
json.dump(res,open(out+'.json','w'),indent=1,default=float)
np.save(out+'_lcs.npy',np.array([lcs],dtype=object),allow_pickle=True)
print('hosts with data',sum(1 for v in res.values() if 'kois' in v))
