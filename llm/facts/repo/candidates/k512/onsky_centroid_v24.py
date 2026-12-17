import sys, math, numpy as np
sys.path.insert(0, 'tools/analysis'); sys.argv=['x']
import vet_periodic as vp
c=dict(kic='11259686', period_d=18.52379, epoch_mjd=55684.502, duration_h=1.5)
files=vp.fetch(11259686, 'lc_cache')
o,_=vp.vet(c, files, ())
vp.verdict(o,3)
print({k:o.get(k) for k in ('depth_ppm','snr','snr_clip','cen_sig','cen_offset_pix','cen_sig_det','cen_offset_pix_det','cen_ra_mas','cen_dec_mas','cen_n_quarters','pass','fails','warn')})
# per-quarter shifts on the sky (same steps as vp.centroid_on_sky)
lc=dict(vp.load_lc(files)); t,q=lc['t'],lc['q']
good=(q==0)&np.isfinite(t)&np.isfinite(lc['pdc'])
for k in lc: lc[k]=lc[k][good]
t,qt=lc['t'],lc['qt']; P,ep,dur=c['period_d'],c['epoch_mjd'],c['duration_h']/24
ph=(t-ep+0.5*P)%P-0.5*P; intr=np.abs(ph)<0.5*dur; mask=np.abs(ph)<dur; win=max(1.0,4*dur); nin=max(1,int(round(dur/vp.CAD)))
res=lc['pdc']/vp.detrend(t,lc['pdc'],qt,mask,win)-1; oot=~mask&np.isfinite(res)
print('quarter n_in  dRA_mas  dDec_mas  err_mas')
for qq in np.unique(qt):
    sel=qt==qq
    cd=np.array([[lc['cd11'][sel][0],lc['cd12'][sel][0]],[lc['cd21'][sel][0],lc['cd22'][sel][0]]])
    if not (intr&sel).any() or not np.all(np.isfinite(cd)): continue
    sh=[];er=[]
    for key in ('cx','cy'):
        x=np.where(sel,lc[key],np.nan); r=x-vp.detrend(t,x,qt,mask,win)
        d,k=vp.box(-r,intr&sel); en=vp.noise_per_window(r,oot&sel&np.isfinite(r),nin); sh.append(d); er.append(en*math.sqrt(nin/max(k,1)))
    v=cd@np.array(sh)*3.6e6; e=np.sqrt(np.diag(cd@np.diag(np.square(er))@cd.T))*3.6e6
    print(f'{int(qq):7d} {int((intr&sel).sum()):4d} {v[0]:8.3f} {v[1]:8.3f}  {e[0]:.3f}/{e[1]:.3f}')
s,C,nq=vp.centroid_on_sky(lc,t,qt,mask,intr,oot,win,nin)
s=s*3.6e6; C=C*3.6e6**2
print('combined', s.round(4), 'err', np.sqrt(np.diag(C)).round(4), 'corr', round(C[0,1]/math.sqrt(C[0,0]*C[1,1]),3), 'nq', nq)
for name,e in (('neighbour host',np.array([0.175,0.030])),('target host',np.array([0.0412,-0.020])),('no shift',np.zeros(2))):
    d=s-e; chi=float(d@np.linalg.solve(C,d)); print(f'{name:15s} chi2 {chi:.2f} (2 dof)')
# without Q0/Q1 (3 cadences each, discrepant)
sel=~np.isin(qt,[0,1])
lc2={k:v[sel] for k,v in lc.items()}
r=vp.centroid_on_sky(lc2,t[sel],qt[sel],mask[sel],intr[sel],oot[sel],win,nin)
s2=r[0]*3.6e6; C2=r[1]*3.6e6**2
print('without Q0,Q1', s2.round(4), 'err', np.sqrt(np.diag(C2)).round(4))
for name,e in (('neighbour host',np.array([0.175,0.030])),('target host',np.array([0.0412,-0.020]))):
    d=s2-e; print(f'  {name:15s} chi2 {float(d@np.linalg.solve(C2,d)):.2f}')
