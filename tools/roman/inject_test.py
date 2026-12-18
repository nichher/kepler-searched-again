"""Injection-recovery test of blend_image.analyse: inject PSF companions at known sep/PA/dF146 into a real exposure, rerun, compare recovered dmag and detection with the contrast curve.
usage: inject_test.py RA DEC EXPOSURE_NAME OUT.json"""
import sys,io,json,math,os
sys.path.insert(0,'/tmp/rpw/tools/roman')
import numpy as np, pyarrow.parquet as pq, asdf
import blend_image as B
ra,de,n,out=float(sys.argv[1]),float(sys.argv[2]),sys.argv[3]+'_cal.asdf',sys.argv[4]
prog=n[2:6]
cat=pq.read_table(io.BytesIO(B.fetch(f"{B.BASE}/{prog}/L4/{n.replace('_cal.asdf','_cat.parquet')}"))).to_pandas()
open('/tmp/inj.asdf','wb').write(B.fetch(f'{B.BASE}/{prog}/L2/{n}'))
with asdf.open('/tmp/inj.asdf',lazy_load=True,memmap=False) as af:
    rr=af.tree['roman']; d0=np.asarray(rr['data'],float); dq=np.asarray(rr['dq']); er=np.asarray(rr['err'],float)
os.remove('/tmp/inj.asdf')
good=(cat.kron_flux>0)&np.isfinite(cat.kron_abmag); zp=float(np.nanmedian(cat.kron_abmag[good]+2.5*np.log10(cat.kron_flux[good])))
s=np.hypot((cat.ra_psf-ra)*math.cos(math.radians(de))*3600,(cat.dec_psf-de)*3600); t=cat.loc[s.idxmin()]
A,_,_=B.affine(cat,t.x_psf,t.y_psf,ra,de); Ai=np.linalg.inv(A)
P,fscale,npsf=B.build_psf(d0,dq,cat,t.x_psf,t.y_psf,zp)
base=B.analyse('x',ra,de,d0,dq,er,cat,prog,'f146',n)
Fp=10**(-0.4*(base['primary_mag']-zp))/fscale   # fitted primary flux (PSF-normalised units)
res=[]
for sep in (0.3,0.4,0.5,0.8,1.0,2.0,3.0):
    for pa in (20,110,200,290):
        for dm in (3,4,5,6,7,8):
            dE,dN=sep*math.sin(math.radians(pa)),sep*math.cos(math.radians(pa))
            dx,dy=Ai@np.array([dE,dN]); F=Fp*10**(-0.4*dm)
            d=d0.copy(); H=B.H
            xc,yc=t.x_psf+dx,t.y_psf+dy; xi,yi=int(round(xc)),int(round(yc))
            from scipy import ndimage
            S=ndimage.shift(P,(yc-yi,xc-xi),order=3,mode='constant')*F
            d[yi-H:yi+H+1,xi-H:xi+H+1]+=S
            r=B.analyse('x',ra,de,d,dq,er,cat,prog,'f146',n)
            # detected = a companion within 0.2" of the injected position
            hit=[c for c in r.get('companions',[]) if math.hypot(c['dE']-dE,c['dN']-dN)<0.2]
            rec=hit[0]['dmag'] if hit else None
            # curve limit at this sep
            cc=r.get('contrast',[]); lim=next((c[1] for c in cc if abs(c[0]-round(sep*10-0.5)/10-0.05)<0.03),None) if cc else None
            res.append(dict(sep=sep,pa=pa,dm=dm,rec=rec,snr=hit[0]['snr'] if hit else None,curve=lim))
        print(sep,pa,flush=True)
json.dump(dict(base=base,res=res),open(out,'w'))
