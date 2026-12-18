"""List Roman L4 catalogue sources within R arcsec of each input star (all public exposures covering it)."""
import sys,io,csv,json,urllib.request,numpy as np,pyarrow.parquet as pq
from matplotlib.path import Path
stars=list(csv.DictReader(open(sys.argv[1]))); R=float(sys.argv[2]); fps=sum((json.load(open(f)) for f in sys.argv[3:]),[])
cache={}
def cat(n):
    prog=n[2:6]; c=n.replace('_cal.asdf','_cat.parquet')
    if c not in cache:
        b=urllib.request.urlopen(f'https://stpubdata.s3.amazonaws.com/roman/public/{prog}/L4/{c}',timeout=180).read()
        cache[c]=pq.read_table(io.BytesIO(b),columns=['ra_psf','dec_psf','psf_flux','aper02_flux','psf_flags','is_extended','sharpness']).to_pandas()
    return cache[c]
out=[]
for s in stars:
    ra,dec=float(s['ra']),float(s['dec'])
    for fp in fps:
        if len(fp['poly'])!=8: continue
        p=np.array(fp['poly']).reshape(4,2)
        if not Path(p).contains_point((ra,dec)): continue
        df=cat(fp['n']); dra=(df.ra_psf-ra)*np.cos(np.radians(dec))*3600; ddec=(df.dec_psf-dec)*3600; sep=np.hypot(dra,ddec)
        near=df[sep<R].assign(sep=sep[sep<R],dE=dra[sep<R],dN=ddec[sep<R]).sort_values('sep')
        if not len(near): out.append(dict(kepid=s['kepid'],exp=fp['n'],note='no source within R')); continue
        prim=near.iloc[0]
        for _,x in near.iterrows():
            out.append(dict(kepid=s['kepid'],exp=fp['n'],sep=round(x.sep,3),dE=round(x.dE,3),dN=round(x.dN,3),
                 dmag=round(-2.5*np.log10(x.psf_flux/prim.psf_flux),2) if x.psf_flux>0 and prim.psf_flux>0 else None,
                 flux=round(float(x.psf_flux),1),flags=int(x.psf_flags),ext=bool(x.is_extended)))
w=csv.DictWriter(open(sys.argv[1].replace('.csv','_nbrs.csv'),'w'),fieldnames=['kepid','exp','sep','dE','dN','dmag','flux','flags','ext','note']);w.writeheader();w.writerows(out)
print(len(out),'rows')
