"""Fetch Roman L4 per-exposure source catalogs (public S3) for one program/detector/filter and keep a reduced table."""
import sys,io,json,urllib.request,concurrent.futures as cf
import numpy as np,pyarrow.parquet as pq
prog,det,filt,out=sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4]
r=json.load(open('inventory.json'))
ns=sorted(n for n in r[prog]['L4']['names'] if f'_wfi{det}_{filt}_' in n and n.endswith('_cat.parquet'))
cols=['ra_psf','dec_psf','psf_flux','psf_flux_err','aper04_flux','aper04_flux_err','psf_flags','image_flags','is_extended','sharpness']
def get(n):
    for a in range(3):
        try:
            b=urllib.request.urlopen(f'https://stpubdata.s3.amazonaws.com/roman/public/{prog}/L4/{n}',timeout=180).read();break
        except Exception: b=None
    if b is None: return None
    f=pq.ParquetFile(io.BytesIO(b)); m=f.schema_arrow.metadata
    t=f.read(columns=cols)
    return dict(n=n,t0=m[b'roman.meta.exposure.start_time'].decode(),texp=float(m[b'roman.meta.exposure.exposure_time']),
                **{c:np.asarray(t[c]) for c in cols})
res=[]
with cf.ThreadPoolExecutor(16) as ex:
    for x in ex.map(get,ns):
        if x: res.append(x)
np.save(out,np.array(res,dtype=object),allow_pickle=True)
print(len(ns),len(res)); missing=sorted(set(ns)-{x['n'] for x in res})
if missing: print('FAILED downloads:',len(missing),missing[:5])
