"""Scan parquet footers of Roman L4 catalogs: s_region, start time, exposure time, quality. Usage: footers.py PROG SUBSTR OUT.json"""
import sys,json,re,concurrent.futures as cf,pyarrow.parquet as pq
from rcat import RangeFile,BASE
prog,sub,out=sys.argv[1],sys.argv[2],sys.argv[3]
import os
r=json.load(open(os.environ.get('ROMAN_INV','inventory.json')))  # output of tools/roman/inv.py
ns=sorted(n for n in r[prog]['L4']['names'] if n.endswith('_cat.parquet') and re.search(sub,n))
K={'s_region':'roman.meta.wcsinfo.s_region','t0':'roman.meta.exposure.start_time','texp':'roman.meta.exposure.exposure_time',
   'q':'roman.meta.exposure.engineering_quality','prob':'roman.meta.exposure.data_problem','tra':'roman.meta.pointing.target_ra',
   'tdec':'roman.meta.pointing.target_dec','pa':'roman.meta.pointing.pa_v3','zp':'roman.meta.photometry.conversion_megajanskys'}
def get(n):
    try:
        f=RangeFile(f'{BASE}/{prog}/L4/{n}'); m=pq.ParquetFile(f).schema_arrow.metadata
        d={k:m.get(v.encode(),b'').decode() for k,v in K.items()}
        d['poly']=[float(x) for x in d.pop('s_region').split()[2:10]]
        d['nrow']=pq.ParquetFile(f).metadata.num_rows; d['size']=f.size; d['n']=n; return d
    except Exception as e: return {'n':n,'err':str(e)[:100]}
res=[]
with cf.ThreadPoolExecutor(48) as ex:
    for i,x in enumerate(ex.map(get,ns)):
        res.append(x)
        if i%2000==0: print(i,len(ns),flush=True)
json.dump(res,open(out,'w')); print('done',len(res),sum('err' in x for x in res))
