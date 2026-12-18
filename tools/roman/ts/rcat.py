"""Projected (column-subset) reads of public Roman L4 parquet catalogs over HTTP range requests."""
import io,time,urllib.request
import numpy as np,pyarrow.parquet as pq
BASE='https://stpubdata.s3.amazonaws.com/roman/public'
class RangeFile(io.RawIOBase):
    def __init__(s,url,tail=65536):
        s.url=url; s.pos=0; s.nreq=0
        b,hdr=s._get(f'bytes=-{tail}')
        s.size=int(hdr.get('Content-Range').split('/')[-1]); s.tail=b; s.tail0=s.size-len(b)
    def _get(s,rng):
        for a in range(4):
            try:
                r=urllib.request.urlopen(urllib.request.Request(s.url,headers={'Range':rng}),timeout=120)
                s.nreq+=1; return r.read(),r.headers
            except Exception as e:
                err=e; time.sleep(1+2*a)
        raise err
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.pos
    def seek(s,o,wh=0):
        s.pos={0:o,1:s.pos+o,2:s.size+o}[wh]; return s.pos
    def read(s,n=-1):
        if n is None or n<0: n=s.size-s.pos
        lo,hi=s.pos,min(s.size,s.pos+n)
        if hi<=lo: return b''
        if lo>=s.tail0: b=s.tail[lo-s.tail0:hi-s.tail0]
        else: b,_=s._get(f'bytes={lo}-{hi-1}')
        s.pos=hi; return b
    def readinto(s,buf):
        b=s.read(len(buf)); buf[:len(b)]=b; return len(b)
COLS=['ra_psf','dec_psf','psf_flux','psf_flux_err','aper04_flux','aper04_flux_err','psf_flags','image_flags','sharpness','psf_gof','x_psf','y_psf']
META=['roman.meta.exposure.start_time','roman.meta.exposure.exposure_time','roman.meta.exposure.engineering_quality',
      'roman.meta.exposure.data_problem','roman.meta.pointing.target_ra','roman.meta.pointing.target_dec','roman.meta.pointing.pa_v3']
def fetch(prog,name,cols=COLS):
    f=RangeFile(f'{BASE}/{prog}/L4/{name}')
    pf=pq.ParquetFile(f); m=pf.schema_arrow.metadata
    t=pf.read(columns=cols)
    d={c:np.asarray(t[c]) for c in cols}
    d['meta']={k.split('.')[-1] if 'pointing' not in k else 'p_'+k.split('.')[-1]:m[k.encode()].decode() for k in META if k.encode() in m}
    d['n']=name; d['nreq']=f.nreq
    return d
if __name__=='__main__':
    import sys,json
    t=time.time(); d=fetch(sys.argv[1],sys.argv[2]); print(len(d['psf_flux']),d['nreq'],d['meta'],round(time.time()-t,2))
