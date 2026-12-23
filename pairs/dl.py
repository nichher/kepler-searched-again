"""dl.py PLATE [BIN] -> /dev/shm/hp/PLATE.fits.fz + PLATE.json (metadata). Public DASCH service, no key."""
import json,urllib.request,time,sys,os,shutil
def pkg(pid,b=1):
    r=urllib.request.Request("https://api.starglass.cfa.harvard.edu/public/dasch/dr7/mosaic_package",data=json.dumps(dict(plate_id=pid,binning=b)).encode(),headers={"Content-Type":"application/json","Accept":"application/json","User-Agent":"plate-pair-study/0.1"})
    for k in range(5):
        try:
            d=json.load(urllib.request.urlopen(r,timeout=60))
            if 'baseFitsUrl' in d: return d
            raise RuntimeError(str(d)[:200])
        except Exception as e:
            print(pid,'pkg retry',repr(e)[:200],flush=True); time.sleep(20*(k+1))
    raise SystemExit('no package for '+pid)
def link(pid,b):
    """documented public endpoint GET /plates/p/{id}/mosaic (the package endpoint sometimes returns links that are already expired)"""
    q=urllib.request.Request(f'https://api.starglass.cfa.harvard.edu/public/plates/p/{pid}/mosaic?bin_factor={b:02d}',headers={'User-Agent':'plate-pair-study/0.1','Accept':'application/json'})
    d=json.load(urllib.request.urlopen(q,timeout=60)); return d['presigned_link'],d['object_size']
def fetch(pid,b=1,out=os.environ.get('HP_TMP','/dev/shm/hp').rstrip('/')):
    fn=f'{out}/{pid}.fits.fz'
    if os.path.exists(fn): return fn
    for k in range(4):
        d=pkg(pid,b); d.pop('baseFitsUrl'); json.dump(d,open(f'{out}/{pid}.json','w')); t=time.time()
        try:
            url,size=link(pid,b)
            if size!=d['baseFitsSize']: raise RuntimeError(f'two services disagree on size {size} {d["baseFitsSize"]}')
            with urllib.request.urlopen(url,timeout=60) as x, open(fn+'.part','wb') as f: shutil.copyfileobj(x,f,1<<20)
            n=os.path.getsize(fn+'.part')
            if n!=d['baseFitsSize']: raise RuntimeError(f'size {n} != {d["baseFitsSize"]}')
            os.replace(fn+'.part',fn); print(pid,round(n/1e6),'MB',round(time.time()-t),'s',flush=True); return fn
        except Exception as e: print(pid,'dl retry',repr(e)[:200],flush=True); time.sleep(300 if '403' in repr(e) else 10*(k+1))   # the service may repeat an expired link for a while
    raise SystemExit('download failed '+pid)
if __name__=='__main__': fetch(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 1)
