"""Second tier of the star list, 13.2 <= G < 14.5, whole sky, by Gaia's asynchronous service. gaiadeep.py [slices...]; files HP_GAIA+'2'/NNN.npy (14 bytes a star)"""
import urllib.request,urllib.parse,time,sys,os,re,numpy as np,csv,io
P2=os.environ.get('HP_GAIA','/dev/shm/hp/gp').rstrip('/')+'2'; n=2**59//8; U='https://gea.esac.esa.int/tap-server/tap/async'
DT=[('ra','u4'),('de','i4'),('g','i2'),('pr','i2'),('pd','i2')]
def job(lo,hi):
    q=f"SELECT ra,dec,phot_g_mean_mag,pmra,pmdec FROM gaiadr3.gaia_source WHERE phot_g_mean_mag>=13.2 AND phot_g_mean_mag<14.5 AND source_id>={lo} AND source_id<{hi}"
    r=urllib.request.urlopen(U,urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',PHASE='RUN',MAXREC=3000000,QUERY=q)).encode(),timeout=120); u=r.geturl()
    while True:
        time.sleep(5); ph=urllib.request.urlopen(u+'/phase',timeout=60).read().decode().strip()
        if ph in('COMPLETED','ERROR','ABORTED'): break
    if ph!='COMPLETED': raise RuntimeError(ph)
    return urllib.request.urlopen(u+'/results/result',timeout=600)
def fill(ks):
    """consecutive slices in one job"""
    import fcntl
    os.makedirs(P2,exist_ok=True)
    with open(P2+'/lock','w') as lk:
        fcntl.flock(lk,fcntl.LOCK_EX); ks=[k for k in ks if not os.path.exists(f'{P2}/{k:03d}.npy')]
        i=0; mxj=8
        while i<len(ks):
            j=i
            while j+1<len(ks) and ks[j+1]==ks[j]+1 and j-i<mxj-1: j+=1
            t=time.time()
            buf=None
            for tr in range(4):
                try: f=job(ks[i]*n,(ks[j]+1)*n); f.readline(); buf=f.read(); break
                except Exception as e: print('gaia deep retry',repr(e)[:120],flush=True); time.sleep(30)
            if buf is None: raise RuntimeError('Gaia deep list failed')
            nr=buf.count(b'\n')
            if nr>=2999000 or nr==50000:
                if j==i: raise RuntimeError('row limit reached')
                mxj=max(1,(j-i+1)//2); continue
            mxj=8
            import pandas as pd
            a=pd.read_csv(io.BytesIO(buf),header=None,dtype=float).fillna(0).values; del buf
            from astropy_healpix import HEALPix; import astropy.units as un
            k8=HEALPix(nside=8,order='nested').lonlat_to_healpix(a[:,0]*un.deg,a[:,1]*un.deg)//8
            for k in ks[i:j+1]:
                b=a[k8==k]; o=np.zeros(len(b),DT); o['ra']=np.minimum(b[:,0]/360*2**32,2**32-1); o['de']=b[:,1]*2e7; o['g']=b[:,2]*1000; o['pr']=b[:,3].clip(-32000,32000); o['pd']=b[:,4].clip(-32000,32000)
                np.save(f'{P2}/{k:03d}.tmp.npy',o); os.replace(f'{P2}/{k:03d}.tmp.npy',f'{P2}/{k:03d}.npy')
            print('deep',ks[i],'-',ks[j],len(a),round(time.time()-t),'s',flush=True); i=j+1
def read(k):
    a=np.load(f'{P2}/{k:03d}.npy'); o=np.zeros(len(a),[('ra','f8'),('de','f8'),('g','f4'),('c','f4'),('pr','f4'),('pd','f4')]); o['ra']=a['ra']/2**32*360; o['de']=a['de']/2e7; o['g']=a['g']/1000; o['pr']=a['pr']; o['pd']=a['pd']; return o
if __name__=='__main__': fill(list(map(int,sys.argv[1:])) or list(range(96)))
