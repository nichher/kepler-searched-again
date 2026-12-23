"""ext.py PLATE [PLATE..]: detect sources on a full scan, streaming in strips; saves src/PLATE.npz and deletes nothing.
Optionally plants flashes: ext.py --plant SEED PLATE"""
import sys,os,json,gzip,base64,time,warnings,numpy as np,sep
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings('ignore'); sep.set_extract_pixstack(3000000); sep.set_sub_object_limit(8192)
H=os.environ.get('HP_HOME','./'); D=os.environ.get('HP_TMP','/dev/shm/hp/')      # folders: results, scans in transit
def wcs(pid):
    d=json.load(open(D+pid+'.json'))['metadata']; a=d['astrometry']
    h=fits.Header.fromstring(gzip.decompress(base64.b64decode(a['b01HeaderGz'])).decode(),sep='\n')
    t='A' if 'CTYPE1A' in h else ''
    o=fits.Header(); 
    for k in ('CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD1_2','CD2_1','CD2_2'): o[k]=h[k+t]
    o['CTYPE1']='RA---TPV'; o['CTYPE2']='DEC--TPV'; o['CUNIT1']=o['CUNIT2']='deg'
    for k in h:
        if k.startswith('PV') and (k.endswith(t) if t else k[-1].isdigit()): o[k[:-1] if t else k]=h[k]
    return WCS(o),(a.get('rotationDelta') or 0),d
B=2   # 2x2 binning (22 micron pixels)
K=np.exp(-((np.arange(-3,4)[:,None]**2+np.arange(-3,4)**2)/2/1.4**2)).astype(np.float32)
COL=['x','y','flux','peak','a','b','npix','flag','snr','r50','sky']
def strips(h,fun,step=1200,ov=100):
    ny,nx=h.shape; out=[]
    for y0 in range(0,ny,step):
        lo=max(0,y0-ov);hi=min(ny,y0+step+ov); a=h.section[lo:hi]; n2=a.shape[0]//B; a=(a[:n2*B,:nx//B*B].reshape(n2,B,nx//B,B).astype(np.float32).mean((1,3),dtype=np.float32))
        a=fun(a,lo) if fun else a
        bad=a<=0; m=None
        b=sep.Background(a,mask=bad,bw=64,bh=64,fw=3,fh=3); sky=float(b.globalback); bg=b.back(dtype=np.float32); r=b.rms(dtype=np.float32); a-=bg; del bg
        r=np.maximum(r,.3*b.globalrms); a[bad]=0
        o=sep.extract(a,float(os.environ.get("THR","2.5")),err=r,mask=bad,minarea=5,filter_kernel=K,deblend_nthresh=16,deblend_cont=.01)
        Y=o['y']*B+.5+lo; k=(Y>=y0)&(Y<y0+step); Y=Y[k]; o=o[k]
        r50,_=sep.flux_radius(a,o['x'],o['y'],np.minimum(6*np.maximum(o['a'],1.),30),.5,normflux=np.maximum(o['flux'],1),subpix=3)
        out.append(np.stack([o['x']*B+.5,Y,o['flux'],o['peak'],o['a'],o['b'],o['npix'],o['flag'],o['cpeak'],r50,np.full(len(o),sky)],1).astype(np.float32)); del a,r,bad
    return np.concatenate(out)
def run(pid,fun=None,tag=''):
    t=time.time(); h=fits.open(D+pid+'.fits.fz')[1]; w,rot,md=wcs(pid); ny,nx=h.shape
    s=strips(h,fun); x,y=s[:,0].astype(float),s[:,1].astype(float)
    # solution refers to the rotated image: np.rot90(data,k)
    if rot==90: X,Y=ny-1-y,x                      # k=-1
    elif rot in(180,-180): X,Y=nx-1-x,ny-1-y
    elif rot==-90: X,Y=y,nx-1-x                   # k=1
    else: X,Y=x,y
    ra,de=w.all_pix2world(X,Y,0) if len(X) else (X,Y)
    os.makedirs(H+'src',exist_ok=True); np.savez_compressed(H+f'src/{pid}{tag}.npz',s=s,ra=ra,de=de,shape=[ny,nx],rot=rot)
    print(pid,'sources',len(s),'snr>10',(s[:,8]>10).sum(),'shape',ny,nx,'rot',rot,round(time.time()-t),'s',flush=True); return s,ra,de
if __name__=='__main__':
    for p in sys.argv[1:]: run(p)
