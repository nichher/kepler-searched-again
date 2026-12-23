import numpy as np,os,time,sys
from gaia import tap
P=os.environ.get('HP_GAIA','/dev/shm/hp/gp'); os.makedirs(P,exist_ok=True); n=2**59//8
def part(lo,hi):
    b=tap(f"SELECT ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec FROM gaiadr3.gaia_source WHERE phot_g_mean_mag<13.2 AND source_id>={lo} AND source_id<{hi}")
    a=np.genfromtxt(b.decode().splitlines()[1:],delimiter=',',filling_values=np.nan).reshape(-1,6)
    if len(a)>=49990:
        m=(lo+hi)//2; return np.concatenate([part(lo,m),part(m,hi)])
    return a
from astropy_healpix import HEALPix
hp=HEALPix(nside=8,order='nested')
def slices(ra,de,rad):
    import astropy.units as u
    return sorted(set(int(i)//8 for i in hp.cone_search_lonlat(ra*u.deg,de*u.deg,(rad+4)*u.deg)))
def need(ra,de,rad):
    for k in slices(ra,de,rad): get(k)
def get(k):
    f=f'{P}/{k:03d}.npy'
    if os.path.exists(f): return
    import fcntl
    with open(P+'/lock','w') as lk:      # one catalogue request at a time
        fcntl.flock(lk,fcntl.LOCK_EX)
        if not os.path.exists(f): fill(k,f)
def fill(k,f):
    a=part(k*n,(k+1)*n)
    o=np.zeros(len(a),dtype=[('ra','f8'),('de','f8'),('g','f4'),('c','f4'),('pr','f4'),('pd','f4')])
    for i,c in enumerate(o.dtype.names): o[c]=a[:,i]
    np.save(f+'.tmp.npy',o); os.replace(f+'.tmp.npy',f); print(k,len(o),flush=True)

if __name__=='__main__':
    a=list(map(float,sys.argv[1:])) 
    for i in range(0,len(a),3): need(*a[i:i+3])
