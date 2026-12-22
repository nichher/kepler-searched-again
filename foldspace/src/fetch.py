"""fetch.py kep|tess START N : stream public files, keep compact npz (raw SAP + pipeline flux, quality, centroids, background)."""
import sys,os,io,csv,random,urllib.request,concurrent.futures as cf,numpy as np,re,warnings
warnings.filterwarnings('ignore'); from astropy.io import fits
B='https://stpubdata.s3.amazonaws.com/'; D='/home/claude/foldspace/data/lc/'; os.makedirs(D,exist_ok=True)
def get(u):
    for k in range(4):
        try: return urllib.request.urlopen(u,timeout=60).read()
        except Exception as e:
            if '404' in str(e): return None
    return None
def kep(k):
    o=D+f'k{k}.npz'
    if os.path.exists(o): return 1
    s=f'{k:09d}'; x=get(B+f'?list-type=2&prefix=kepler/public/lightcurves/{s[:4]}/{s}/&max-keys=100')
    if not x: return 0
    C={c:[] for c in 'tfpqxybn'}
    for key in sorted(re.findall(r'<Key>([^<]*_llc\.fits)</Key>',x.decode())):
        b=get(B+key)
        if b is None: return 0
        with fits.open(io.BytesIO(b)) as h:
            d=h[1].data; g=np.isfinite(d['TIME']); 
            for c,n in zip('tfpqxyb',('TIME','SAP_FLUX','PDCSAP_FLUX','SAP_QUALITY','MOM_CENTR1','MOM_CENTR2','SAP_BKG')): C[c].append(np.asarray(d[n][g],float))
            C['n'].append(np.full(g.sum(),h[0].header['QUARTER']))
    if not C['t']: return 0
    save(o,C); return 1
def tess(a):
    k,sec=a; o=D+f't{k}_{sec}.npz'
    if os.path.exists(o): return 1
    T=f'{k:016d}'; b=get(B+f'mast/hlsp/qlp/s{sec:04d}/{T[:4]}/{T[4:8]}/{T[8:12]}/{T[12:]}/hlsp_qlp_tess_ffi_s{sec:04d}-{T}_tess_v01_llc.fits')
    if b is None: return 0
    with fits.open(io.BytesIO(b)) as h:
        d=h[1].data; g=np.isfinite(d['TIME']); n=d.names; C={}
        for c,m in zip('tfpqxyb',('TIME','SAP_FLUX','DET_FLUX' if 'DET_FLUX' in n else 'KSPSAP_FLUX','QUALITY','SAP_X','SAP_Y','SAP_BKG')): C[c]=[np.asarray(d[m][g],float)] if m in n else [np.zeros(g.sum())]
        C['n']=[np.full(g.sum(),sec)]
    save(o,C); return 1
def save(o,C):
    C={c:np.concatenate(v) for c,v in C.items()}
    np.savez_compressed(o,t=C['t'],f=C['f'].astype('f4'),p=C['p'].astype('f4'),q=C['q'].astype('i4'),x=C['x'].astype('f4'),y=C['y'].astype('f4'),b=C['b'].astype('f4'),n=C['n'].astype('i2'))
def lists():
    r=random.Random(20261223); K=[int(l.split('\t')[0]) for l in open('/home/claude/foldspace/data/b.txt') if len(l.split('\t'))>=5 and l.split('\t')[0].strip().isdigit()]; r.shuffle(K)
    T=[(int(x['tic']),int(x['sector'])) for x in csv.DictReader(open('/home/claude/foldspace/data/tess_sample.csv'))]; T=sorted(set(T)); r.shuffle(T); return K,T
if __name__=='__main__':
    K,T=lists(); a,n=int(sys.argv[2]),int(sys.argv[3]); L,F=(K,kep) if sys.argv[1]=='kep' else (T,tess)
    with cf.ThreadPoolExecutor(10) as ex: r=list(ex.map(F,L[a:a+n]))
    print(sys.argv[1],a,n,'ok',sum(r),flush=True)
