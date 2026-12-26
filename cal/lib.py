"""Readers, mask, units and scores (from the vultr-find bundle; prize scrolls and HerculeX sheets removed)."""
import os,sys,json,time,struct,subprocess,urllib.request,urllib.error,urllib.parse,zipfile,shutil,numpy as np
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool
from scipy.ndimage import maximum_filter,uniform_filter
from fold import *
OUT,PRIV,W=[os.environ.get(k,d) for k,d in(('F_OUT','/root/results'),('F_PRIV','/root/priv'),('F_WORK','/srv/fw'))]
INK='https://dl.ash2txt.org/community-uploads/forrest/ink3d/'; YUP='https://huggingface.co/datasets/yupengtang/vesuvius-3d-ink/resolve/main/'
GT='https://huggingface.co/datasets/GreenTomato5/herculaneum-strips/resolve/main/'; YN='https://huggingface.co/datasets/YoussefMoNader/ink-8um-pherc1447-surfaces/resolve/main/'; S3='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
VOL={'PHerc0841':('20250821151531',9.366,'9.366um-1.2m-113keV'),'PHerc1451':('20250521151225',8.64,'8.640um-1.2m-116keV')}
NN=300; CPU=max(1,(os.cpu_count() or 2)-1); HMM=107.5
def say(*a):
    t=time.strftime('%H:%M:%SZ',time.gmtime())+' '+' '.join(map(str,a)); print(t,flush=True); open(OUT+'/STATUS.txt','a').write(t+'\n')
def get(u,rng=None,ok404=False,tries=9):
    for t in range(tries):
        try: r=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes=%d-%d'%rng} if rng else {}),timeout=120); b=r.read(); assert not rng or len(b)==rng[1]-rng[0]+1; return b
        except urllib.error.HTTPError as e:
            if e.code==404 and ok404: return None
            if t==tries-1 or e.code in(401,410): raise
            time.sleep(int(e.headers.get('retry-after') or 0)+2**min(t,6) if e.code==429 else 1.6**t)
        except Exception:
            if t==tries-1: raise
            time.sleep(1.6**t)
def getfile(u,p):
    if os.path.exists(p): return p
    for t in range(6):
        try:
            with urllib.request.urlopen(u,timeout=120) as r,open(p+'.part','wb') as f: shutil.copyfileobj(r,f,1<<22); n=int(r.headers.get('content-length') or 0)
            assert not n or os.path.getsize(p+'.part')==n; os.rename(p+'.part',p); return p
        except Exception as e:
            if t==5: raise
            time.sleep(5*2**t)
# ---------- ink and CT volumes (level of 8 voxels, about 70 um)
def volume(sc,run):
    """raw uint8 array + map of existing chunks. The decoder runs as user vcdec without network"""
    o=f'{W}/dec/{sc}_{run}'; os.makedirs(W+'/dec',exist_ok=True)
    if not os.path.exists(o+'.json'):
        d=f'{W}/sh/{sc}_{run}'; os.makedirs(d,exist_ok=True)
        if run=='argus': u=YUP+f'{sc}.zarr/3'
        else:
            u=INK+f'ink96-im1-{run}/{sc}-{VOL[sc][0]}.zarr'; p=json.loads(get(u+'/zarr.json'))['attributes']['ome']['multiscales'][0]['datasets'][-1]['path']; assert abs(float(p)/VOL[sc][1]-8)<.01,'level'; u+='/'+p
        m=json.loads(get(u+'/zarr.json')); json.dump(m,open(d+'/zarr.json','w')); n=[-(-a//b) for a,b in zip(m['shape'],m['chunk_grid']['configuration']['chunk_shape'])]
        def one(i): b=get(u+'/c/%d/%d/%d'%i,ok404=True) or b''; open(d+'/%d_%d_%d'%i,'wb').write(b); return len(b)
        with ThreadPoolExecutor(8) as ex: k=sum(ex.map(one,list(np.ndindex(*n))))
        subprocess.run(['bash',os.path.dirname(os.path.abspath(__file__))+'/decode.sh',d,o],check=True); shutil.rmtree(d); say(sc,run,'ink volume: %.0f MB fetched and decoded'%(k/1e6))
    j=json.load(open(o+'.json')); return np.memmap(o+'.u8',np.uint8,'r',shape=tuple(j['shape'])),np.load(o+'.chunks.npy').astype(bool)
def ctvol(sc):
    u=S3+f'{sc}/volumes/{VOL[sc][0]}-{VOL[sc][2]}-masked.zarr/3/'; m=json.loads(get(u+'.zarray')); assert m['compressor'] is None and m['chunks']==[128]*3; Z=m['shape']; o=np.zeros([-(-a//128)*128 for a in Z],np.uint8)
    def one(i):
        b=get(u+'%d/%d/%d'%i,ok404=True)
        if b: q=tuple(slice(k*128,k*128+128) for k in i); o[q]=np.frombuffer(b,np.uint8).reshape(128,128,128)
    with ThreadPoolExecutor(24) as ex: list(ex.map(one,list(np.ndindex(*[a//128 for a in o.shape]))))
    return o[:Z[0],:Z[1],:Z[2]]
def smooth(V,var):
    """mean of 4 slices (a cell is 4 voxels tall); variant S1: first the maximum of 3x3 voxels in plane"""
    A=np.empty(V.shape,np.uint8)
    def one(z0):
        a,b=max(0,z0-3),min(V.shape[0],z0+67); X=np.asarray(V[a:b]); X=maximum_filter(X,size=(1,3,3)) if var=='S1' else X; Y=uniform_filter(X.astype(np.float32),size=(4,1,1),mode='nearest'); A[z0:min(z0+64,V.shape[0])]=Y[z0-a:z0-a+min(64,V.shape[0]-z0)]+.5
    with ThreadPoolExecutor(CPU) as ex: list(ex.map(one,range(0,V.shape[0],64)))
    return A
# ---------- sheets -> cells of 32 voxels (rows x cells), xyz in full-resolution voxels
def cells_from(rows,n,w4):
    """rows(k)->(x,y,z) of 4*w4 nodes"""
    X=np.zeros((n,w4,3),np.float32); C=np.zeros((n,w4),np.uint8); Z=np.zeros((n,w4*4,3),np.float32)
    def one(k):
        p=np.stack([a[:w4*4] for a in rows(k)],1); g=(p>0).all(1)&np.isfinite(p).all(1); p=np.where(g[:,None],p,0); Z[k]=p; g=g.reshape(w4,4); c=g.sum(1); C[k]=c; X[k]=p.reshape(w4,4,3).sum(1)/np.maximum(c,1)[:,None]
    with ThreadPoolExecutor(12) as ex: list(ex.map(one,range(n)))
    return dict(P=Z,X=X,C=C)
def strip(sc,name):
    import tifffile; z=getfile(GT+f'{sc}/{name}_tifxyz_labels.zip',f'{W}/{name}.zip'); d=f'{W}/{name}'; F=zipfile.ZipFile(z); os.makedirs(d,exist_ok=True); A=[]
    for c in 'xyz':
        with F.open(f'{name}/{c}.tif') as i,open(d+f'/{c}.tif','wb') as o: shutil.copyfileobj(i,o,1<<22)
        A.append(tifffile.imread(d+f'/{c}.tif')[4::8,::2].astype(np.float32)); os.remove(d+f'/{c}.tif')
    B=json.loads(F.read(f'{name}/boxes.json'))['boxes']; F.close(); os.remove(z)
    L=np.array([[(b['strip_box'][1]+b['strip_box'][3])/64,(b['strip_box'][0]+b['strip_box'][2])/64]+[b['strip_box'][k]/32 for k in(1,0,3,2)] for b in B if b['cls'] in('char','charp')])   # cell row, cell column, box in cells
    return cells_from(lambda k:[a[k] for a in A],A[0].shape[0],A[0].shape[1]//4),L
def sample(S,V,Pm=None):
    """mean of the 4 nodes of each cell; nodes in chunks that do not exist count as missing"""
    n,w4=S['C'].shape; A=np.zeros((n,w4),np.float32); M=np.zeros((n,w4),bool)
    def one(k):
        q=(S['P'][k]/8).astype(np.int64); g=(S['P'][k,:,2]>0)&(q[:,2]<V.shape[0])&(q[:,1]<V.shape[1])&(q[:,0]<V.shape[2]); q=np.where(g[:,None],q,0)
        if Pm is not None: g&=Pm[q[:,2]>>7,q[:,1]>>7,q[:,0]>>7]
        v=np.where(g,V[q[:,2],q[:,1],q[:,0]],0).astype(np.float32).reshape(w4,4); c=g.reshape(w4,4).sum(1); A[k]=v.sum(1)/np.maximum(c,1); M[k]=c>=2
    with ThreadPoolExecutor(CPU) as ex: list(ex.map(one,range(n)))
    return A,M
# ---------- units
def segments(S):
    """columns where the whole sheet breaks (between windings laid side by side)"""
    m=S['C']>=2; d=np.sqrt(((S['X'][:,1:]-S['X'][:,:-1])**2).sum(-1)); ok=(m[:,1:]&m[:,:-1]&(d<48)).sum(0); b=np.where(ok<.1*np.maximum(m[:,1:].sum(0),1))[0]+1; e=np.concatenate([[0],b,[m.shape[1]]]); return [(int(a),int(c)) for a,c in zip(e,e[1:]) if c-a>=NW]
def layout(S,mm,r0=0,HMM=107.5):
    """r0: first cell row to use (HerculeX rows run from high z to low z)"""
    n,w=S['C'].shape; n-=r0; h=min(int(HMM/mm),n); U=[]
    for a,b in segments(S):
        o=a+(b-a)%NW//2; t=n//h; U+=[(0,r0+(n-t*h)//2+i*h,o+j*NW,h) for i in range(t) for j in range((b-a)//NW)]
        hr=min(int(HMM/mm),b-a)
        if hr>=.95*min(int(HMM/mm),h): o=a+(b-a)%hr//2; U+=[(1,r0+n%NW//2+i*NW,o+j*hr,hr) for i in range(n//NW) for j in range((b-a)//hr)]
    return U
G={}
def _score(u):
    r,y,x,h=u; q=np.s_[y:y+NW,x:x+h] if r else np.s_[y:y+h,x:x+NW]; T=(lambda a:a.swapaxes(0,1)) if r else (lambda a:a)
    X=T(G['X'][q]); M=T(G['M'][q]); f0=float(M.mean())
    if f0<.5: return dict(u=u,fill=f0,ok=0)
    M=one_sheet(X,M); f=float(M.mean())
    if f<.5: return dict(u=u,fill=f0,one=f,ok=0)
    if h not in G['wf']: G['wf'][h]=WF(h,G['mm'])
    F=G['wf'][h]; o=dict(u=u,fill=f0,one=f,ok=1,R={}); rng=np.random.default_rng([2026,r,y,x])
    for k,(A,B) in G['ink'].items():
        A,B=T(A[q]),T(B[q])&M
        if B.mean()<.45: continue
        p=F.prof(A,B); s,per,sl,ph=F.score(p); n=np.log(F.null(p,NN,rng)); m=np.median(n); o['R'][k]=dict(s=float(np.log(s)-m),raw=s,per=per,slope=sl,phase=ph,cy=((x if r else y)+(h-1)/2)*G['mm'],cx=((y if r else x)+(NW-1)/2)*G['mm'],p=float((1+(n>=np.log(s)).sum())/(NN+1)),mean=float(A[B].mean())); o.setdefault('N',{})[k]=(n-m).astype(np.float16)
    return o
def score(S,mm,ink,ctM,r0=0,HMM=107.5,units=None):
    G.clear(); G.update(X=S['X'],M=(S['C']>=2)&ctM,mm=mm,ink=ink,wf={}); U=units or layout(S,mm,r0,HMM)
    with Pool(CPU) as p: return p.map(_score,U,chunksize=8)
def level(O,k,q): N=np.concatenate([o['N'][k] for o in O if o['ok'] and k in o['R']]).astype(np.float32); return float(np.quantile(N,q)),len(N)
def tag(O,rot,k): return [o for o in O if o['ok'] and o['u'][0]==rot and k in o['R']]
def pc(a,b): return '%d of %d (%.1f %%)'%(a,b,100*a/max(b,1))
def prep(sc,S,mm):
    """mask: mesh AND CT > 0; picture-free check of both and of the decoder"""
    ct=ctvol(sc); c,m=sample(S,ct); f=m&(c>0); mesh=S['C']>=2; say(sc,'mask: cells with mesh %.1f %%, of these on CT papyrus %.1f %%'%(100*mesh.mean(),100*f[mesh].mean())); return ct,f
def decoder_check(sc,run,V,Pm,ct,ref=None):
    rng=np.random.default_rng(7); I=[i for i in np.argwhere(Pm) if ct[tuple(slice(k*128,k*128+128) for k in i)].mean()>20]; I=[I[j] for j in rng.permutation(len(I))[:16]]; a=[];b=[];c=[];e=[]
    for i in I: q=tuple(slice(k*128,min(k*128+128,n)) for k,n in zip(i,V.shape)); a.append(np.asarray(V[q])[::2,::2,::2].ravel()); b.append(ct[q][::2,::2,::2].ravel()); t=np.asarray(ref[q])[::2,::2,::2] if ref is not None else np.zeros((1,1,1)); c.append(t.ravel()); e.append(np.roll(t,10,0).ravel())
    a,b=np.concatenate(a).astype(np.float32),np.concatenate(b); air=float(a[b==0].mean()) if (b==0).sum()>1000 else None; pap=float(a[b>0].mean()); r=dict(chunks=len(I),mean_on_papyrus=pap,mean_in_air=air,share_over_half=float((a>127).mean()),distinct=int(len(np.unique(a))),corr_CT=float(np.corrcoef(a,b)[0,1]))
    good=len(I)>=8 and r['distinct']>=50 and .001<pap/255<.8 and (air is None or air<.5*pap)
    if ref is not None:
        d=np.concatenate(c).astype(np.float32); g=(d>0)&(b>0); cc=lambda x,y:float(np.corrcoef(x,y)[0,1]); r['corr_argus']=cc(a[g],d[g]); s=np.concatenate(e).astype(np.float32); r['corr_argus_shifted']=cc(a[g],s[g]); good&=r['corr_argus']>.05 and r['corr_argus']>2*abs(r['corr_argus_shifted'])
    say(sc,run,'decoder check','PASS' if good else 'FAIL',json.dumps({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()})); return good
def save(n,O): 
    os.makedirs(PRIV,exist_ok=True); json.dump([{k:v for k,v in o.items() if k!='N'} for o in O],open(f'{PRIV}/{n}.json','w'))
def write(n,d): json.dump(d,open(f'{OUT}/{n}.json','w'),indent=1)
def letters_in(O,L):
    for o in O:
        r,y,x,h=o['u']; o['let']=0 if r else int(((L[:,0]>=y)&(L[:,0]<y+h)&(L[:,1]>=x)&(L[:,1]<x+NW)).sum())
