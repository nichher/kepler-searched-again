"""Block-scramble (within quarter, quarter kept in its slot) +/- inversion null maxima. python3 block_runner.py BASE.npz N SEED0 OUT STOP NPROC"""
import sys,os,json,time,ctypes,numpy as np
from multiprocessing import Pool
base,N,S0,out,stop,NP=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5]),int(sys.argv[6])
z=np.load(base); ns=int(z['nseg']); BL=int(z['bl'])
X=[z[f'x{j}'] for j in range(ns)]; W=[z[f'w{j}'] for j in range(ns)]; O=[int(z[f'o{j}'][0]) for j in range(ns)]
durs=[int(d) for d in z['durs']]; CAD=float(z['cad']); PMIN=float(z['pmin']); PMAX=float(z['pmax'])
lib=ctypes.CDLL(os.path.abspath('fold.so')); dp=ctypes.POINTER(ctypes.c_double); ip=ctypes.POINTER(ctypes.c_int)
def one(k):
    if time.time()>stop: return None
    rng=np.random.default_rng(S0+k); inv=(k%2==1); ii=[];xx=[];ww=[]
    for j in range(ns):
        x=X[j]; w=W[j]; n=len(x); sh=int(rng.integers(BL)); x=np.roll(x,sh); w=np.roll(w,sh)
        nb=n//BL; perm=rng.permutation(nb); x=x[:nb*BL].reshape(nb,BL)[perm].ravel(); w=w[:nb*BL].reshape(nb,BL)[perm].ravel()
        g=w>0; ii.append(np.nonzero(g)[0]+O[j]); xx.append(-x[g] if inv else x[g]); ww.append(w[g])
    i=np.concatenate(ii).astype(np.int32); x=np.concatenate(xx); w=np.concatenate(ww); o=np.argsort(i); i,x,w=i[o],x[o],w[o]
    Tc=i[-1]-i[0]+1; dl=min(durs)/(2.0*Tc); Ps=np.exp(np.arange(np.log(PMIN/CAD),np.log(PMAX/CAD),dl))
    r=(ctypes.c_double*4)()
    lib.foldmax(x.ctypes.data_as(dp),w.ctypes.data_as(dp),i.ctypes.data_as(ip),len(i),Ps.ctypes.data_as(dp),len(Ps),(ctypes.c_int*len(durs))(*durs),len(durs),ctypes.c_double(0.5),r)
    return dict(tag=f'blk{k}',inv=inv,mes=float(r[0]),P=float(r[1]*CAD),D=int(r[2]))
with Pool(NP) as p, open(out,'a') as fh:
    for res in p.imap_unordered(one,range(N)):
        if res is None: continue
        fh.write(json.dumps(res)+'\n'); fh.flush()
