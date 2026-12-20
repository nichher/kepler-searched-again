"""Scramble-null maxima on a pre-scrambled control base (no star identity). python3 null_runner.py BASE.npz N SEED0 OUT.jsonl STOP_EPOCH NPROC"""
import sys,os,json,time,ctypes,numpy as np
from multiprocessing import Pool
base,N,S0,out,stop,NP=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5]),int(sys.argv[6])
z=np.load(base); ns=int(z['nseg']); I=[z[f'i{j}'] for j in range(ns)]; X=[z[f'x{j}'] for j in range(ns)]; W=[z[f'w{j}'] for j in range(ns)]
durs=[int(d) for d in z['durs']]; CAD=float(z['cad']); PMIN=float(z['pmin']); PMAX=float(z['pmax'])
lib=ctypes.CDLL(os.path.abspath('fold.so')); dp=ctypes.POINTER(ctypes.c_double); ip=ctypes.POINTER(ctypes.c_int)
def one(k):
    if time.time()>stop: return None
    rng=np.random.default_rng(S0+k); order=list(range(ns)); rng.shuffle(order)
    ii=[];xx=[];ww=[]; off=0
    for j in order:
        n=int(I[j].max())+1; sh=int(rng.integers(n)); c=(I[j]+sh)%n; o=np.argsort(c)
        ii.append(c[o]+off); xx.append(X[j][o]); ww.append(W[j][o]); off+=n+int(rng.integers(0,67))
    i=np.concatenate(ii).astype(np.int32); x=np.concatenate(xx); w=np.concatenate(ww)
    Tc=i[-1]-i[0]+1; dl=min(durs)/(2.0*Tc); Ps=np.exp(np.arange(np.log(PMIN/CAD),np.log(PMAX/CAD),dl))
    r=(ctypes.c_double*4)(); t=time.time()
    lib.foldmax(x.ctypes.data_as(dp),w.ctypes.data_as(dp),i.ctypes.data_as(ip),len(i),Ps.ctypes.data_as(dp),len(Ps),(ctypes.c_int*len(durs))(*durs),len(durs),ctypes.c_double(0.5),r)
    return dict(tag=f'scr{k}',mes=float(r[0]),P=float(r[1]*CAD),D=int(r[2]),nP=len(Ps),sec=round(time.time()-t,2))
with Pool(NP) as p, open(out,'a') as fh:
    for res in p.imap_unordered(one,range(N)):
        if res is None: continue
        fh.write(json.dumps(res)+'\n'); fh.flush()
print('done',sum(1 for _ in open(out)))
