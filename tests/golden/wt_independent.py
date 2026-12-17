import ctypes, numpy as np, wotan, time
lib=ctypes.CDLL('libwt_slide.so')
P=ctypes.POINTER(ctypes.c_double)
lib.wt_flatten.argtypes=[P,P,ctypes.c_void_p,ctypes.c_size_t,ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_int,P]
def c_flat(t,f,w,method,cval=-1,edge=0.0,bt=-1.0):
    tr=np.empty_like(f); r=lib.wt_flatten(t.ctypes.data_as(P),f.ctypes.data_as(P),None,t.size,w,edge,bt,cval,method,tr.ctypes.data_as(P)); assert r==0,r; return tr
rng=np.random.default_rng(42); bad=0
codes={'biweight':1,'andrewsinewave':2,'welsch':3,'median':5,'hampelfilt':9,'huber_psi':10}
for trial in range(30):
    n=rng.integers(200,40000); t=np.sort(rng.uniform(0,rng.uniform(20,1500),n))
    f=1+0.02*np.sin(t/rng.uniform(1,10))+rng.standard_t(3,n)*1e-3
    f[rng.random(n)<0.01]=np.nan
    w=rng.uniform(0.2,3); edge=float(rng.choice([0,0.5])); m=list(codes)[trial%6]
    ref=wotan.flatten(t,f,method=m,window_length=w,edge_cutoff=edge,return_trend=True)[1]
    got=c_flat(t,f,w,codes[m],edge=edge)
    same_nan=np.array_equal(np.isnan(ref),np.isnan(got)); ok=np.isfinite(ref)
    d=np.max(np.abs(got[ok]/ref[ok]-1)) if ok.any() else 0
    if not same_nan or d>1e-10: bad+=1; print("FAIL",trial,m,n,w,edge,same_nan,d)
print("independent trials failing:",bad,"of 30")
# negative control: wrong cval must differ
t=np.sort(rng.uniform(0,100,5000)); f=1+rng.standard_t(3,5000)*1e-3
d=np.max(np.abs(c_flat(t,f,0.5,1,cval=3)/wotan.flatten(t,f,window_length=0.5,return_trend=True)[1]-1)); print("neg control diff (should be >1e-6):",d)
# speed, 4-yr LC
t=np.arange(0,1461,29.4/1440); f=1+0.01*np.sin(t/7)+rng.normal(0,1e-4,t.size)
wotan.flatten(t,f,window_length=0.75)
t0=time.perf_counter(); [wotan.flatten(t,f,window_length=0.75) for _ in range(5)]; tw=(time.perf_counter()-t0)/5
t0=time.perf_counter(); [c_flat(t,f,0.75,1) for _ in range(5)]; tc=(time.perf_counter()-t0)/5
print(f"4-yr biweight: wotan {tw*1000:.0f} ms, C {tc*1000:.0f} ms, speedup {tw/tc:.2f}x (1 star, this 2-core box)")
