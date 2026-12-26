"""Runs as user vcdec, no network, no privileges: shards of ONE zarr v3 level -> one raw uint8 file, plus a map of the chunks that exist.
decode.py IN_DIR OUT_PREFIX [vdec.so]   IN_DIR: zarr.json, files Z_Y_X (0 bytes = shard does not exist)"""
import sys,os,json,ctypes,numpy as np
from concurrent.futures import ThreadPoolExecutor
def meta(d):
    m=json.load(open(d+'/zarr.json')); c=m['codecs'][0]; assert c['name']=='sharding_indexed' and m['data_type']=='uint8'; k=c['configuration']; assert k['chunk_shape']==[128]*3 and k.get('index_location','end')=='end'
    return m['shape'],m['chunk_grid']['configuration']['chunk_shape'],k['codecs'][-1]['name'],4*any(x['name']=='crc32c' for x in k['index_codecs'])
def main(d,o,so=None):
    sh,S,codec,crc=meta(d); n=[a//128 for a in S]; Z=[-(-a//128) for a in sh]; V=np.memmap(o+'.u8',np.uint8,'w+',shape=tuple(sh)); P=np.zeros(Z,np.uint8)
    if codec=='volcomp':
        L=ctypes.CDLL(so); L.vdec.argtypes=[ctypes.c_char_p,ctypes.c_size_t,ctypes.c_void_p]; L.vdec.restype=ctypes.c_int
        def dec(b):
            a=np.full(128**3+4096,0xA5,np.uint8); r=L.vdec(b,len(b),a.ctypes.data)
            if r or (a[128**3:]!=0xA5).any(): raise RuntimeError('decoder returned %d or wrote past its buffer'%r)
            return a[:128**3].reshape(128,128,128)
    elif codec=='zstd':
        import zstandard; dec=lambda b:np.frombuffer(zstandard.ZstdDecompressor().decompress(b,max_output_size=128**3),np.uint8).reshape(128,128,128)
    elif codec=='bytes': dec=lambda b:np.frombuffer(b,np.uint8).reshape(128,128,128)     # self-test only
    else: raise SystemExit('unknown codec')
    def one(f):
        b=open(f'{d}/{f}','rb').read()
        if not b: return 0
        s=list(map(int,f.split('_'))); N=int(np.prod(n)); e=len(b)-crc; ix=np.frombuffer(b[e-16*N:e],'<u8').reshape(*n,2); k=0
        for q in np.ndindex(*n):
            of,ln=map(int,ix[q]); g=[s[i]*n[i]+q[i] for i in range(3)]
            if of==2**64-1 or any(g[i]>=Z[i] for i in range(3)): continue
            if of+ln>e: raise RuntimeError('bad shard index')
            a=dec(b[of:of+ln]); z,y,x=[t*128 for t in g]; w=[min(128,sh[i]-g[i]*128) for i in range(3)]; V[z:z+w[0],y:y+w[1],x:x+w[2]]=a[:w[0],:w[1],:w[2]]; P[tuple(g)]=1; k+=1
        return k
    with ThreadPoolExecutor(8) as ex: k=sum(ex.map(one,[f for f in os.listdir(d) if f[0].isdigit()]))
    V.flush(); np.save(o+'.chunks.npy',P); json.dump(dict(shape=sh,chunks=k,codec=codec),open(o+'.json','w')); print('chunks',k,'of',P.size)
if __name__=='__main__': main(*sys.argv[1:])
