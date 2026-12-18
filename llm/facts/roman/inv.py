import sys,json,re,urllib.request,urllib.parse,concurrent.futures as cf
from s3ls import ls
progs=[p.split('/')[2] for p in ls('roman/public/')[0]]
def walk(prog):
    out={}
    for lvl in ('L2','L3','L4'):
        tok=None;n=0;b=0;names=[]
        while True:
            _,k,tok=ls(f'roman/public/{prog}/{lvl}/',None,1000,tok)
            for key,s in k:
                n+=1;b+=int(s)
                if lvl=='L2' and key.endswith('_cal.asdf'): names.append(key.split('/')[-1])
                if lvl=='L4' and key.endswith('.parquet'): names.append(key.split('/')[-1])
            if not tok: break
        out[lvl]=dict(n=n,bytes=b,names=names)
    return prog,out
res={}
with cf.ThreadPoolExecutor(12) as ex:
    for prog,o in ex.map(walk,progs):
        res[prog]=o; print(prog,{l:(o[l]['n'],round(o[l]['bytes']/1e12,3)) for l in o},flush=True)
json.dump(res,open('inventory.json','w'))
