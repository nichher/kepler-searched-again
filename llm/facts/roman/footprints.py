"""Detector footprints (s_region) of public Roman L2 exposures, read from the first ~80 kB of each file."""
import sys,json,re,urllib.request,concurrent.futures as cf
prog=sys.argv[1]; filt=sys.argv[2] if len(sys.argv)>2 else None
r=json.load(open('inventory.json'))
ns=[n for n in r[prog]['L2']['names'] if (filt is None or f'_{filt}_' in n)]
def get(n):
    for a in range(3):
        try:
            req=urllib.request.Request(f'https://stpubdata.s3.amazonaws.com/roman/public/{prog}/L2/{n}',headers={'Range':'bytes=60000-80000'})
            t=urllib.request.urlopen(req,timeout=60).read().decode('latin1');break
        except Exception: t=''
    m=re.search(r's_region: POLYGON ICRS\s+([\d\.\-\s]+)',t); st=re.search(r'start_time:\s*!time/time-1.4.0 (\S+)',t)
    if not m:
        req=urllib.request.Request(f'https://stpubdata.s3.amazonaws.com/roman/public/{prog}/L2/{n}',headers={'Range':'bytes=0-120000'})
        t=urllib.request.urlopen(req,timeout=60).read().decode('latin1')
        m=re.search(r's_region: POLYGON ICRS\s+([\d\.\-\s]+)',t); st=re.search(r'start_time:\s*!time/time-1.4.0 (\S+)',t)
    v=[float(x) for x in m.group(1).split()] if m else []
    return dict(n=n,poly=v[:8],t=st.group(1) if st else None)
with cf.ThreadPoolExecutor(32) as ex: out=list(ex.map(get,ns))
json.dump(out,open(f'fp_{prog}.json','w')); print(prog,len(out),sum(1 for x in out if len(x['poly'])==8))
