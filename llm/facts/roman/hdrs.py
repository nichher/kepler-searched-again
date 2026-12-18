import sys,json,re,urllib.request,concurrent.futures as cf
prog,det,filt=sys.argv[1],sys.argv[2],sys.argv[3]
r=json.load(open('inventory.json'))
ns=[n for n in r[prog]['L2']['names'] if f'_wfi{det}_{filt}_' in n]
def get(n):
    req=urllib.request.Request(f'https://stpubdata.s3.amazonaws.com/roman/public/{prog}/L2/{n}',headers={'Range':'bytes=0-60000'})
    t=urllib.request.urlopen(req,timeout=60).read().decode('latin1')
    g=lambda k:(re.search(k+r':\s*([^\n]+)',t) or [None,None])[1]
    return dict(n=n,t=g('start_time'),ra=g('target_ra'),dec=g('target_dec'),exp=g('exposure_time'),ma=g('ma_table_name'))
with cf.ThreadPoolExecutor(24) as ex: out=list(ex.map(get,ns))
json.dump(out,open(f'hdr_{prog}_{det}_{filt}.json','w'))
print(prog,len(out))
