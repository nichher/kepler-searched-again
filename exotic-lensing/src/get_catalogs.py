import urllib.request,urllib.parse,json,random,re,time,concurrent.futures as cf,csv,sys
B='https://stpubdata.s3.amazonaws.com/mast/hlsp/qlp/target_lists/'
def rng(s,a,b):
    r=urllib.request.Request(B+f's{s:04d}.csv',headers={'Range':f'bytes={a}-{b}'})
    return urllib.request.urlopen(r,timeout=60).read()
def size(s):
    r=urllib.request.urlopen(urllib.request.Request(B+f's{s:04d}.csv',method='HEAD'),timeout=60); return int(r.headers['Content-Length'])
rnd=random.Random(20261222); out=[];tot={}
def one(s):
    n=size(s); L=[]; bl=0; nl=0
    r=random.Random(s)
    for k in range(12):
        a=r.randrange(1000,n-3000); d=rng(s,a,a+2500).decode(); ls=d.split('\n')[1:-1]; bl+=sum(len(x)+1 for x in ls); nl+=len(ls)
        L+= [x.split(',')[:3] for x in r.sample(ls,min(5,len(ls)))]
    return s,n/(bl/nl),L
with cf.ThreadPoolExecutor(8) as ex:
    for s,nst,L in ex.map(one,range(1,99)): tot[s]=nst; out+=[(int(x[0]),float(x[1]),float(x[2]),s) for x in L]
json.dump(tot,open('data/qlp_nstars.json','w')); print('QLP star-sectors',sum(tot.values()),'sampled',len(out))
def q(req):
    d=urllib.parse.urlencode({'request':json.dumps(req)}).encode()
    for t in range(5):
        try:
            j=json.loads(urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',d,{'User-Agent':'python-client'}),timeout=200).read())
            if j.get('status')=='COMPLETE': return j
        except Exception as e: err=e
        time.sleep(5)
    raise RuntimeError(str(err))
ids=sorted({o[0] for o in out}); T={}
def g(c):
    return q({'service':'Mast.Catalogs.Filtered.Tic.Rows','format':'json','pagesize':2000,'page':1,'params':{'columns':'ID,ra,dec,Tmag,Teff,rad,logg,d,lumclass,contratio','filters':[{'paramName':'ID','values':[str(i) for i in c]}]}})['data']
ch=[ids[i:i+400] for i in range(0,len(ids),400)]
with cf.ThreadPoolExecutor(4) as ex:
    for r in ex.map(g,ch):
        for x in r: T[int(x['ID'])]=x
w=csv.writer(open('data/tess_sample.csv','w')); w.writerow('tic,ra,dec,sector,Tmag,rad,d,teff'.split(','))
n=0
for t,ra,de,s in out:
    x=T.get(t)
    if x: w.writerow([t,ra,de,s,x['Tmag'],x['rad'],x['d'],x['Teff']]); n+=1
print('TIC matched',n)
