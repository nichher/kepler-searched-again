"""Cone-match positions against known-variable catalogues on VizieR (CfA mirror): Gaia DR3 variability
classification (I/358/vclassre), Gaia DR3 eclipsing binaries (I/358/veb), VSX (B/vsx/vsx), OGLE-IV bulge
eclipsing binaries (J/AcA/66/405). usage: xmatch_var.py IN.json OUT.json  (IN: list of dicts with ra, dec)"""
import sys,json,urllib.request,urllib.parse,concurrent.futures as cf,time
CATS={'gaia_vclass':('I/358/vclassre',1.5,'Class'),'gaia_veb':('I/358/veb',1.5,'Source'),'vsx':('B/vsx/vsx',3.0,'Type'),'ogle_ecl':('J/AcA/66/405',2.0,'Type')}
def q(src,ra,de,r):
    p=urllib.parse.urlencode({'-source':src,'-c':f'{ra:.6f} {de:+.6f}','-c.rs':str(r),'-out.add':'_r','-sort':'_r','-out.max':'3'})
    for a in range(4):
        try:
            t=urllib.request.urlopen('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+p,timeout=60).read().decode(); break
        except Exception: time.sleep(2+3*a); t=''
    rows=[l.split('\t') for l in t.split('\n') if l and not l.startswith('#')]
    if len(rows)<4: return None
    h=[x.strip() for x in rows[0]]; d=dict(zip(h,[x.strip() for x in rows[3]])); return d
def one(x):
    o={}
    for k,(src,r,_) in CATS.items():
        if k=='ogle_ecl' and x['dec']>-10: continue
        d=q(src,x['ra'],x['dec'],r)
        if d: o[k]={kk:d[kk] for kk in d if kk in ('_r','Class','Type','Period','Per','Name','Star','Source','OName')}
    return o
X=json.load(open(sys.argv[1]))
with cf.ThreadPoolExecutor(8) as ex: M=list(ex.map(one,X))
for x,m in zip(X,M): x['xmatch']=m
json.dump(X,open(sys.argv[2],'w'),indent=1)
print(len(X),'matched any:',sum(1 for m in M if m),{k:sum(1 for m in M if k in m) for k in CATS})
