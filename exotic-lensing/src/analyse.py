import json,glob,sys,collections; import numpy as np
from scipy.stats import poisson
O='./out/'; L=[json.loads(l) for f in sorted(glob.glob(O+'gh/*/res.jsonl')) for l in open(f)]; L=[r for r in L if 'sec' in r]
B={t:[r for r in L if r['id'][0]==t] for t in 'tk'}; dt={'k':.02043358,'t':1/48.}
NT=sum(1 for f in glob.glob(O+'gh/foldspace-t*/res.jsonl') for l in open(f))
P=collections.defaultdict(list)
for r in L:
    for a in r['times']: P[r['id'][0],a[2]].append((a[0],r['id']))
P={k:(np.array([x[0] for x in v]),[x[1] for x in v]) for k,v in P.items()}
def crowd(tel,o,sid):
    q=P.get((tel,o['seg']))
    if q is None: return False
    t,i=q; T=max(o['T'],.1); m=abs(t-o['tc'])<T/2; c=len({i[j] for j in np.where(m)[0]}-{sid}); lam=len(t)*T/max(np.ptp(t),T,1); return c>=max(4,poisson.isf(1e-3,lam)+1)
def cuts(tel,o,sid,scr=False):
    """name of the first cut failed, or None (before D)"""
    if o['chinu']>1.8: return 'chi2'
    if tel=='k' and not scr and not .5<=o['sap_ratio']<=1.5: return 'sap'
    if not scr and o['bkg_keep']<.5: return 'background'
    if not scr and crowd(tel,o,sid): return 'same time'
    return None
if __name__=='__main__':
    print({t:len(v) for t,v in B.items()},'light curves; star-years',{t:round(sum(r['days'] for r in v)/365.25,1) for t,v in B.items()},'mean cpu s',{t:round(np.mean([r['sec'] for r in v]),1) for t,v in B.items()})
    C={}
    for t in 'tk':
        for w in ('real','flip','scr'):
            R=[(r['id'],o) for r in B[t] if r.get(w) is not None for o in r[w]]; n=sum(r.get(w) is not None for r in B[t]); f=collections.Counter(cuts(t,o,i,w=='scr') for i,o in R); ok=[(o['D'],i,o) for i,o in R if cuts(t,o,i,w=='scr') is None]; C[t,w]=(n,ok)
            print(t,w,'curves',n,'triggers',len(R),'cut by',{k:v for k,v in f.items() if k},'left',len(ok),'curves with D>=',{d:len({i for D,i,o in ok if D>=d}) for d in (4,9,16,25,36,50,100)})
    ctl=sorted([(D,i) for t in 'tk' for w in ('flip','scr') for D,i,o in C[t,w][1]],reverse=True); print('top control D',[round(x[0],1) for x in ctl[:12]])
    best={}
    for D,i in ctl: best[i]=max(best.get(i,-9),D)
    v=sorted(best.values(),reverse=True); Dt=max(16.,(v[1] if len(v)>1 else 0)+1e-6); print('D_THR',Dt)
    json.dump(dict(Dt=Dt),open(O+'thr.json','w'))
    I=[(r['id'][0],r['id'],x,r['sig']) for r in L for x in r['inj']]
    def ok(t,i,x): return x['pk'] is not None and cuts(t,x['pk'],i) is None
    for t in 'tk':
        for k in 'ENPTF':
            J=[a for a in I if a[0]==t and a[2]['ik']==k]; tr=[a for a in J if a[2]['pk'] is not None]; q=[a for a in J if ok(*a[:3])]; ps=[a for a in q if a[2]['pk']['D']>=Dt]; det=[a for a in J if a[2]['Srec']>=10]
            print(t,k,'injected',len(J),'S>=10',len(det),'fitted',len(tr),'pass cuts',len(q),'pass all as E/N',len(ps),'max D',round(max([a[2]['pk']['D'] for a in q] or [0]),1),'| fail',dict(collections.Counter(cuts(t,a[2]['pk'],a[1]) for a in tr)))
    print('SURVIVORS real'); 
    for t in 'tk':
        for D,i,o in sorted(C[t,'real'][1],key=lambda z:-z[0])[:15]: print(round(D,1),'PASS' if D>=Dt else '',i,{a:(round(b,3) if isinstance(b,float) else b) for a,b in o.items() if a not in('riv','base')})
