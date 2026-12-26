"""Is the line test proven on known tall sheets at about 9 um? PHerc0841 (76 mm tall, 361 hand letters) decides; PHerc1451 (107 mm units, 11 letters) is reported.
run.py argus | ink96 | tall     Public output: counts and percentages only, no pictures."""
import sys,json,gc,numpy as np
from math import comb
from lib import *
from scipy.ndimage import gaussian_filter
from scipy.stats import rankdata
NAME={'PHerc0841':'PHerc0841_z8500-15000','PHerc1451':'PHerc1451_full_height'}
def ci(k,n):
    f=lambda p,a:sum(comb(n,i)*p**i*(1-p)**(n-i) for i in a); g=[i/500 for i in range(501)]; return min([p for p in g if f(p,range(k,n+1))>.025] or [0.]),max([p for p in g if f(p,range(0,k+1))>.025] or [1.])
def rate(R,k,q): a=sum(o['R'][k]['s']>q for o in R); return dict(k=a,n=len(R),share=a/max(len(R),1),ci=ci(a,len(R)) if R else None)
def st(d): return '%d of %d (%.0f %%; 95 %%: %.0f to %.0f)'%(d['k'],d['n'],100*d['share'],100*d['ci'][0],100*d['ci'][1]) if d['n'] else '0 of 0'
def load(sc):
    f=f'{W}/{sc}.npz'
    if os.path.exists(f): d=dict(np.load(f)); L=d.pop('L'); return d,L
    S,L=strip(sc,NAME[sc]); np.savez(f,L=L,**S); return S,L
def mapping(A,M,L):
    """do the hand letters fall where the ink is? compares letter boxes with a ring around them; wrong geometry gives 0.5"""
    a=[];b=[]
    for y,x,y0,x0,y1,x1 in L:
        y0,x0,y1,x1=[int(v) for v in(y0,x0,y1,x1)]; g=np.s_[max(0,y0-8):y1+9,max(0,x0-8):x1+9]; v=A[g];m=M[g].copy(); q=np.zeros(v.shape,bool); q[y0-max(0,y0-8):,x0-max(0,x0-8):][:y1-y0+1,:x1-x0+1]=1
        if (m&q).sum()>5 and (m&~q).sum()>5: a.append(v[m&q].mean()); b.append(v[m&~q].mean())
    a,b=np.array(a),np.array(b); return dict(letters=len(a),brighter_than_ring=float((a>b).mean()))
def nested(U,mm,h2):
    h=int(h2/mm); o=[]
    for r,y,x,H in U: t=H//h; o+=[(0,y+(H-t*h)//2+i*h,x,h) for i in range(t)]
    return o
def heights(sc,S,L,mm,ink,cm,Hs,top,lab):
    """units of the top height that hold hand letters, then the same areas cut into shorter units"""
    out={}; O=score(S,mm,ink,cm,HMM=top); letters_in(O,L); T=[o for o in O if o['ok'] and not o['u'][0] and o['let']>=lab]; save(f'{sc}_{"_".join(ink)[:30]}'.replace('/',''),O)
    for h in Hs:
        Q=O if h==top else score(S,mm,ink,cm,units=nested([o['u'] for o in T],mm,h)+[u for u in layout(S,mm,0,h) if u[0]==1]); letters_in(Q,L); d={}
        for k in ink:
            if not tag(Q,0,k): continue
            q,_=level(Q,k,.999); K=[o for o in tag(Q,0,k) if h!=top or o['let']>=lab]; d[k]=dict(level=q,lettered_area=rate(K,k,q),rot90=rate(tag(Q,1,k),k,q),with_letters=rate([o for o in K if o['let']>=3],k,q))
            if h==top:
                d[k]['all_lines']=rate(tag(Q,0,k),k,q); z=np.array([np.exp(2j*np.pi*phase_at(o['R'][k],l[0]*mm,l[1]*mm)) for o in K if o['R'][k]['s']>q for l in L if o['u'][1]<=l[0]<o['u'][1]+o['u'][3] and o['u'][2]<=l[1]<o['u'][2]+NW]); n=len(z); d[k]['letters_on_lines']=dict(n=n,R=float(abs(z.mean())) if n else None,p_chance=float(np.exp(-n*abs(z.mean())**2)) if n else None)
            say(sc,k,'%.0f mm:'%h,'known text found',st(d[k]['lettered_area']),'| along-line control',st(d[k]['rot90']),*(['| all units',st(d[k]['all_lines']),'| hand letters sit on the lines: R %s, chance p %s, n %d'%(*[('%.2g'%v if v is not None else '-') for v in(d[k]['letters_on_lines']['R'],d[k]['letters_on_lines']['p_chance'])],d[k]['letters_on_lines']['n'])] if h==top else []))
        out[str(h)]=d
    return out
def verdict(d,f107=2.0):
    a,c=d['lettered_area'],d['rot90']
    if a['n']<20: return 'TOO FEW UNITS'
    if c['share']>.02: return 'CONTROL FAILS'
    s=a['share']; return 'PROVEN at 9 um' if s>=.5 else 'USABLE' if s>=.2 else 'CLOSED' if s*f107<.2 else 'UNDECIDED at 107 mm'
def argus():
    sc='PHerc0841'; mm=32*VOL[sc][1]/1000; S,L=load(sc); ct,cm=prep(sc,S,mm); V,P=volume(sc,'argus'); A,M=sample(S,smooth(V,'S0'),P); m=mapping(A,M&cm,L); say(sc,'geometry check, letter boxes brighter than their surroundings (argus-v3):',json.dumps(m))
    if m['letters']<100 or m['brighter_than_ring']<.65: say('STOP: hand letters and sheet do not match'); write('argus',dict(mapping=m,verdict='GEOMETRY')); sys.exit(1)
    ink={'argus':(A,M),'argus/S1':sample(S,smooth(V,'S1'),P)}; rng=np.random.default_rng(4)
    for s in(1,2,3):                                                    # poorer ink on purpose: how much does quality matter?
        z=gaussian_filter(rng.normal(size=A.shape).astype(np.float32),1.); ink[f'argus+noise{s}']=(A+s*A[M&cm].std()*z/z.std(),M)
    r=dict(mapping=m,heights=heights(sc,S,L,mm,ink,cm,(75,50,35),75,3)); r['verdict']=verdict(r['heights']['75']['argus']); write('argus',r); say('VERDICT argus-v3 on 75 mm sheets:',r['verdict'])
def ink96():
    sc='PHerc0841'; mm=32*VOL[sc][1]/1000; S,L=load(sc); ct,cm=prep(sc,S,mm); ref=volume(sc,'argus')[0]; ink={}
    for run in('last','14000'):
        V,P=volume(sc,run)
        if not decoder_check(sc,run,V,P,ct,ref): continue
        A,M=sample(S,smooth(V,'S0'),P); say(sc,run,'geometry check:',json.dumps(mapping(A,M&cm,L))); ink[run]=(A,M); ink[run+'/S1']=sample(S,smooth(V,'S1'),P)
    if not ink: write('ink96',dict(verdict='DECODER')); say('STOP: decoder check'); sys.exit(1)
    r=dict(heights=heights(sc,S,L,mm,ink,cm,(75,50,35),75,3)); r['verdict']={k:verdict(r['heights']['75'][k]) for k in('last','14000') if k in ink}; write('ink96',r); say('VERDICT ink96 on 75 mm sheets:',json.dumps(r['verdict']))
def tall():
    sc='PHerc1451'; mm=32*VOL[sc][1]/1000; S,L=load(sc); ct,cm=prep(sc,S,mm); ink={}
    for run in('last','14000'):
        V,P=volume(sc,run)
        if decoder_check(sc,run,V,P,ct): ink[run]=sample(S,smooth(V,'S0'),P)
    if ink: write('tall',dict(heights=heights(sc,S,L,mm,ink,cm,(107.5,75,50,35),107.5,1),note='report only: about 5 units with a hand letter')); say('PHerc1451 is a report, not a decision: too few hand-lettered units')
if __name__=='__main__':
    for d in(OUT,PRIV,W): os.makedirs(d,exist_ok=True)
    globals()[sys.argv[1]]()
