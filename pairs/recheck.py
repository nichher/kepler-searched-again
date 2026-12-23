"""recheck.py LIST.csv : repeats the asteroid check for sources whose check failed (same rule), updates res/*.json"""
import json,os,sys,pandas as pd
from vet import skybot
import numpy as np
from pair import H,uv,AS
N=pd.read_csv(H+'ngc_s.csv'); NU=uv(N.ra.values,N.de.values)
L=pd.read_csv(sys.argv[1],dtype={'obs':str}).set_index('name')
for n,r in [(a,b) for ps in((0,) if '--galaxies' in sys.argv else (0,1)) for a,b in [(x,(y,ps)) for x,y in L.iterrows()]]:
    r,ps=r
    f=H+f'res/{n}.json'
    if not os.path.exists(f): continue
    R=json.load(open(f)); ch=0
    for c in R['cand']:
        if c['label'][0] in '?U':
            d=np.linalg.norm(NU-uv(c['ra'],c['de']),axis=1)*AS; w=N.iloc[d.argmin()]
            if d.min()<max(40*R.get('q',1),15*(w.maj if w.maj==w.maj else 0)): c['label']='nebula/galaxy '+w['name']; ch=1; print(n,c['label']); continue
        if ps and c['label'].startswith('?'):
            sk=skybot(c['ra'],c['de'],r.jd,r.obs,300)
            if sk!='ERR': a=[v for v in sk if v[0]<120 and v[2]<max(R['depthA'],R['depthB'])+1.2]; c['label']='asteroid '+str(a[0]) if a else 'UNEXPLAINED'; ch=1; print(n,round(c['ra'],3),round(c['de'],3),c['label'])
            else: print(n,'still failing')
    if ch: json.dump(R,open(f+'.tmp','w')); os.replace(f+'.tmp',f)
