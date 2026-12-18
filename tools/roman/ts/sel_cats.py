"""Pick the catalogs whose detector footprint contains any target. Usage: sel_cats.py FOOTERS.json TARGETS.csv OUT.json"""
import sys,json,csv,numpy as np
from matplotlib.path import Path
fh=[x for x in json.load(open(sys.argv[1])) if 'poly' in x and len(x['poly'])==8]
T=list(csv.DictReader(open(sys.argv[2]))); ra=np.array([float(t['ra']) for t in T]); de=np.array([float(t['dec']) for t in T])
out=[];hits=np.zeros(len(T),int)
for x in fh:
    p=np.array(x['poly']).reshape(4,2)

    ins=Path(p).contains_points(np.c_[ra,de])
    if ins.any():
        x['tg']=[T[i]['id'] for i in np.where(ins)[0]]; out.append(x); hits+=ins
json.dump(out,open(sys.argv[3],'w'))
print('catalogs',len(out),'of',len(fh),'targets hit',(hits>0).sum(),'of',len(T),'median hits',np.median(hits[hits>0]))
