"""Which catalogue stars fall inside public Roman detector footprints, and how many epochs/filters each gets."""
import sys,json,csv,numpy as np
from matplotlib.path import Path
stars=list(csv.DictReader(open(sys.argv[1]))); fps=sum((json.load(open(f)) for f in sys.argv[2:]),[])
ra=np.array([float(s['ra']) for s in stars]); dec=np.array([float(s['dec']) for s in stars])
hits=[[] for _ in stars]
for k,fp in enumerate(fps):
    if len(fp['poly'])!=8: continue
    p=np.array(fp['poly']).reshape(4,2)
    lo,hi=p.min(0),p.max(0)
    sel=np.where((ra>lo[0])&(ra<hi[0])&(dec>lo[1])&(dec<hi[1]))[0]
    if not len(sel): continue
    ins=Path(p).contains_points(np.c_[ra[sel],dec[sel]])
    for i in sel[ins]: hits[i].append(k)
out=[]
for s,h in zip(stars,hits):
    if h:
        filts=sorted(set(fps[k]['n'].split('_')[3] for k in h)); ts=sorted(fps[k]['t'] for k in h if fps[k]['t'])
        out.append(dict(s,n_exp=len(h),filters='/'.join(filts),first=ts[0] if ts else '',last=ts[-1] if ts else ''))
print('stars in footprints:',len(out),'of',len(stars))
if out:
    w=csv.DictWriter(open(sys.argv[1].replace('.csv','_roman.csv'),'w'),fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
