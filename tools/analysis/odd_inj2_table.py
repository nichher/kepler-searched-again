import json, numpy as np, sys
R=[json.loads(l) for l in open('data/odd_pilot/results/inj2.jsonl')]
nul=[r for r in R if r['mes_target']==0]; inj=[r for r in R if r['mes_target']>0]
print('n',len(R),'null',len(nul),'inj',len(inj))
M=['lin','tol1','tol3','qats']
th={}
for m in M:
    z=np.array([r[m+'_z'] for r in nul])
    th[m]=max(np.percentile(z,99),z.max()) if len(z) else 9
    print(m,'null z: med %.2f p95 %.2f max %.2f'%(np.median(z),np.percentile(z,95),z.max()))
for T in [7.1, None]:
  print('--- threshold', 'per-method null max' if T is None else T)
  for key in ['amp_dur','mes_target']:
    vals=sorted(set(r[key] for r in inj))
    print(key.ljust(10),''.join(('%6s'%v) for v in vals))
    for m in M+['best']:
        row=''
        for v in vals:
            s=[r for r in inj if r[key]==v]
            if m=='best': ok=[any(r[mm+'_z']>=(th[mm] if T is None else T) for mm in ['lin','tol1','tol3']) for r in s]
            else: ok=[r[m+'_z']>=(th[m] if T is None else T) for r in s]
            row+='%3d/%-3d'%(sum(ok),len(s))
        print(m.ljust(10),row)
print('thresholds',{k:round(v,2) for k,v in th.items()})
