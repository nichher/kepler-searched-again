"""Usage: injsum.py INJ.csv [INJ2.csv ...]: recovery table by tE and peak S/N."""
import sys
import csv,collections,numpy as np
r=[x for f in sys.argv[1:] for x in csv.DictReader(open(f))]
print(len(r),'injections on',len({x['kic'] for x in r}),'stars', dict(collections.Counter(x['why'] for x in r)))
r=[x for x in r if x['why']!='in-mask']
tE=np.array([float(x['tE']) for x in r]); snr=np.array([float(x['snr']) for x in r]); rec=np.array([x['rec']=='True' for x in r]); r1=np.array([x['rec_stage1']=='True' for x in r])
print('rows: tE bins; cols: peak S/N 5-20, 20-60, 60-300; final/stage1 recovery')
for lo,hi in [(0.05,0.15),(0.15,0.5),(0.5,1.5),(1.5,3)]:
    row=[]
    for slo,shi in [(5,20),(20,60),(60,300)]:
        m=(tE>=lo)&(tE<hi)&(snr>=slo)&(snr<shi); row.append(f'{rec[m].mean():.2f}/{r1[m].mean():.2f} (n={m.sum()})')
    print(f'tE {lo}-{hi} d:',' | '.join(row))
print('overall outside mask: final',round(rec.mean(),3),'stage1',round(r1.mean(),3))
