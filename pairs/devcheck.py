"""The 1970 development pair must give the same answer here as in the workspace: depth, no unexplained source, asteroids Nysa and Sylvia found."""
import json,sys
R=json.load(open(sys.argv[1])); L=[c['label'] for c in R['cand']]; p=[c for a,b,c in R['plant'] if a<R['lim']-.3]
ok=abs(R['depthA']-12.375)<=.25 and abs(R['depthB']-12.625)<=.25 and any('Nysa' in l for l in L) and any('Sylvia' in l for l in L) and not any(l[0] in 'U?' for l in L) and sum(p)/len(p)>.35
print('depth',R['depthA'],R['depthB'],'planted found',round(sum(p)/len(p),2),'labels',sorted(set(l.split(' ')[0] for l in L)),'OK' if ok else 'NOT OK'); sys.exit(not ok)
