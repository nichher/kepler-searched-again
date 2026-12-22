"""every shard must report, every assigned star must be accounted for, and each file must end with its END line"""
import json,sys,glob
want=json.loads(sys.argv[2]); n=int(sys.argv[3]); bad=0
for c in want:
    r=[json.load(open(f)) for f in glob.glob(f'{sys.argv[1]}/**/counts_c{c}_*.json',recursive=True)]; miss=sorted(set(range(n))-{x['shard'] for x in r}); s=lambda k:sum(x[k] for x in r)
    acc=s('ok')+s('short')+s('missing')+s('neterr')+s('error'); listed=max([x['listed'] for x in r] or [0]); print(f'c{c}: shards {len(r)}/{n} missing {miss}; listed {listed} assigned {s("assigned")} accounted {acc}; ok {s("ok")} short {s("short")} missing {s("missing")} neterr {s("neterr")} error {s("error")} veterr {s("veterr")}')
    bad+=bool(miss) or acc!=s('assigned') or s('assigned')!=listed or any(x.get('complete')!=True for x in r)
sys.exit(bad)
