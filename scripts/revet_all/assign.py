"""Deterministic split of result batches over shards (greedy by blob size): assign.py LS_TREE_L NSHARDS SHARD STAGES...
LS_TREE_L: `git ls-tree -r -l <pilot-results> -- results/` output. Prints the keys (stage/pod/bNNNN) of this shard."""
import re, sys
f, n, i, stages = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), set(sys.argv[4:])
b = []
for ln in open(f):
    p = ln.split()
    m = re.match(r'^results/(.+)/batches/(b[0-9]+)\.tgz$', p[-1]) if len(p) >= 5 else None
    if m and m.group(1).split('/')[0] in stages:
        b.append((int(p[3]), m.group(1) + '/' + m.group(2)))
b.sort(key=lambda x: (-x[0], x[1]))
load = [0] * n; own = [[] for _ in range(n)]
for s, k in b:
    j = min(range(n), key=lambda q: (load[q], q)); load[j] += s + 200000; own[j].append(k)
print('\n'.join(own[i]))
