#!/usr/bin/env python3
"""jung8: critical-core pruning for 'compatible X (no far pair) containing V with non-9-colourable unit graph'.
A vertex of a 10-critical subgraph has >= 9 neighbours in it, pairwise compatible (all of X is).  Iterate:
drop non-V vertices whose alive unit-neighbourhood contains no compatible 9-set (9-clique of the compatibility
graph).  V vertices always kept (they are in X).  Usage: prune.py pool.json"""
import json, sys
import numpy as np
D = json.load(open(sys.argv[1])); n = D['n']
adj = [set() for _ in range(n)]
for i, j in D['unit']: adj[i].add(j); adj[j].add(i)
far = np.zeros((n, n), bool)
for i, j in D['far']: far[i, j] = far[j, i] = True
comp = ~far
def has_clique(cand, k):
    if k == 0: return True
    if len(cand) < k: return False
    for t, v in enumerate(cand):
        nxt = [w for w in cand[t + 1:] if comp[v, w]]
        if len(nxt) >= k - 1 and has_clique(nxt, k - 1): return True
    return False
alive = np.ones(n, bool); isV = np.zeros(n, bool); isV[:8] = True
deg0 = [len(a) for a in adj]
changed, rounds = True, 0
while changed:
    changed = False; rounds += 1
    for v in range(8, n):
        if not alive[v]: continue
        nb = [w for w in adj[v] if alive[w]]
        if len(nb) < 9 or not has_clique(nb, 9): alive[v] = False; changed = True
print(json.dumps({'n': n, 'alive_nonV': int(alive[8:].sum()), 'rounds': rounds,
                  'deg_nonV_min_max_mean': [min(deg0[8:]), max(deg0[8:]), round(float(np.mean(deg0[8:])), 2)]}))
json.dump({'alive': np.flatnonzero(alive).tolist()}, open(sys.argv[1].replace('.json', '_alive.json'), 'w'))
