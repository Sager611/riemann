#!/usr/bin/env python3
"""edm6: far graph of RV vectors -> stats and an 8-critical (edge-minimal non-7-colourable) subgraph.
Usage: nominee.py VEC.npy t OUTPREFIX [K=7]
far graph F: edges uv with <a_u,a_v> <= -t + 1e-9. Writes OUTPREFIX_far.json, OUTPREFIX_crit.json and prints stats."""
import sys, json, itertools, numpy as np
from pysat.solvers import Cadical153
U = np.load(sys.argv[1]); t = float(sys.argv[2]); pre = sys.argv[3]; K = int(sys.argv[4]) if len(sys.argv) > 4 else 7
n = len(U); U = U / np.linalg.norm(U, axis=1)[:, None]; G = U @ U.T
E = [(u, v) for u in range(n) for v in range(u + 1, n) if G[u, v] <= -t + 1e-9]
def adjm(E):
    A = np.zeros((n, n), bool)
    for u, v in E: A[u, v] = A[v, u] = True
    return A
def maxclique(A):
    best = []
    def bk(R, P):
        nonlocal best
        if len(R) > len(best): best = R[:]
        for v in list(P):
            if len(R) + len(P) <= len(best): return
            bk(R + [v], [w for w in P if A[v, w] and w > v]); P.remove(v)
    bk([], list(range(n)))
    return best
def colourable(E, k):
    s = Cadical153(); var = lambda v, c: v * k + c + 1
    for v in range(n): s.add_clause([var(v, c) for c in range(k)])
    for u, v in E:
        for c in range(k): s.add_clause([-var(u, c), -var(v, c)])
    s.add_clause([var(0, 0)])  # symmetry: vertex 0 colour 0
    ok = s.solve(); s.delete(); return ok
A = adjm(E); Ac = ~A; np.fill_diagonal(Ac, False)
om = maxclique(A); al = maxclique(Ac)
col = colourable(E, K)
res = {'n': n, 'm': len(E), 'omega': len(om), 'alpha': len(al), 'colourable_%d' % K: col,
       'min_far_ip': float(G[np.triu_indices(n, 1)].min()), 'tight_pairs': int(np.sum(np.abs(G[np.triu_indices(n, 1)] + t) < 1e-6))}
json.dump({'n': n, 'edges': [list(e) for e in E]}, open(pre + '_far.json', 'w'))
if not col:
    # edge-minimal non-K-colourable subgraph: try deleting edges (least slack first: closest to -t)
    order = sorted(range(len(E)), key=lambda i: -G[E[i]])
    keep = list(E)
    for i in order:
        e = E[i]; trial = [x for x in keep if x != e]
        if not colourable(trial, K): keep = trial
    used = sorted({v for e in keep for v in e})
    Ak = adjm(keep); Akc = ~Ak; np.fill_diagonal(Akc, False)
    sub = np.ix_(used, used)
    res.update({'crit_m': len(keep), 'crit_n': len(used), 'crit_alpha_on_used': None})
    json.dump({'n': n, 'edges': [list(e) for e in keep], 'vertices_used': used}, open(pre + '_crit.json', 'w'))
print(json.dumps(res))
