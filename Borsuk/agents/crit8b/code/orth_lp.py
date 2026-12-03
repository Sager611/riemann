#!/usr/bin/env python3
"""Generic symmetry-reduced polymatroid LP: max sum_v dim Y_v over orthogonal subspace representations (Y_v ⊥ Y_w on edges)
of a vertex-transitive graph G with dim(sum Y) <= 1 (so the optimum is the 'orthogonal packing ratio' lambda(G):
sum_v dim Y_v <= lambda(G) * D for every representation in R^D).  Additivity r(S u T) = r(S) + r(T) for S of size 1 or 2
and nonempty T ⊆ common neighbourhood of S.  Aut(G) via networkx (all automorphisms; keep |Aut| small).
Usage: orth_lp.py GRAPH.jsonl   (graph on <= 16 vertices)"""
import sys, json, itertools, time
import numpy as np, networkx as nx
from scipy.optimize import linprog
rec = json.loads(open(sys.argv[1]).readline()); n = rec['nv']; E = [tuple(e) for e in rec['edges']]
G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(E)
auts = [ [m[i] for i in range(n)] for m in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter()]
NV = 1 << n; FULL = NV - 1; t0 = time.time()
masks = np.arange(NV, dtype=np.int64)
canon = masks.copy()
for p in auts:
    im = np.zeros(NV, dtype=np.int64)
    for x in range(n): im |= ((masks >> x) & 1) << p[x]
    canon = np.minimum(canon, im)
reps, oid = np.unique(canon, return_inverse=True); nvar = len(reps)
rows = {}
def add(coefs, kind):
    d = {}
    for m, v in coefs:
        if m == 0: continue
        k = int(oid[m]); d[k] = d.get(k, 0) + v
    key = tuple(sorted((k, v) for k, v in d.items() if v != 0))
    if key: rows.setdefault(kind, set()).add(key)
for Sm in range(NV):
    out = [i for i in range(n) if not Sm >> i & 1]
    for i, j in itertools.combinations(out, 2):
        add([(Sm | 1 << i, -1), (Sm | 1 << j, -1), (Sm | 1 << i | 1 << j, 1), (Sm, 1)], 'ub')
for i in range(n): add([(FULL ^ 1 << i, 1), (FULL, -1)], 'ub')
adj = [set(G[v]) for v in range(n)]
for k in (1, 2):
    for S in itertools.combinations(range(n), k):
        cn = set.intersection(*[adj[s] for s in S]) - set(S)
        if any(b not in adj[a] for a, b in itertools.combinations(S, 2)) is False and k == 2 and S[1] in adj[S[0]]: pass
        Sm = sum(1 << s for s in S); cl = sorted(cn)
        for t in range(1, len(cl) + 1):
            for T in itertools.combinations(cl, t):
                Tm = sum(1 << x for x in T); add([(Sm | Tm, 1), (Sm, -1), (Tm, -1)], 'eq')
ub = sorted(rows.get('ub', [])); eq = sorted(rows.get('eq', []))
Mub = np.zeros((len(ub) + 1, nvar)); bub = np.zeros(len(ub) + 1)
for r_, key in enumerate(ub):
    for k, v in key: Mub[r_, k] = v
full = int(oid[FULL]); Mub[-1, full] = 1; bub[-1] = 1
Meq = np.zeros((len(eq), nvar))
for r_, key in enumerate(eq):
    for k, v in key: Meq[r_, k] = v
single = int(oid[1]); c = np.zeros(nvar); c[single] = -n
res = linprog(c, A_ub=Mub, b_ub=bub, A_eq=Meq if len(eq) else None, b_eq=np.zeros(len(eq)) if len(eq) else None, bounds=[(0, None)] * nvar, method='highs')
alpha = max(len(c_) for c_ in nx.find_cliques(nx.complement(G)))
from fractions import Fraction
print(json.dumps({'graph': rec.get('name'), 'n': n, 'aut': len(auts), 'orbits': nvar, 'ub': len(ub), 'eq': len(eq), 'status': int(res.status),
                  'lambda': float(-res.fun) if res.status == 0 else None, 'lambda_frac': str(Fraction(float(-res.fun)).limit_denominator(1000)) if res.status == 0 else None,
                  'alpha': alpha, 'n_over_alpha': n / alpha, 'sec': round(time.time() - t0, 1)}))
