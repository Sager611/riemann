#!/usr/bin/env python3
"""Build the nominee (agent crit8c) from an RV-extremal configuration U (n x d unit vectors):
F = far graph {uv : <a_u,a_v> <= -t}; then greedily delete edges keeping alpha = 3 (every 4-set keeps an edge), deleting
edges with the least RV slack first.  Result H3: alpha(H3) = 3 exactly (exhaustive), chi >= ceil(n/3); RV_d holds for H3
with margin min_{uv in E(H3)} (-t' - ip) where t' = 1/d.  10-criticality by SAT (all instances satisfiable).
Usage: mk_nominee.py U.npy t OUT.jsonl"""
import sys, json, itertools, numpy as np
from pysat.solvers import Cadical153
U = np.load(sys.argv[1]); t = float(sys.argv[2]); out = sys.argv[3]
n, d = U.shape; U = U / np.linalg.norm(U, axis=1)[:, None]; G = U @ U.T
A = (G <= -t + 1e-12); np.fill_diagonal(A, False)
def alpha_ok(A):  # every 4-set has an edge  <=> no independent 4-set
    nb = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]; full = (1 << n) - 1
    non = [full & ~nb[i] & ~(1 << i) for i in range(n)]
    def ext(c, k):
        if k == 0: return True
        while c:
            v = (c & -c).bit_length() - 1; c &= c - 1
            if ext(c & non[v], k - 1): return True
        return False
    return not ext(full, 4), ext(full, 3)
ok4, ok3 = alpha_ok(A); assert ok4 and ok3, 'F must have alpha = 3'
# greedy deletion: candidate edges sorted by ip descending (closest to threshold first)
E = [(G[i, j], i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]; E.sort(reverse=True)
# count, for each edge, 4-sets where it is the only edge: maintain via direct check
def removable(A, i, j):
    # e = ij removable iff every 4-set {i,j,x,y} has another edge
    others = [x for x in range(n) if x not in (i, j)]
    for x, y in itertools.combinations(others, 2):
        if not (A[i, x] or A[i, y] or A[j, x] or A[j, y] or A[x, y]): return False
    return True
removed = 0
for ipv, i, j in E:
    if removable(A, i, j):
        A[i, j] = A[j, i] = False; removed += 1
ok4, ok3 = alpha_ok(A); assert ok4 and ok3
edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
ips = np.array([G[i, j] for i, j in edges])
def col(edges, K, skip=None, drop=None):
    var = lambda v, c: v * K + c + 1; s = Cadical153()
    for v in range(n):
        if v != skip: s.add_clause([var(v, c) for c in range(K)])
    for a, b in edges:
        if skip in (a, b) or (a, b) == drop: continue
        for c in range(K): s.add_clause([-var(a, c), -var(b, c)])
    r = s.solve(); colr = None
    if r:
        m = set(x for x in s.get_model() if x > 0); colr = [next((c for c in range(K) if var(v, c) in m), -1) for v in range(n)]
        for a, b in edges:
            if skip in (a, b) or (a, b) == drop: continue
            assert colr[a] != colr[b]
    s.delete(); return r, colr
r10, c10 = col(edges, 10)
vcrit = [col(edges, 9, skip=v)[0] for v in range(n)]
ecrit = [col(edges, 9, drop=e)[0] for e in edges]
deg = A.sum(1)
# omega
nb = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
def maxclique():
    best = [0]
    def rec(c, s):
        if s + bin(c).count('1') <= best[0]: return
        if not c: best[0] = max(best[0], s); return
        v = (c & -c).bit_length() - 1
        rec(c & nb[v], s + 1); rec(c & ~(1 << v), s)
    rec((1 << n) - 1, 0); return best[0]
twins = [(u, v) for u in range(n) for v in range(u + 1, n) if (nb[u] & ~(1 << v)) == (nb[v] & ~(1 << u))]
rec = {'name': 'crit8c_H3', 'nv': n, 'edges': [list(e) for e in edges]}
open(out, 'w').write(json.dumps(rec) + '\n')
print(json.dumps({'n': n, 'F_edges': len(E), 'removed': removed, 'edges': len(edges), 'deg_min': int(deg.min()), 'deg_max': int(deg.max()),
    'omega': maxclique(), 'twins': twins[:5], 'rv_max_edge_ip': float(ips.max()), 'rv_margin_vs_1/d': float(-1.0 / d - ips.max()),
    'chi10': bool(r10), 'vertex_critical': all(vcrit), 'edge_critical': sum(ecrit), 'of': len(edges)}))
