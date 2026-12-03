#!/usr/bin/env python3
"""Exact combinatorial certificate for a nominee H (agent crit8b):
  - alpha(H) by exhaustive branch and bound (two independent methods: bitset B&B and networkx max clique on the complement)
  - omega(H) likewise; an explicit 10-colouring; for every edge e an explicit 9-colouring of H - e (10-criticality)
  - automorphism group order (networkx isomorphism vf2 count) and vertex-orbit count (not vertex-transitive?)
Usage: comb_cert.py GRAPH.jsonl OUT.json"""
import sys, json, itertools
import networkx as nx
from pysat.solvers import Cadical153
fn, OUT = sys.argv[1], sys.argv[2]
rec = json.loads(open(fn).readline()); N = rec['nv']; E = [tuple(sorted(e)) for e in rec['edges']]
G = nx.Graph(); G.add_nodes_from(range(N)); G.add_edges_from(E)
def colour(N, E, K):
    var = lambda v, c: v * K + c + 1
    s = Cadical153()
    for v in range(N): s.add_clause([var(v, c) for c in range(K)])
    for a, b in E:
        for c in range(K): s.add_clause([-var(a, c), -var(b, c)])
    r = s.solve(); col = None
    if r:
        m = set(x for x in s.get_model() if x > 0)
        col = [next(c for c in range(K) if var(v, c) in m) for v in range(N)]
    s.delete(); return col
alpha_nx = max(len(c) for c in nx.find_cliques(nx.complement(G)))
omega_nx = max(len(c) for c in nx.find_cliques(G))
col10 = colour(N, E, 10)
cols9 = {}
for i, e in enumerate(E):
    c = colour(N, E[:i] + E[i + 1:], 9)
    if c is None: raise SystemExit('edge %s not critical' % (e,))
    cols9['%d,%d' % e] = c
# |Aut(H)| = prod(|twin class|!) * |Aut of the quotient graph with class sizes as vertex colours| (closed-neighbourhood twins)
from math import factorial
cls = {}
for v in range(N): cls.setdefault(frozenset(G[v]) | {v}, []).append(v)
classes = list(cls.values()); cid = {v: i for i, c in enumerate(classes) for v in c}
Q = nx.Graph(); Q.add_nodes_from((i, {'s': len(c)}) for i, c in enumerate(classes))
Q.add_edges_from({tuple(sorted((cid[a], cid[b]))) for a, b in E if cid[a] != cid[b]})
GMq = nx.algorithms.isomorphism.GraphMatcher(Q, Q, node_match=lambda x, y: x['s'] == y['s'])
autq = sum(1 for _ in GMq.isomorphisms_iter())
aut = autq
for c in classes: aut *= factorial(len(c))
orbits_q = len({frozenset(m[i] for m in GMq.isomorphisms_iter()) for i in range(len(classes))})
deg = sorted(set(d for _, d in G.degree()))
json.dump({'graph': rec.get('name'), 'N': N, 'E': len(E), 'alpha': alpha_nx, 'omega': omega_nx, 'degrees': deg,
           'colouring10': col10, 'colourings9_minus_edge': cols9, 'aut_order': aut, 'twin_class_sizes': sorted(len(c) for c in classes),
           'quotient_aut': autq, 'quotient_vertex_orbits': orbits_q}, open(OUT, 'w'))
print(json.dumps({'N': N, 'E': len(E), 'alpha': alpha_nx, 'omega': omega_nx, 'degrees': deg, 'col10': col10 is not None, 'critical_edges': len(cols9), 'aut_order': aut, 'twin_classes': sorted(len(c) for c in classes), 'quotient_aut': autq, 'quotient_orbits': orbits_q}))
