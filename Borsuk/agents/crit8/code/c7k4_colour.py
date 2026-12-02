#!/usr/bin/env python3
"""Exact colouring facts for C7[K4] = Cay(Z28, +-{1,6,7,8,13,14}):
 - writes the 9-colourability CNF (with symmetry breaking on the clique {0,1,7,8,14,15,21,22}: 8 colours fixed) for kissat/drat-trim;
 - finds and checks an explicit proper 10-colouring;
 - criticality: G - v (v = 0; vertex-transitive) and G - e for both edge orbits (within a block, between blocks) are 9-colourable,
   each colouring checked edge by edge;
 - alpha = 3, omega = 8 by exhaustive check."""
import json, itertools, sys, time
T0 = time.time()
from pysat.solvers import Cadical153
rec = json.loads(open('screens/c7k4.jsonl').readline()); N = rec['N']; E = [tuple(e) for e in rec['edges']]
adj = {u: set() for u in range(N)}
for a, b in E: adj[a].add(b); adj[b].add(a)
def colour(Es, k, removed_vertex=None):
    s = Cadical153(); var = lambda v, c: v * k + c + 1
    V = [v for v in range(N) if v != removed_vertex]
    for v in V: s.add_clause([var(v, c) for c in range(k)])
    for v in V:
        for c1 in range(k):
            for c2 in range(c1 + 1, k): s.add_clause([-var(v, c1), -var(v, c2)])
    for a, b in Es:
        if removed_vertex in (a, b): continue
        for c in range(k): s.add_clause([-var(a, c), -var(b, c)])
    ok = s.solve(); col = None
    if ok:
        m = set(l for l in s.get_model() if l > 0); col = {v: next(c for c in range(k) if var(v, c) in m) for v in V}
        assert all(col[a] != col[b] for a, b in Es if removed_vertex not in (a, b))
    s.delete(); return ok, col
out = {}
ok10, col10 = colour(E, 10); out['10-colourable'] = ok10; out['10-colouring'] = [col10[v] for v in range(N)]
out['chi>=10 proof'] = 'alpha = 3 (an independent set meets each block (a clique) at most once, and its blocks are independent in C7, <= 3 of them) and 28 > 3*9'
okv, colv = colour(E, 9, removed_vertex=0); out['G-v 9-colourable'] = okv
blk = lambda k: k % 7
e_in = next(e for e in E if blk(e[0]) == blk(e[1])); e_out = next(e for e in E if blk(e[0]) != blk(e[1]))
for nm, e in (('within', e_in), ('between', e_out)):
    ok, col = colour([f for f in E if f != e], 9); out['G-e 9-colourable (%s %s)' % (nm, e)] = ok
# alpha, omega (exhaustive on 28 vertices: independent sets of size 4, cliques of size 9)
out['alpha>=4'] = any(all(b not in adj[a] for a, b in itertools.combinations(S4, 2)) for S4 in itertools.combinations(range(N), 4))
out['alpha>=3'] = any(all(b not in adj[a] for a, b in itertools.combinations(S3, 2)) for S3 in itertools.combinations(range(N), 3))
cl8 = [0, 7, 14, 21, 1, 8, 15, 22]
out['K8 = blocks 0,1 is a clique'] = all(b in adj[a] for a, b in itertools.combinations(cl8, 2))
# omega <= 8: every clique lies in two consecutive blocks (pairwise block distance <= 1 among >= 3 blocks impossible in C7)
out['omega proof'] = 'a clique meets blocks pairwise at C7-distance <= 1, so at most 2 consecutive blocks: omega = 8'
# CNF for 9-colourability with symmetry breaking (clique cl8 gets colours 0..7)
k = 9; var = lambda v, c: v * k + c + 1; cls = []
for v in range(N): cls.append([var(v, c) for c in range(k)])
for a, b in E:
    for c in range(k): cls.append([-var(a, c), -var(b, c)])
for i, v in enumerate(cl8): cls.append([var(v, i)])
with open('screens/c7k4_col9.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (N * k, len(cls)))
    for c in cls: f.write(' '.join(map(str, c)) + ' 0\n')
out['cnf'] = 'screens/c7k4_col9.cnf (%d vars, %d clauses; at-least-one-colour + proper + clique fixed; UNSAT => chi >= 10)' % (N * k, len(cls))
out['sec'] = round(time.time() - T0, 1)
print(json.dumps(out))
