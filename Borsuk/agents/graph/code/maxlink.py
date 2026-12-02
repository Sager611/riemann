#!/usr/bin/env python3
"""Max size m of a graph F with alpha(F) <= 3 satisfying the S^3 link conditions of Lemma Λ′(D) (+ D+):
(2,2)-sparse, any two odd cycles share a vertex, chi <= 4, Kronecker double cover planar.  Lazy SAT (CEGAR) for given m.
Usage: maxlink.py m"""
import sys, itertools, json
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
import networkx as nx
m = int(sys.argv[1])
P = list(itertools.combinations(range(m), 2)); vid = {p: i + 1 for i, p in enumerate(P)}
s = Cadical153(); top = len(P)
for Q in itertools.combinations(range(m), 4):
    s.add_clause([vid[p] for p in itertools.combinations(Q, 2)])          # alpha <= 3
enc = CardEnc.atmost(lits=list(range(1, len(P) + 1)), bound=2 * m - 2, top_id=top, encoding=EncType.seqcounter)
for c in enc.clauses: s.add_clause(c)
def odd_cycle_in(E, S):
    adj = {v: set() for v in S}
    for a, b in E:
        if a in S and b in S: adj[a].add(b); adj[b].add(a)
    col = {}
    for v in S:
        if v in col: continue
        col[v] = 0; st = [v]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in col: col[y] = 1 - col[x]; st.append(y)
                elif col[y] == col[x]: return True
    return False
def colourable(E, k):
    adj = {v: set() for v in range(m)}
    for a, b in E: adj[a].add(b); adj[b].add(a)
    col = {}
    order = sorted(range(m), key=lambda v: -len(adj[v]))
    def bt(i):
        if i == m: return True
        v = order[i]; used = {col[u] for u in adj[v] if u in col}
        for c in range(k):
            if c not in used:
                col[v] = c
                if bt(i + 1): return True
                del col[v]
        return False
    return bt(0)
it = 0
while True:
    it += 1
    if not s.solve():
        print(json.dumps({'m': m, 'result': 'UNSAT', 'iterations': it})); break
    mdl = set(x for x in s.get_model() if x > 0)
    E = [p for p in P if vid[p] in mdl]
    viol = None
    # (2,2)-sparse on every subset
    for r in range(2, m + 1):
        for Y in itertools.combinations(range(m), r):
            Ys = set(Y); ey = [p for p in E if p[0] in Ys and p[1] in Ys]
            if len(ey) > 2 * r - 2: viol = ey[:2 * r - 1]; break
        if viol: break
    if not viol:
        verts = range(m)
        for r1 in range(3, m + 1):
            for Y in itertools.combinations(verts, r1):
                Ys = set(Y)
                if odd_cycle_in(E, Ys) and odd_cycle_in(E, set(verts) - Ys):
                    viol = [p for p in E]          # crude witness: all edges (fine for small m)
                    # shrink witness: keep edges inside Y or inside complement
                    viol = [p for p in E if (p[0] in Ys) == (p[1] in Ys)]
                    break
            if viol: break
    if not viol and not colourable(E, 4): viol = E
    if not viol:
        C = nx.Graph(); C.add_edges_from([((a, 0), (b, 1)) for a, b in E] + [((a, 1), (b, 0)) for a, b in E])
        if C.number_of_edges() and not nx.check_planarity(C)[0]: viol = E
    if viol:
        s.add_clause([-vid[p] for p in viol]); continue
    print(json.dumps({'m': m, 'result': 'FOUND', 'edges': E, 'iterations': it})); break
