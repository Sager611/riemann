#!/usr/bin/env python3
"""Local geometric constraints on subgraphs H of diameter graphs in R^4 (exact lemmas; see Borsuk/agents/cex4/local.md):
LC1 (Kupavskii, arXiv:1306.3910 Thm 1, N(x) on the unit sphere S(x,1), radius 1 > 1/sqrt2): H[N(x)] has <= 2|N|-2 edges,
     any two odd cycles share a vertex, chi <= 4.
LC2 (R001 L2): for every pair x != y, H[N(x) & N(y)] is a straight-line thrackle: at most one cycle, and it is odd.
LC3: for every triple, H[N(a)&N(b)&N(c)] is a planar diameter graph (points on a circle): at most one cycle (odd);
     for a triangle {a,b,c} (circle of radius sqrt(2/3)): at most one edge.
LC4: if a 4-set S has >= 3 common neighbours, S is concyclic in a 2-plane (Lenz): H[S] and H[CN(S)] each have at most
     one cycle (odd), and not both contain an odd cycle (L1: radii rho_A^2 + rho_B^2 = 1, odd cycle needs rho <= 1/sqrt3).
Prints the first violations found.  Usage: lc_check.py GRAPH  (specs of gf2.py)"""
import sys, itertools, json, networkx as nx
sys.path.insert(0, 'Borsuk/agents/cex4')
from gfam import build as load
def cycles_info(G):
    # number of independent cycles, has even cycle?, list of odd cycles (small graphs)
    c = G.number_of_edges() - G.number_of_nodes() + nx.number_connected_components(G) if G.number_of_nodes() else 0
    bip = nx.is_bipartite(G) if G.number_of_nodes() else True
    return c, bip
def thrackle_ok(G):
    c, bip = cycles_info(G)
    if c > 1: return False, 'cyclomatic %d > 1' % c
    if c == 1 and bip: return False, 'one even cycle'
    return True, ''
def odd_cycles_pairwise_intersect(G):
    # brute force: is there a pair of vertex-disjoint odd cycles?  For each odd cycle C (via simple cycles up to length n), check G - C non-bipartite
    D = G.to_directed()
    for cyc in nx.simple_cycles(G) if hasattr(nx, 'simple_cycles') else []:
        if len(cyc) % 2 == 1 and len(cyc) >= 3:
            H = G.copy(); H.remove_nodes_from(cyc)
            if H.number_of_edges() and not nx.is_bipartite(H): return False, cyc
    return True, None
def chi_le(G, k):
    from pysat.solvers import Cadical153
    nodes = list(G.nodes()); idx = {v: i for i, v in enumerate(nodes)}; s = Cadical153(); v = lambda i, c: i * k + c + 1
    for i in range(len(nodes)): s.add_clause([v(i, c) for c in range(k)])
    for a, b in G.edges():
        for c in range(k): s.add_clause([-v(idx[a], c), -v(idx[b], c)])
    r = s.solve(); s.delete(); return r
spec = sys.argv[1]; N, E = load(spec); E = sorted(set(tuple(sorted(e)) for e in E)); G = nx.Graph(); G.add_nodes_from(range(N)); G.add_edges_from(E)
viol = []
for x in range(N):
    S = list(G[x]); H = G.subgraph(S)
    if H.number_of_edges() > max(0, 2 * len(S) - 2): viol.append(('LC1 edges', x, H.number_of_edges(), len(S)))
    ok, cyc = odd_cycles_pairwise_intersect(H)
    if not ok: viol.append(('LC1 disjoint odd cycles', x, cyc))
    if not chi_le(H, 4): viol.append(('LC1 chi>4', x))
for x, y in itertools.combinations(range(N), 2):
    S = set(G[x]) & set(G[y]); H = G.subgraph(S); ok, why = thrackle_ok(H)
    if not ok: viol.append(('LC2', x, y, G.has_edge(x, y), sorted(S), why))
for a, b, c in itertools.combinations(range(N), 3):
    S = set(G[a]) & set(G[b]) & set(G[c]); H = G.subgraph(S)
    tri = G.has_edge(a, b) and G.has_edge(b, c) and G.has_edge(a, c)
    if tri and H.number_of_edges() > 1: viol.append(('LC3 triangle link', (a, b, c), H.number_of_edges()))
    ok, why = thrackle_ok(H)
    if not ok: viol.append(('LC3', (a, b, c), why))
for S4 in itertools.combinations(range(N), 4):
    C = set.intersection(*[set(G[v]) for v in S4])
    if len(C) >= 3:
        HA, HB = G.subgraph(S4), G.subgraph(C); okA, _ = thrackle_ok(HA); okB, _ = thrackle_ok(HB)
        oddA = HA.number_of_edges() and not nx.is_bipartite(HA); oddB = HB.number_of_edges() and not nx.is_bipartite(HB)
        if not okA or not okB or (oddA and oddB): viol.append(('LC4', S4, sorted(C)))
kinds = {}
for v in viol: kinds[v[0]] = kinds.get(v[0], 0) + 1
print(json.dumps({'graph': spec, 'N': N, 'E': len(E), 'violations': kinds, 'examples': [str(v) for v in viol[:4]]}))
