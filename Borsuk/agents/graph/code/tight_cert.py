#!/usr/bin/env python3
"""Exact topological-tightness certificates for chi-critical subgraphs H of Schrijver graphs (agent graph).
If a topologically tight graph T (ind B0(T) >= chi - 1) has a homomorphism T -> H, then ind B0(H) >= ind B0(T) (box complexes are
functorial), so by Lemma T (agent n8) H is not a diameter subgraph in R^(chi(H)-2).  Sources T (all tight with chi = 7, n = 5):
  SG(9,2) (Schrijver), G_9 (Kaiser-Stehlik edge-critical subgraph of SG(9,2): M(G_8) -> G_9 homomorphisms, G_5 = C_5),
  M^4(C_5) (iterated Mycielskian, 95 vertices; Csorba: B0(M(G)) ~ susp B0(G)).
Homomorphism search by SAT (python-sat CaDiCaL).  A found map is printed and re-checked edge by edge.
Usage: tight_cert.py critsub_SG92.jsonl"""
import sys, json, itertools
from pysat.solvers import Cadical153
def schrijver(m, k):
    V = [S for S in itertools.combinations(range(1, m + 1), k) if all((b - a) % m not in (1, m - 1) for a, b in itertools.combinations(S, 2))]
    E = [(i, j) for i in range(len(V)) for j in range(i + 1, len(V)) if not set(V[i]) & set(V[j])]
    return V, E
def kaiser_stehlik(n):
    V = [S for S in itertools.combinations(range(1, n + 1), 2) if (S[1] - S[0]) not in (1, n - 1)]
    E = []
    for i, j in itertools.combinations(range(len(V)), 2):
        (a, b), (c, d) = V[i], V[j]
        if set(V[i]) & set(V[j]): continue
        if a > c: (a, b), (c, d) = (c, d), (a, b)
        if (a < c < b < d) or (1 < a < c < d < b): E.append((i, j))
    return V, E
def mycielski(nv, E):
    return 2 * nv + 1, list(E) + [(u, nv + v) for (u, v) in E] + [(v, nv + u) for (u, v) in E] + [(nv + u, 2 * nv) for u in range(nv)]
def hom(T_n, T_E, H_n, H_E):
    adj = [set() for _ in range(H_n)]
    for a, b in H_E: adj[a].add(b); adj[b].add(a)
    var = lambda t, h: t * H_n + h + 1
    s = Cadical153()
    for t in range(T_n): s.add_clause([var(t, h) for h in range(H_n)])
    for t in range(T_n):
        for h1, h2 in itertools.combinations(range(H_n), 2): s.add_clause([-var(t, h1), -var(t, h2)])
    for (t1, t2) in T_E:
        for h in range(H_n):
            s.add_clause([-var(t1, h)] + [var(t2, g) for g in adj[h]])
            s.add_clause([-var(t2, h)] + [var(t1, g) for g in adj[h]])
    s.conf_budget(int(__import__('os').environ.get('TC_BUDGET', '300000')))
    ok = s.solve_limited()
    f = None
    if ok is None: s.delete(); return 'unknown'
    if ok:
        model = set(l for l in s.get_model() if l > 0)
        f = [next(h for h in range(H_n) if var(t, h) in model) for t in range(T_n)]
        Hs = {tuple(sorted(e)) for e in H_E}
        assert all(tuple(sorted((f[a], f[b]))) in Hs for a, b in T_E), 'map is not a homomorphism'
    s.delete(); return f
VS, ES = schrijver(9, 2); VK, EK = kaiser_stehlik(9)
n5, E5 = 5, [(i, (i + 1) % 5) for i in range(5)]
nm, Em = n5, E5
for _ in range(4): nm, Em = mycielski(nm, Em)
sources = [('KS G_9', len(VK), EK), ('SG(9,2)', len(VS), ES), ('M^4(C5)', nm, Em)]
for line in open(sys.argv[1]):
    r = json.loads(line); Hn = len(r['verts']); HE = [tuple(e) for e in r['edges']]
    res = {'trial': r.get('trial'), 'nv': Hn, 'ne': len(HE)}
    for name, Tn, TE in sources:
        f = hom(Tn, TE, Hn, HE)
        res[name] = 'unknown' if f == 'unknown' else ('hom' if f is not None else 'none')
        if res[name] == 'hom': break
    print(json.dumps(res), flush=True)
