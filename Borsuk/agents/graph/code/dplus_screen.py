#!/usr/bin/env python3
"""Λ′(D+) screen: for co-matching K with s = n − |K| = 3, the link graph H[L] must have a PLANAR Kronecker double cover
H[L] × K2 (Kupavskii arXiv:1306.3910, proof of Thm 2: the bipartite double cover C of a diameter graph on S^3_r,
r > 1/sqrt2, has a centrally symmetric crossing-free drawing on a 2-sphere).  Prints violations.
Usage: dplus_screen.py IN.jsonl n OUT.jsonl"""
import sys, json, itertools
import networkx as nx
IN, n, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
def load(rec):
    if 'S' in rec:
        N = rec['N']; S = set(rec['S']) | {N - s for s in rec['S']}
        E = {(i, j) for i in range(N) for j in range(i + 1, N) if (j - i) % N in S}
    else:
        E = {(min(a, b), max(a, b)) for a, b in rec['edges']}; N = rec.get('nv') or len(rec['verts'])
    return N, E
fout = open(OUT, 'w'); tot = 0; bad = 0
for line in open(IN):
    rec = json.loads(line); N, E = load(rec); tot += 1
    adj = [set() for _ in range(N)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    j = n - 3; viol = None; checked = 0
    for K in itertools.combinations(range(N), j):
        nonadj = [(a, b) for a, b in itertools.combinations(K, 2) if (a, b) not in E]
        if len({v for p in nonadj for v in p}) != 2 * len(nonadj): continue
        L = set(range(N)) - set(K)
        for k in K: L &= adj[k]
        EL = [(a, b) for a, b in itertools.combinations(sorted(L), 2) if (a, b) in E]
        if len(EL) < 9: continue                      # a graph with < 9 edges has a planar double cover? (K33 needs 9) -- cheap prune
        checked += 1
        C = nx.Graph(); C.add_edges_from([((a, 0), (b, 1)) for a, b in EL] + [((a, 1), (b, 0)) for a, b in EL])
        if not nx.check_planarity(C)[0]:
            viol = {'K': list(K), 'L': sorted(L), 'edges': EL}; break
    out = {k: rec[k] for k in ('N', 'S', 'trial', 'name') if k in rec}; out['n'] = n; out['checked'] = checked; out['violation'] = viol
    bad += viol is not None
    fout.write(json.dumps(out) + '\n'); fout.flush()
print(json.dumps({'in': IN, 'n': n, 'graphs': tot, 'dplus_violations': bad}))
