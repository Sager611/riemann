#!/usr/bin/env python3
"""edm6: explicit isomorphisms from each labelled survivor (KP-CEGAR, N = 16) to one of the 7 certified class representatives,
and an independent check (bijection, edges map onto edges exactly).  Usage: kp16_iso.py SURV.jsonl CLASSES.jsonl OUT.json"""
import sys, json
import networkx as nx
from networkx.algorithms import isomorphism as iso
S = [json.loads(l) for l in open(sys.argv[1])]; C = [json.loads(l) for l in open(sys.argv[2])]
def G(r):
    g = nx.Graph(); g.add_nodes_from(range(r['nv'])); g.add_edges_from(map(tuple, r['edges'])); return g
CG = [G(c) for c in C]
maps = []
for i, s in enumerate(S):
    g = G(s); found = None
    for j, h in enumerate(CG):
        gm = iso.GraphMatcher(g, h)
        if gm.is_isomorphic(): found = (j, {int(a): int(b) for a, b in gm.mapping.items()}); break
    assert found is not None, i
    maps.append({'survivor': i, 'class': found[0], 'map': [found[1][v] for v in range(s['nv'])]})
# independent check (no networkx)
ok = True
for m in maps:
    s = S[m['survivor']]; c = C[m['class']]; f = m['map']; n = s['nv']
    if sorted(f) != list(range(n)) or c['nv'] != n: ok = False; break
    Es = {tuple(sorted((f[a], f[b]))) for a, b in s['edges']}; Ec = {tuple(sorted(e)) for e in c['edges']}
    if Es != Ec: ok = False; break
json.dump({'maps': maps, 'all_checked': ok}, open(sys.argv[3], 'w'))
from collections import Counter
print(json.dumps({'survivors': len(S), 'classes': len(C), 'per_class': dict(Counter(m['class'] for m in maps)), 'all_checked': ok}))
