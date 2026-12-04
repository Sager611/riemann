"""export_graphs.py (agent geo5): connected K5-free graphs on k vertices from the networkx atlas (k <= 7), with automorphisms,
as JSON for machines without networkx.  Usage: export_graphs.py K OUT.json"""
import sys, json
import networkx as nx
k = int(sys.argv[1]); out = []
for gi, g in enumerate(gg for gg in nx.graph_atlas_g() if gg.number_of_nodes() == k and nx.is_connected(gg)):
    om = max(len(c) for c in nx.find_cliques(g))
    if om >= 5: continue
    auts = [[a[v] for v in range(k)] for a in nx.algorithms.isomorphism.GraphMatcher(g, g).isomorphisms_iter()]
    out.append({'gid': gi, 'edges': [sorted(map(int, e)) for e in g.edges()], 'omega': om, 'auts': auts})
json.dump(out, open(sys.argv[2], 'w')); print(k, len(out), 'graphs')

