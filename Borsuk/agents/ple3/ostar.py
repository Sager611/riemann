r"""ostar.py - (NUMERICAL) canonical O* = conflicted points that are |b|-maximal among their same-closed-cell T-far patch partners
(S-independent up to ties).  Tests: is G_T[Q \ O*] bipartite?  For how many alpha is it split by the half-plane (no same-half edge)?
Also the variant with the depth-adjusted key |x|^2 (largest norm wins).  usage: ostar.py files..."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
import networkx as nx
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z); Q = S.Q
    if len(Q) == 0: continue
    out = []
    for keyname, key in (('|b|', S.bn), ('|x|', np.linalg.norm(S.Z, axis=1)), ('-|b|', -S.bn)):
        dom = np.zeros(S.n, bool)
        for x in Q:
            ps = [y for y in S.pidx if S.far[x, y] and S.same[x, y]]
            if any(key[y] > key[x] for y in ps): dom[x] = True
        Rm = [int(x) for x in Q if dom[x]]
        G = nx.Graph(); G.add_nodes_from(Rm)
        for i in range(len(Rm)):
            for j in range(i + 1, len(Rm)):
                if S.far[Rm[i], Rm[j]]: G.add_edge(Rm[i], Rm[j])
        bip = nx.is_bipartite(G)
        I = np.array([e[0] for e in G.edges()], int); J = np.array([e[1] for e in G.edges()], int)
        nh = 0
        for al in np.arange(0, 360, 2.0):
            hf = ((S.phi - al) % 360) < 180
            if len(I) == 0 or not (hf[I] == hf[J]).any(): nh += 1
        out.append(f'{keyname}: |R| {len(Rm)} edges {G.number_of_edges()} bipartite {bip} half-split {nh}/180')
    print(f'{os.path.basename(f):40s} |Q| {len(Q)}: ' + ' | '.join(out), flush=True)
