r"""implic.py - (NUMERICAL) structure of the HALF 2-SAT implication graph: for alpha on a grid, the largest strongly connected component
(nontrivial SCCs are where contradictions could live) and the longest implication path in the condensation; plus where ARC fails.
usage: implic.py files..."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
sys.setrecursionlimit(100000)
def scc(n, adj):
    idx = [0]; st = []; on = [False] * n; ind = [-1] * n; low = [0] * n; comp = [-1] * n; nc = [0]
    def strong(v):
        it = [(v, iter(adj[v]))]; ind[v] = low[v] = idx[0]; idx[0] += 1; st.append(v); on[v] = True
        while it:
            u, nb = it[-1]; adv = False
            for w in nb:
                if ind[w] < 0:
                    ind[w] = low[w] = idx[0]; idx[0] += 1; st.append(w); on[w] = True; it.append((w, iter(adj[w]))); adv = True; break
                elif on[w]: low[u] = min(low[u], ind[w])
            if not adv:
                it.pop()
                if it: low[it[-1][0]] = min(low[it[-1][0]], low[u])
                if low[u] == ind[u]:
                    while True:
                        w = st.pop(); on[w] = False; comp[w] = nc[0]
                        if w == u: break
                    nc[0] += 1
    for v in range(n):
        if ind[v] < 0: strong(v)
    return comp, nc[0]
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z); Q = S.Q; m = len(Q)
    if m == 0: print(os.path.basename(f), 'Q empty'); continue
    k = {int(q): t for t, q in enumerate(Q)}
    sub = S.far[np.ix_(Q, Q)]; I, J = np.nonzero(np.triu(sub, 1)); I, J = Q[I], Q[J]
    worst = (0, 0, None)
    for al in np.arange(0, 360, 2.0):
        hf = ((S.phi - al) % 360) < 180
        adj = [[] for _ in range(2 * m)]      # node 2t = o_t true, 2t+1 = o_t false
        for i, j in zip(I, J):
            a, b = k[int(i)], k[int(j)]
            if hf[i] == hf[j]:                # o_a or o_b: not a -> b, not b -> a
                adj[2 * a + 1].append(2 * b); adj[2 * b + 1].append(2 * a)
            if S.same[i, j]:                  # not(o_a and o_b): a -> not b, b -> not a
                adj[2 * a].append(2 * b + 1); adj[2 * b].append(2 * a + 1)
        comp, nc = scc(2 * m, adj)
        sizes = np.bincount(comp); big = int(sizes.max())
        unsat = any(comp[2 * t] == comp[2 * t + 1] for t in range(m))
        # longest path in condensation
        cadj = [set() for _ in range(nc)]
        for v in range(2 * m):
            for w in adj[v]:
                if comp[v] != comp[w]: cadj[comp[v]].add(comp[w])
        # Tarjan numbers components in reverse topological order: comp ids increasing along sinks first
        depth = [0] * nc
        for c in range(nc):
            depth[c] = 1 + max((depth[d] for d in cadj[c]), default=0)
        lp = max(depth)
        if (big, lp) > worst[:2]: worst = (big, lp, al)
        if unsat: print(f'  alpha {al}: UNSAT', flush=True)
    print(f'{os.path.basename(f):40s} |Q| {m} Q-edges {len(I)}: max SCC size {worst[0]}, longest implication path {worst[1]} (alpha {worst[2]})', flush=True)
