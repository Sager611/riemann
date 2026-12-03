"""core4.py (agent sep4): list-degeneracy cores of SEP4 instances.  H = G_T(X) - contacts with SEP4c(1/2) lists; repeatedly delete a
vertex with deg_H(v) < |L(v)| (it can be coloured last).  Empty core => X is SEP4-colourable by greedy elimination (a degeneracy
certificate).  Reports core size, list sizes and degrees in the core, components, bipartiteness.  numerical (float graph).
Usage: core4.py T [VMAX]"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sep4lib as S
T = float(sys.argv[1]); VMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 1300
for B in S.load_open4():
    X = B['Xf']; n = len(X); m = 4
    if n > VMAX:
        continue
    I, J, d = S.far_pairs(X, T)
    L, cl, k = S.sep4_lists(X, m, T, 0.5)
    adj = [set() for _ in range(n)]
    for a, b in zip(I, J):
        if a >= m and b >= m:
            adj[a].add(int(b)); adj[b].add(int(a))
    alive = set(range(m, n)); changed = True
    deg = {v: len(adj[v]) for v in alive}
    stack = [v for v in alive if deg[v] < len(L[v])]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                deg[w] -= 1
                if deg[w] < len(L[w]) and w not in stack:
                    stack.append(w)
    core = sorted(alive)
    rec = dict(name=B['name'], n=n, T=T, core=len(core))
    if core:
        cs = set(core); lh = np.bincount([len(L[v]) for v in core], minlength=6).tolist()
        dg = [len(adj[v] & cs) for v in core]
        # bipartite check by BFS
        col = {}; bip = True; ncomp = 0
        for s in core:
            if s in col:
                continue
            ncomp += 1; col[s] = 0; q = [s]
            while q:
                u = q.pop()
                for w in adj[u] & cs:
                    if w not in col:
                        col[w] = 1 - col[u]; q.append(w)
                    elif col[w] == col[u]:
                        bip = False
        rec.update(core_lists=lh, core_deg_min=min(dg), core_deg_max=max(dg), comps=ncomp, bipartite=bip)
    print(json.dumps(rec), flush=True)
