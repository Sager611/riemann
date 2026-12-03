#!/usr/bin/env python3
# angbip.py (agent crux3): is the angular far graph (pairs at angle >= theta) on one cell of the regular-simplex fan bipartite?
# Usage: angbip.py NSAMPLES DIRICHLET_ALPHA
import sys, numpy as np, json
# angular far graph on the spherical tetrahedron Δ (a closed cell of the regular-simplex fan): edges = pairs at angle >= θ.  Bipartite?
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
W = -V5[1:]                       # vertices of cell 0's spherical tetrahedron
rng = np.random.default_rng(1)
N = int(sys.argv[1])
A = rng.dirichlet(np.full(4, float(sys.argv[2])), size=N)        # cone coordinates
# add boundary-rich samples: faces and edges
Af = rng.dirichlet(np.ones(3), size=N // 2); Af = np.insert(Af, rng.integers(4, size=N // 2), 0, axis=1) if False else np.array([np.insert(a, rng.integers(4), 0) for a in Af])
Ae = rng.dirichlet(np.ones(2), size=N // 2); Ae = np.array([ (lambda idx: (lambda v: (v.__setitem__(idx, a) , v)[1])(np.zeros(4)))(rng.choice(4, 2, replace=False)) for a in Ae])
A = np.vstack([A, Af, Ae, np.eye(4)])
U = A @ W; U /= np.linalg.norm(U, axis=1, keepdims=True)
G = U @ U.T
def bip(adj):
    n = len(adj); col = -np.ones(n, int)
    for s in range(n):
        if col[s] >= 0 or not len(adj[s]): continue
        col[s] = 0; st = [s]
        while st:
            v = st.pop()
            for w in adj[v]:
                if col[w] < 0: col[w] = 1 - col[v]; st.append(w)
                elif col[w] == col[v]: return False, (v, w)
    return True, None
for th in [131.0, 127.0, 125.0, 122.0, 120.0, 118.0, 115.0, 111.7]:
    c = np.cos(np.radians(th)); M = G <= c + 1e-12
    adj = [np.flatnonzero(M[i]) for i in range(len(U))]
    ok, wit = bip(adj)
    print(json.dumps({'theta': th, 'r_equiv': round(1 / (2 * (1 - c)), 4), 'nodes_with_edges': int(sum(len(a) > 0 for a in adj)), 'bipartite': ok, 'odd_edge': [A[wit[0]].round(3).tolist(), A[wit[1]].round(3).tolist()] if wit else None}))
