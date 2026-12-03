#!/usr/bin/env python3
"""Images of diameter-1 realisations of H in R^d (d = 9): distinct points, their diameter graph G(X), alpha(G(X)), chi(G(X)).
Usage: img_r9.py GRAPH.jsonl d STARTS SEED"""
import sys, json, numpy as np, collections
from scipy.optimize import minimize
from pysat.solvers import Cadical153
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = np.array(rec['edges'])
d, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
Es = set(map(tuple, E.tolist())); NE = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es])
def f(z):
    X = z.reshape(N, d); g = np.zeros_like(X)
    D = X[E[:, 0]] - X[E[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0; val = r @ r
    G = (4 * r)[:, None] * D; np.add.at(g, E[:, 0], G); np.add.at(g, E[:, 1], -G)
    D2 = X[NE[:, 0]] - X[NE[:, 1]]; s2 = np.einsum('ij,ij->i', D2, D2); r2 = np.maximum(s2 - 1.0, 0); val += r2 @ r2
    G2 = (4 * r2)[:, None] * D2; np.add.at(g, NE[:, 0], G2); np.add.at(g, NE[:, 1], -G2)
    return float(val), g.ravel()
def alpha(m, A):
    best = 0
    for mask in range(1 << m):
        idx = [i for i in range(m) if mask >> i & 1]
        if len(idx) > best and all(not A[a][b] for a in idx for b in idx if a < b): best = len(idx)
    return best
def chi(m, A):
    for K in range(1, m + 1):
        s = Cadical153(); v = lambda i, c: i * K + c + 1
        for i in range(m): s.add_clause([v(i, c) for c in range(K)])
        for i in range(m):
            for j in range(i + 1, m):
                if A[i][j]:
                    for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
        if s.solve(): return K
rng = np.random.default_rng(seed); stats = collections.Counter()
for st in range(starts):
    r = minimize(f, rng.normal(size=N * d) * 0.33, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-26, 'gtol': 1e-16})
    if r.fun > 1e-20: continue
    X = r.x.reshape(N, d); S = ((X[:, None] - X[None]) ** 2).sum(-1)
    lab = -np.ones(N, int); c = 0
    for i in range(N):
        if lab[i] < 0: lab[(S[i] < 1e-9) & (lab < 0)] = c; c += 1
    U = S > 1 - 1e-8                      # unit pairs of the realisation (diameter pairs)
    A = [[False] * c for _ in range(c)]
    for a in range(N):
        for b in range(N):
            if U[a, b] and lab[a] != lab[b]: A[lab[a]][lab[b]] = True
    assert all(lab[a] != lab[b] for a, b in E.tolist())
    stats[(c, alpha(c, A), chi(c, A), round(float(S[S < 1e-6].max() if (S < 1e-6).any() else 0), 12))] += 1
for k, v in stats.most_common(): print(v, '(distinct points, alpha, chi) =', k)
