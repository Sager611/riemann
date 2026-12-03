#!/usr/bin/env python3
"""Colouring-rigidity probe (agent crit8c): diameter-1 realisations of a graph H in R^d (edges unit, all pairs <= 1,
coincidences allowed) from cold starts; for each exact realisation (penalty < 1e-20) cluster coincident points and test
whether the distinct points are pairwise at distance 1 (then the realisation is a colouring collapse onto a unit regular
simplex).  Usage: colrigid.py GRAPH.jsonl d STARTS SEED [scale]"""
import sys, json, numpy as np, collections
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = np.array(rec['edges'])
d, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); sc = float(sys.argv[5]) if len(sys.argv) > 5 else 0.33
Es = set(map(tuple, E.tolist())); NE = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es])
def f(z):
    X = z.reshape(N, d); g = np.zeros_like(X)
    D = X[E[:, 0]] - X[E[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0; val = r @ r
    G = (4 * r)[:, None] * D; np.add.at(g, E[:, 0], G); np.add.at(g, E[:, 1], -G)
    D2 = X[NE[:, 0]] - X[NE[:, 1]]; s2 = np.einsum('ij,ij->i', D2, D2); r2 = np.maximum(s2 - 1.0, 0); val += r2 @ r2
    G2 = (4 * r2)[:, None] * D2; np.add.at(g, NE[:, 0], G2); np.add.at(g, NE[:, 1], -G2)
    return float(val), g.ravel()
rng = np.random.default_rng(seed); stats = collections.Counter(); best = np.inf
for st in range(starts):
    r = minimize(f, rng.normal(size=N * d) * sc, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-26, 'gtol': 1e-16})
    best = min(best, r.fun)
    if r.fun > 1e-20: stats['not_realised'] += 1; continue
    X = r.x.reshape(N, d); S = ((X[:, None] - X[None]) ** 2).sum(-1)
    lab = -np.ones(N, int); c = 0
    for i in range(N):
        if lab[i] < 0: lab[(S[i] < 1e-6) & (lab < 0)] = c; c += 1
    cent = np.array([X[lab == j].mean(0) for j in range(c)]); C2 = ((cent[:, None] - cent[None]) ** 2).sum(-1)
    simplex = bool(np.all(np.abs(C2[np.triu_indices(c, 1)] - 1) < 1e-6))
    stats[(c, 'simplex' if simplex else 'NONSIMPLEX', tuple(sorted(np.bincount(lab).tolist())))] += 1
print(json.dumps({'d': d, 'starts': starts, 'best_penalty': float(best)}))
for k, v in stats.most_common(12): print(v, k)
