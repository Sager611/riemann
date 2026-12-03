#!/usr/bin/env python3
"""Structure of diameter-1 realisations of H - e in R^d (agent crit8c): cold starts, keep penalty < 1e-20 solutions,
cluster coincident points (tol 1e-6), report #distinct points and whether the distinct points are pairwise at distance 1
(a unit regular simplex).  Optional SEP: repulsion on non-adjacent pairs (except e) to look for non-collapsed realisations.
Usage: rigid_probe.py GRAPH.jsonl d u w STARTS SEED [SEP]"""
import sys, json, time, numpy as np, collections
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = [tuple(e) for e in rec['edges']]
d, u, w, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
SEP = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
e0 = (min(u, w), max(u, w)); Es = set(E)
Ee = np.array([e for e in E if e != e0]); NE = np.array([(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in Es] + [e0])
def f(z):
    X = z.reshape(N, d); g = np.zeros_like(X)
    D = X[Ee[:, 0]] - X[Ee[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0; val = r @ r
    G = (4 * r)[:, None] * D; np.add.at(g, Ee[:, 0], G); np.add.at(g, Ee[:, 1], -G)
    D2 = X[NE[:, 0]] - X[NE[:, 1]]; s2 = np.einsum('ij,ij->i', D2, D2); r2 = np.maximum(s2 - 1.0, 0); val += r2 @ r2
    G2 = (4 * r2)[:, None] * D2; np.add.at(g, NE[:, 0], G2); np.add.at(g, NE[:, 1], -G2)
    if SEP > 0:
        r4 = np.maximum(SEP * SEP - s2, 0); val += r4 @ r4
        G3 = (-4 * r4)[:, None] * D2; np.add.at(g, NE[:, 0], G3); np.add.at(g, NE[:, 1], -G3)
    return float(val), g.ravel()
rng = np.random.default_rng(seed); stats = collections.Counter(); best = np.inf
for st in range(starts):
    r = minimize(f, rng.normal(size=N * d) * 0.33, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-26, 'gtol': 1e-16})
    best = min(best, r.fun)
    if r.fun > 1e-20: stats['not_realised'] += 1; continue
    X = r.x.reshape(N, d); S = ((X[:, None] - X[None]) ** 2).sum(-1)
    lab = -np.ones(N, int); c = 0
    for i in range(N):
        if lab[i] < 0: lab[(S[i] < 1e-6) & (lab < 0)] = c; c += 1
    cent = np.array([X[lab == j].mean(0) for j in range(c)]); C2 = ((cent[:, None] - cent[None]) ** 2).sum(-1)
    simplex = bool(np.all(np.abs(C2[np.triu_indices(c, 1)] - 1) < 1e-6))
    stats[(c, simplex, tuple(sorted(np.bincount(lab).tolist())))] += 1
print(json.dumps({'edge': [u, w], 'sep': SEP, 'starts': starts, 'best_penalty': float(best)}))
for k, v in stats.most_common(): print(v, k)
