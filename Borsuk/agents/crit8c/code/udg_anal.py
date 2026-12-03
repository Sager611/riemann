#!/usr/bin/env python3
"""Find unit-distance realisations of a graph in R^d (edges only) and analyse them: coincidences, affine rank,
squared-distance spectrum, rigidity (rank of the edge Jacobian vs N*d - dim isometries).
Usage: udg_anal.py GRAPH.jsonl d STARTS SEED"""
import sys, json, numpy as np, collections
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = np.array(rec['edges'])
d, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
def fe(z):
    X = z.reshape(N, d); D = X[E[:, 0]] - X[E[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0
    G = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, E[:, 0], G); np.add.at(g, E[:, 1], -G)
    return float(r @ r), g.ravel()
rng = np.random.default_rng(seed); sols = []
for st in range(starts):
    r = minimize(fe, rng.normal(size=N * d) * 0.4, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-26, 'gtol': 1e-16})
    if r.fun < 1e-18: sols.append(r.x.reshape(N, d))
print('unit-distance solutions:', len(sols), 'of', starts)
for X in sols[:8]:
    X = X - X.mean(0); S = ((X[:, None] - X[None]) ** 2).sum(-1)
    coinc = [(u, v) for u in range(N) for v in range(u + 1, N) if S[u, v] < 1e-8]
    sv = np.linalg.svd(X, compute_uv=False)
    J = np.zeros((len(E), N * d))
    for k, (a, b) in enumerate(E):
        J[k, a * d:(a + 1) * d] = 2 * (X[a] - X[b]); J[k, b * d:(b + 1) * d] = -2 * (X[a] - X[b])
    rk = np.linalg.matrix_rank(J, 1e-7)
    vals = collections.Counter(np.round(S[np.triu_indices(N, 1)], 4))
    print(json.dumps({'diam2': round(float(S.max()), 5), 'coincident_pairs': len(coinc), 'distinct_points': N - len({v for _, v in coinc} - set()), 'affine_rank': int(np.sum(sv > 1e-6)),
                      'jac_rank': int(rk), 'Nd_minus_isom': N * d - d * (d + 1) // 2, 'top_s2_values': sorted(vals.items(), key=lambda kv: -kv[1])[:6]}))
