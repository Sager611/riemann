#!/usr/bin/env python3
"""Unit-distance realisation test (edges only, NO diameter constraint) of a graph in R^d, coincidences allowed.
Penalty sum_edges (s - 1)^2.  Reports best penalty and, for the best solution, the max squared distance (diameter^2).
Usage: udg.py GRAPH.jsonl d STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = np.array(rec['edges'])
d, starts, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
def f(z):
    X = z.reshape(N, d); D = X[E[:, 0]] - X[E[:, 1]]; s = np.einsum('ij,ij->i', D, D); r = s - 1.0
    G = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, E[:, 0], G); np.add.at(g, E[:, 1], -G)
    return float(r @ r), g.ravel()
rng = np.random.default_rng(seed); vals = []; best = (np.inf, None)
for s in range(starts):
    r = minimize(f, rng.normal(size=N * d) * 0.4, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-24, 'gtol': 1e-15})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x)
X = best[1].reshape(N, d); S = ((X[:, None] - X[None]) ** 2).sum(-1)
print(json.dumps({'d': d, 'starts': starts, 'best': float(best[0]), 'q': sorted(vals)[:5], 'diam2_of_best': float(S.max()), 'frac_zero': float(np.mean(np.array(vals) < 1e-20))}))
