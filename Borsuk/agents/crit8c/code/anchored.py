#!/usr/bin/env python3
"""K7-anchored realisation search (agent crit8c; review 1113 START 3): the vertices of a 7-clique are FIXED at e_i/sqrt2
(i = 1..7) in R^8 (a unit regular 6-simplex); the other vertices are free.  Penalty as crit8b num_screens 'real'
(edges (s-1)^2, other pairs max(s-1,0)^2; coincidences allowed).  Usage: anchored.py GRAPH.jsonl K7(comma) STARTS SEED"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = rec['edges']
K = [int(x) for x in sys.argv[2].split(',')]; starts, seed = int(sys.argv[3]), int(sys.argv[4]); d = 8
assert len(K) == 7
A = np.zeros((N, N), bool)
for a, b in E: A[a, b] = A[b, a] = True
assert all(A[a, b] for a in K for b in K if a != b)
NE = ~A & ~np.eye(N, dtype=bool)
free = [v for v in range(N) if v not in K]
X = np.zeros((N, d))
for i, v in enumerate(K): X[v, i] = 1 / np.sqrt(2)
cen = X[K].mean(0)
def f(z):
    Y = X.copy(); Y[free] = z.reshape(len(free), d)
    G = Y @ Y.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    R = np.where(A, S - 1.0, 0.0) + np.where(NE, np.maximum(S - 1.0, 0.0), 0.0)
    g = 4 * (np.sum(R, 1)[:, None] * Y - R @ Y)
    return 0.5 * float(np.sum(R * R)), g[free].ravel()
rng = np.random.default_rng(seed); vals = []; t0 = time.time(); best = (np.inf, None)
for s in range(starts):
    z0 = (cen + 0.45 * rng.normal(size=(len(free), d)) / np.sqrt(d)).ravel()
    r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-14})
    vals.append(float(r.fun))
    if r.fun < best[0]: best = (float(r.fun), r.x)
vals = np.sort(vals)
print(json.dumps({'K7': K, 'starts': starts, 'best': float(vals[0]), 'q': [float(v) for v in vals[:5]], 'median': float(vals[len(vals) // 2]), 'sec': round(time.time() - t0, 1)}))
