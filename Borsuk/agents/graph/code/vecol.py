#!/usr/bin/env python3
"""Rank-d strict vector colouring test: unit vectors u_i in R^d with <u_i, u_j> <= -1/d on every edge (necessary for a
diameter subgraph in R^d: u_i = (x_i - c)/|x_i - c|, c = circumcentre, Jung).  Penalty minimisation on the sphere.
Usage: vecol.py N S(comma) d STARTS SEED [thr]"""
import sys, json, numpy as np
from scipy.optimize import minimize
N, S, d, ST, seed = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
thr = float(sys.argv[6]) if len(sys.argv) > 6 else -1.0 / d
rng = np.random.default_rng(seed)
SS = set(S) | {N - s for s in S}
E = np.array([(i, j) for i in range(N) for j in range(i + 1, N) if (j - i) % N in SS])
def f(z):
    X = z.reshape(N, d); nr = np.linalg.norm(X, axis=1); U = X / nr[:, None]
    g_ = (U[E[:, 0]] * U[E[:, 1]]).sum(1) - thr; r = np.maximum(g_, 0)
    val = (r * r).sum()
    GU = np.zeros_like(U); np.add.at(GU, E[:, 0], (2 * r)[:, None] * U[E[:, 1]]); np.add.at(GU, E[:, 1], (2 * r)[:, None] * U[E[:, 0]])
    GX = (GU - (GU * U).sum(1)[:, None] * U) / nr[:, None]
    return val, GX.ravel()
best = (np.inf, None)
for t in range(ST):
    r = minimize(f, rng.normal(size=N * d), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-15, 'ftol': 1e-17})
    if r.fun < best[0]: best = (r.fun, r.x)
X = best[1].reshape(N, d); U = X / np.linalg.norm(X, axis=1)[:, None]
ips = (U[E[:, 0]] * U[E[:, 1]]).sum(1)
print(json.dumps({'N': N, 'S': S, 'd': d, 'thr': thr, 'min_penalty': best[0], 'max_edge_ip': float(ips.max())}))
