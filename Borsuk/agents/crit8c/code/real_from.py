#!/usr/bin/env python3
"""Realisation penalty of a graph in R^d from structured starts x_u = rho * a_u (+ noise), a_u given unit vectors.
Penalty as crit8b num_screens.py 'real'.  Usage: real_from.py GRAPH.jsonl U.npy STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
rec = json.loads(open(sys.argv[1]).readline()); N = rec['nv']; E = np.array(rec['edges'])
U = np.load(sys.argv[2]); d = U.shape[1]; starts, seed = int(sys.argv[3]), int(sys.argv[4])
A = np.zeros((N, N), bool); A[E[:, 0], E[:, 1]] = True; A |= A.T; NE = ~A & ~np.eye(N, dtype=bool)
def f(z):
    X = z.reshape(N, d); G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    R = np.where(A, S - 1.0, 0.0) + np.where(NE, np.maximum(S - 1.0, 0.0), 0.0)
    return 0.5 * np.sum(R * R), (4 * (np.sum(R, 1)[:, None] * X - R @ X)).ravel()
rng = np.random.default_rng(seed); vals = []
for s in range(starts):
    rho2 = rng.uniform(0.38, 0.445); noise = rng.uniform(0, 0.05)
    X0 = np.sqrt(rho2) * U + noise * rng.normal(size=U.shape)
    r = minimize(f, X0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-20, 'gtol': 1e-13})
    vals.append(float(r.fun))
vals.sort()
print(json.dumps({'starts': starts, 'best': vals[0], 'q': vals[:6], 'median': vals[len(vals) // 2]}))
