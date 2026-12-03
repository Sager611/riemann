#!/usr/bin/env python3
"""Homotopy starts for realisation of a graph in R^d from realisations in R^(d+1): start from a random realisation found in
R^(d+1) (penalty ~0), then minimise penalty + lam * sum_x (last coordinate)^2 with lam increasing, finally optimise in R^d.
Reports the final R^d penalty per start.  Usage: homotopy.py GRAPH.jsonl d STARTS SEED"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
fn, d, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rec = json.loads(open(fn).readline()); N = rec['nv']; E = np.array(rec['edges'])
A = np.zeros((N, N), bool); A[E[:, 0], E[:, 1]] = True; A |= A.T
NE = ~A & ~np.eye(N, dtype=bool)
rng = np.random.default_rng(seed)
def pen(z, D, lam=0.0):
    X = z.reshape(N, D); G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    R = np.where(A, S - 1.0, 0.0) + np.where(NE, np.maximum(S - 1.0, 0.0), 0.0)
    val = 0.5 * np.sum(R * R); g = 4 * (np.sum(R, 1)[:, None] * X - R @ X)
    if lam:
        val += lam * np.sum(X[:, -1] ** 2); g[:, -1] += 2 * lam * X[:, -1]
    return val, g.ravel()
opts = {'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-20, 'gtol': 1e-13}
vals = []; t0 = time.time()
for s in range(starts):
    r = minimize(pen, (rng.normal(size=(N, d + 1)) * 0.4).ravel(), args=(d + 1,), jac=True, method='L-BFGS-B', options=opts)
    z = r.x
    for lam in (1e-3, 1e-2, 1e-1, 1, 10, 100):
        z = minimize(pen, z, args=(d + 1, lam), jac=True, method='L-BFGS-B', options=opts).x
    X = z.reshape(N, d + 1)[:, :d]
    r = minimize(pen, X.ravel(), args=(d,), jac=True, method='L-BFGS-B', options=opts)
    vals.append(r.fun)
vals.sort()
print(json.dumps({'graph': rec.get('name'), 'd': d, 'starts': starts, 'best': vals[0], 'q': vals[:5], 'frac_below_0.8': sum(v < 0.8 for v in vals) / len(vals), 'sec': round(time.time() - t0, 1)}))
